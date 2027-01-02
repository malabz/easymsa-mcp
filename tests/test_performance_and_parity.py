"""End-to-end engine parity and independent checks on the packed representations."""

import importlib.util
import os
import random
import sys
from itertools import combinations, product
from pathlib import Path
from time import perf_counter

import pytest
from packaging.requirements import Requirement

from easymsa_mcp import alignment_stats as stats
from easymsa_mcp import qc_router as qc
from easymsa_mcp.fasta_prepare import prepare_fasta
from easymsa_mcp.fasta_stream import Record, read_fasta, write_fasta

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib


FORWARD = "ACGTTACGTGCCATGACTCCTTAGTCTGATT"
REVERSE = "AATCAGACTAAGGAGTCATGGCACGTAACGT"


@pytest.fixture
def compare(monkeypatch):
    """Compare the forced fallback with NumPy when available and enabled."""

    def check(operation, *args):
        with monkeypatch.context() as env:
            env.setenv("EASYMSA_DISABLE_NUMPY", "1")
            assert qc._numpy() is None
            expected = operation(*args)
        if not os.environ.get("EASYMSA_DISABLE_NUMPY") and importlib.util.find_spec("numpy"):
            assert qc._numpy() is not None
            assert operation(*args) == expected
        return expected

    return check


@pytest.mark.parametrize("rna", [False, True])
def test_strand_preparation_parity(tmp_path, compare, rna):
    source, target, mapping = (tmp_path / name for name in ("in.fa", "clean.fa", "map.json"))
    rows = ["--.", "NNNNNNN", FORWARD.lower(), REVERSE[:7] + ".-" + REVERSE[7:]]
    if rna:
        rows = [row.replace("T", "U").replace("t", "u") for row in rows]
    write_fasta(source, (Record(name, seq) for name, seq in zip(["drop", "n", "x", "x rev"], rows)))

    def process():
        info = qc.inspect_fasta(source)
        result = prepare_fasta(
            source,
            target,
            reverse_complement_ids="auto",
            strip_gaps=True,
            id_map_path=mapping,
            overwrite=True,
        )
        return info, result, target.read_bytes(), mapping.read_bytes()

    info, result, *_ = compare(process)
    assert info["alphabet"] == ("rna" if rna else "dna")
    assert info["strand_checked"] == info["reverse_complement_count"] == 1
    assert result["reverse_complemented_ids"] == ["x"]
    assert list(read_fasta(target))[-1] == Record("x.2 rev", rows[2].upper())


def test_protein_cleanup_parity(tmp_path, fasta, compare):
    source = fasta("MeLVIK***--.", "ATGC", "MPELQFKIT", "*", name="in.faa")
    target = tmp_path / "out.fa"

    def process():
        with pytest.raises(ValueError, match="requires nucleotide"):
            prepare_fasta(source, target, reverse_complement_ids="auto", overwrite=True)
        result = prepare_fasta(source, target, strip_gaps=True, overwrite=True)
        return (
            qc.inspect_fasta(source),
            result,
            target.read_bytes(),
            Path(result["id_map_path"]).read_bytes(),
        )

    info, result, *_ = compare(process)
    assert info["alphabet"] == "protein"
    assert result["terminal_stops_stripped"] == 4
    assert [r.sequence for r in read_fasta(target)] == ["MeLVIK", "ATGC", "MPELQFKIT"]


def test_invalid_mixed_and_coding_labels(fasta, compare):
    for rows in [(FORWARD, "ACGTTACGTLF$?$$"), ("ACGTTACGTLF$?$$", FORWARD)]:
        path = fasta(*rows, "Ä#-.", "TUnR", "ACGT" * 1500 + "@@")
        info = compare(qc.inspect_fasta, path)
        assert info["alphabet"] == "mixed_or_invalid"
        assert info["invalid_count"] == 8 and info["gap_count"] == 2
    path = fasta("AUG-GGGUAA", "aug.aaauag", "AUGCCCUAG", "AUGCCCUAG", "AUGUAGUAG")
    assert compare(qc.inspect_fasta, path)["cds_hint"]
    path = fasta("ATGCCCTAA", "ATGTAATAA", "ATGNNNTAG")
    assert not compare(qc.inspect_fasta, path)["cds_hint"]


def test_rolling_words_and_reverse_permutation(compare):
    rng = random.Random(123)
    sequences = [
        "",
        "AAAAAA",
        "AAAAAAA",
        "UUUUUUU",
        "N" * 100,
        "ACGTTTNGCATTTU",
        "".join(rng.choices("ACGTU-N", k=4000)),
        "A" * 16384 + "CCCCCCC" + "G" * 16384,
        "".join(rng.choices("ACGT", k=32768)),
    ]
    for sequence in sequences:
        window = sequence if len(sequence) <= 32768 else sequence[:16384] + "!" + sequence[-16384:]
        window = window.replace("U", "T")
        expected = {
            window[i : i + 7]
            for i in range(len(window) - 6)
            if set(window[i : i + 7]) <= set("ACGT")
        }
        words, mask = compare(lambda seq: (qc.kmers(seq, True), qc._nt_kmer_mask(seq)), sequence)
        assert words == expected and mask.bit_count() == len(expected)
        assert qc._as_words(qc._reverse_mask(mask)) == {qc.reverse_complement(w) for w in expected}
    reference = qc.KmerReference(qc.kmers(FORWARD, True), True)
    assert reference.compare(qc.kmers(REVERSE, True)) == (1.0, True)


def test_full_sequence_5mer_bits(compare):
    # Compare exact bit positions with an independent lexical enumeration, including
    # a unique word in the middle and windows spanning the 65,536-base boundary.
    for sequence in (
        "N",
        "NNNNN",
        "ACGTTNNNTGCATRYTTTTT",
        "A" * 30000 + "GATCA" + "C" * 35529 + "TTGACGT" + "C" * 70000,
        "".join(random.Random(19).choices("ACGTN", k=4096)),
    ):
        expected = sum(
            1 << i for i, word in enumerate(product("ACGT", repeat=5)) if "".join(word) in sequence
        )
        assert compare(qc._nt_5mer_mask, sequence) == expected


def test_dna_rna_in_domain_selector_parity(fasta, compare):
    rng = random.Random(17)
    rows = ["".join(rng.choices("ACGTNRY", k=160 + i)) for i in range(80)]
    rows[3] = "N" * 170
    rows[7] = "-" + rows[7][:72] + ".." + rows[7][72:]
    dna = compare(qc.inspect_fasta, fasta(*rows, "", "---"))
    rna = compare(qc.inspect_fasta, fasta(*(s.replace("T", "U") for s in rows), "", "---"))
    assert dna["alphabet"] == "dna" and rna["alphabet"] == "rna"
    assert dna["selector_decision"]["selection_route"] == "decision_tree"
    assert dna["selector_decision"]["features"]["n_sequences"] == 80.0
    assert dna["selector_decision"] == rna["selector_decision"]
    assert dna["recommended_method"] == rna["recommended_method"]


def test_multibatch_consensus_and_mad(fasta, monkeypatch, compare):
    monkeypatch.setattr(stats, "_BATCH_ROWS", 3)
    monkeypatch.setattr(stats, "_MAX_TILE_WIDTH", 5)
    rows = ["ac.gtA-CTGu", "aC-gTA.cTGu", "GC.gta-CTGu", "Gc-GTa-CTGu", "---...-----"]
    path = fasta(*rows)
    summary = compare(stats.summarize_alignment, path)
    assert summary["all_gap_columns"] == 2
    assert summary["per_sequence_mismatch_summary"]["max"] == 0
    assert summary["outlier_sequences"] == [
        {"id": "row5", "gap_fraction": 1.0, "mismatch_rate": None, "reasons": ["high_gap_fraction"]}
    ]
    for cohort in [
        ["-.-.-.", "......", "------", "..--.."],
        ["A" * 10, "A" * 10, "TTTAAAAAAA", "CCCCAAAAAA", "GGGGGGGAAA"],
        ["A" * 10, "A" * 10, "A" * 10, "TTTAAAAAAA", "." * 10],
    ]:
        path = fasta(*cohort)
        compare(stats.summarize_alignment, path)
    family = [
        "MPELQFKIT" + "".join("L" if i in pair else aa for pair in combinations(range(6), 2))
        for i, aa in enumerate("ACDEFG")
    ]
    path = fasta(*family, "MPEWSRTNHYIKWVISPRHMQVTN")
    summary = compare(stats.summarize_alignment, path)
    assert summary["outlier_count"] == 1
    assert summary["outlier_sequences"][0]["mismatch_rate"] == 0.875


@pytest.mark.parametrize("tile_width", [5, 65536])
def test_four_way_ties_and_late_symbols(fasta, monkeypatch, compare, tile_width):
    monkeypatch.setattr(stats, "_BATCH_ROWS", 3)
    monkeypatch.setattr(stats, "_MAX_TILE_WIDTH", tile_width)
    path = fasta("aC-AGT.a", "CC.AGt-C", "GC-AGT.G", "TC.AGt--", "......--")
    info = compare(stats.summarize_alignment, path)
    assert info["per_sequence_mismatch_summary"]["max"] == 0
    assert info["all_gap_columns"] == 2
    assert info["mean_conservation"] == (4 + 1 / 4 + 1 / 3) / 6


@pytest.mark.parametrize("n", [254, 255, 256, 510, 511])
def test_byte_counter_boundaries(fasta, n, compare, monkeypatch):
    monkeypatch.setattr(stats, "_BATCH_ROWS", 510)
    path = fasta(*(["aC.g" * 3] * (n - 1)), "AC-gAC-gAC-U")
    info = compare(stats.summarize_alignment, path)
    assert info["fully_conserved_columns"] == 8
    assert info["all_gap_columns"] == 3
    assert info["overall_gap_fraction"] == 0.25
    assert info["per_sequence_mismatch_summary"]["max"] == 1 / 9


@pytest.mark.parametrize("width", [30000, 114000])
def test_full_and_partial_batches_reuse_storage(width, monkeypatch):
    size = (16 * 1024 * 1024) // width
    row = b"A" * width

    def records(_):
        for i in range(size + 1):
            yield str(i), row

    monkeypatch.setattr(stats, "_normalized_rows", records)
    np = qc._numpy()
    if np is None:
        count, columns = stats._count_python("synthetic")
        assert count == size + 1 and set(columns[ord("A")]) == {count}
        return
    batches = stats._blocks("synthetic", np)
    full, ids = next(batches)
    assert full.shape == (size, width) and len(ids) == size
    assert full.nbytes <= 16 * 1024 * 1024
    assert all(tile.nbytes <= 4 * 1024 * 1024 for _, tile in stats._tiles(full))
    for _, tile in stats._tiles(full):
        assert np.array_equal(
            stats._column_counts(tile, ord("A"), np), np.count_nonzero(tile == ord("A"), axis=0)
        )
    tail, ids = next(batches)
    assert tail.shape == (1, width) and ids == [str(size)]
    assert np.shares_memory(full, tail)
    assert next(batches, None) is None


@pytest.mark.parametrize(
    "raw,message",
    [
        ("", "The alignment contains no records."),
        (">empty\n", "An alignment must contain at least one column."),
        (
            ">x\nA\n>y\nGC\n",
            (
                "Alignment rows must have uniform length. Record 2 ('y') has length 2, "
                "first row length 1. Run 'easymsa-mcp align' first if the sequences are unaligned."
            ),
        ),
        (">x\nAßG\n", "Alignment contains non-ASCII residues."),
        (">x\nACG\n>y\nÅCG\n", "Alignment contains non-ASCII residues."),
    ],
)
def test_alignment_errors_match(tmp_path, raw, message, compare):
    source = tmp_path / "bad.fa"
    source.write_text(raw, encoding="utf-8")

    def error():
        with pytest.raises(ValueError) as caught:
            stats.summarize_alignment(source)
        return str(caught.value)

    assert compare(error) == message


def test_wrapping_whitespace_and_control_characters(tmp_path):
    source = tmp_path / "wrapped.fa"
    source.write_bytes(
        ("\ufeff>name\ttext\r\nA C\tG\vT\fN\rU\u00a0A\n" + "C" * 3000 + " G\n").encode()
    )
    assert list(read_fasta(source)) == [Record("name\ttext", "ACGTNUA" + "C" * 3000 + "G")]
    source.write_bytes(b">ok\nA\n>bad\x00header\nC")
    with pytest.raises(ValueError, match="Invalid or empty FASTA header at line 3"):
        list(read_fasta(source))


def test_ten_million_cells(tmp_path):
    source, target = tmp_path / "large.fa", tmp_path / "prepared.fa"
    sequence = (FORWARD * 40)[:1000]
    reverse = qc.reverse_complement(sequence)
    write_fasta(source, (Record(str(i), sequence if i < 9999 else reverse) for i in range(10000)))
    start = perf_counter()
    info = qc.inspect_fasta(source)
    result = prepare_fasta(source, target, reverse_complement_ids="auto")
    summary = stats.summarize_alignment(target)
    # Generous smoke limit for slower CI hosts, including the forced fallback.
    assert perf_counter() - start < 60
    assert info["n"] == 10000 and info["lengths"]["mean"] == 1000
    assert info["kmer_similarity"] == 1 and info["reverse_complement_count"] == 0
    assert result["reverse_complemented_ids"] == ["9999"]
    assert summary["total_cells"] == 10_000_000 and summary["fully_conserved_columns"] == 1000
    assert summary["mean_normalized_entropy"] == summary["overall_gap_fraction"] == 0
    assert summary["outlier_count"] == 0


def test_numpy_wheel_markers():
    config = tomllib.loads(
        (Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8")
    )
    assert "assets/*.json" in config["tool"]["setuptools"]["package-data"]["easymsa_mcp"]
    project = config["project"]
    assert {"supermuscle", "minipoa", "fmalign2", "realign-n"} <= set(project["keywords"])
    requirements = {r.name: r for r in map(Requirement, project["dependencies"])}
    numpy = requirements["numpy"]
    from easymsa_mcp import __version__

    assert project["version"] == __version__
    assert numpy.specifier == Requirement("numpy>=1.26,<3").specifier
    assert list(map(Requirement, project["optional-dependencies"]["fast"])) == [
        Requirement("numpy>=1.26,<3")
    ]
    for platform, machine, version, expected in [
        ("win32", "AMD64", "3.10", True),
        ("win32", "ARM64", "3.10", False),
        ("win32", "ARM64", "3.11", True),
        ("win32", "x86", "3.12", False),
        ("darwin", "arm64", "3.14", True),
        ("darwin", "x86_64", "3.11", True),
        ("linux", "x86_64", "3.12", True),
        ("linux", "aarch64", "3.13", True),
        ("linux", "riscv64", "3.14", False),
        ("linux", "x86_64", "3.15", False),
        ("win32", "AMD64", "3.15", False),
        ("darwin", "arm64", "3.15", False),
    ]:
        env = {"sys_platform": platform, "platform_machine": machine, "python_version": version}
        assert numpy.marker.evaluate(env) is expected, env
