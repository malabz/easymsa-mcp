import gzip
import io
import random
import statistics
import tarfile
import tempfile
import zipfile
from itertools import combinations

import pytest

from easymsa_mcp.fasta_stream import Record, read_fasta, upload_stream, write_fasta
from easymsa_mcp.qc_router import (
    _selector_pairs,
    inspect_fasta,
    predict_nucleotide_plan,
    recommend_method,
)


@pytest.mark.parametrize(
    "suffix",
    [
        ".fa",
        ".fasta",
        ".fna",
        ".fas",
        ".faa",
        ".fa.gz",
        ".xz",
        ".bz2",
        ".zip",
        ".tar",
        ".tar.gz",
        ".tar.xz",
        ".tar.bz2",
    ],
)
def test_streaming_formats(tmp_path, suffix):
    path = tmp_path / ("input" + suffix)
    rows = [Record("name one", "ACGT"), Record("second", "gctT")]
    raw = [b"\xef\xbb\xbf>name one\nAC\nGT\n", b">second\ngctT"]
    if ".tar" in suffix:
        with tarfile.open(
            path, "w:" + suffix.split(".")[-1] if suffix != ".tar" else "w"
        ) as archive:
            for i, body in enumerate(raw):
                info = tarfile.TarInfo(f"../path/{i}.fa")
                info.size = len(body)
                archive.addfile(info, io.BytesIO(body))
    elif suffix == ".zip":
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("notes.txt", "ignored")
            for i, body in enumerate(raw):
                archive.writestr(f"part{i}.fasta", body)
    else:
        write_fasta(path, iter(rows))
    reader = read_fasta(path)
    assert iter(reader) is reader
    assert list(reader) == rows
    if ".tar" in suffix or suffix in (".zip", ".xz", ".bz2"):
        with upload_stream(path) as (name, stream, _):
            assert name.endswith(".fasta.gz")
            assert gzip.decompress(stream.read()) == b">name one\nACGT\n>second\ngctT\n"


@pytest.mark.parametrize(
    "seq,alphabet",
    [
        ("ACGTN", "dna"),
        ("ACGUU", "rna"),
        ("MFQLYRTEK", "protein"),
        ("ACG$T", "mixed_or_invalid"),
        ("ACGTU", "mixed_or_invalid"),
        ("", "empty"),
    ],
)
def test_alphabets(fasta, seq, alphabet):
    info = inspect_fasta(fasta(seq))
    assert info["alphabet"] == alphabet
    assert info["invalid_count"] == int("$" in seq)
    assert inspect_fasta(fasta("ACGT", "MKWVTF"))["alphabet"] == "mixed_or_invalid"


def test_summary_duplicate_headers_and_gaps(tmp_path):
    p = tmp_path / "test.fa"
    p.write_text(">same first\nACGT\n>same other\nA-NCCC\n>third\nGGGGGGGG")
    info = inspect_fasta(str(p))
    assert info["n"] == 3
    assert info["duplicate_ids"] == ["same"]
    assert (
        info["lengths"]["p25"] == 5
        and info["lengths"]["median"] == 6
        and info["lengths"]["p75"] == 7
    )
    assert info["lengths"]["mean"] == 6 and info["lengths"]["stdev"] == pytest.approx(
        (8 / 3) ** 0.5
    )
    assert info["gc_fraction"] == 13 / 16
    assert info["has_gaps"] and info["ambiguous_count"] == 1
    assert not info["is_aligned_length_uniform"]
    assert info["selector_decision"]["features"]["length_median"] == 5.0


def test_selector_ungapped_informative_records(fasta):
    path = fasta("", "----", "AC.g-UA", "ACGUAC", "NNN", "GCCC.-")
    info = inspect_fasta(path, sample_pairs=0)
    assert info["n"] == 6 and info["empty_rows"] == 2
    assert info["lengths"]["median"] == 5.0
    assert info["sampled_pairs"] == 0
    # 5-mer sets are {ACGTA}, {ACGTA, CGTAC}, {}, {}. The empty pair scores one.
    scores = [0.5, 0, 0, 0, 0, 1]
    features = info["selector_decision"]["features"]
    assert features == pytest.approx(
        {
            "n_sequences": 4.0,
            "length_median": 4.5,
            "length_std": statistics.stdev([5, 6, 3, 4]),
            "gc_std": statistics.stdev([2 / 5, 3 / 6, 0, 1]),
            "kmer_distinct": 2.0,
            "kmer_diversity": 2 / 3,
            "similarity_mean": statistics.fmean(scores),
            "similarity_std": statistics.stdev(scores),
        }
    )
    assert inspect_fasta(path)["selector_decision"] == info["selector_decision"]


@pytest.mark.parametrize("size", [0, 1, 2, 63, 64, 105])
def test_uniform_jaccard_pair_ranks(size):
    all_pairs = list(combinations(range(size), 2))
    if len(all_pairs) <= 2000:
        expected = all_pairs
    else:
        ranks = sorted(random.Random(42).sample(range(len(all_pairs)), 2000))
        expected = [all_pairs[i] for i in ranks]
    assert list(_selector_pairs(size)) == expected


@pytest.mark.parametrize("rna", [False, True])
def test_strand_check_and_sample_limit(fasta, rna):
    seq = "ACGTTACGTGCCATGACTCCTTAGTCTGATT"
    rev = "AATCAGACTAAGGAGTCATGGCACGTAACGT"
    if rna:
        seq, rev = seq.replace("T", "U"), rev.replace("T", "U")
    path = fasta(seq, seq, rev)
    info = inspect_fasta(path)
    assert info["reverse_complement_ids"] == ["row3"]
    assert info["kmer_similarity"] == 1
    assert inspect_fasta(path, 1)["reverse_complement_count"] == 0


def test_cds_hint(fasta):
    assert inspect_fasta(fasta("ATGCCCGGGTAA", "ATGTTTCCCTAG"))["cds_hint"]
    assert not inspect_fasta(fasta("ATGTAAGGGTAA"))["cds_hint"]


@pytest.mark.parametrize("size", [32768, 32769])
def test_exact_compression_threshold(tmp_path, size):
    body = b">one\n" + b"C" * (size - 5)
    path = tmp_path / "input.fa"
    path.write_bytes(body)
    with upload_stream(path) as (name, stream, content_type):
        if size == 32768:
            assert content_type == "text/plain" and stream.read() == body
        else:
            assert name.endswith(".fasta.gz") and gzip.decompress(stream.read()) == body


def test_gzip_upload_uses_requested_scratch_dir(tmp_path, monkeypatch, fasta):
    path = fasta("A" * 32768)
    scratch = tmp_path / "out" / "scratch"
    original = tempfile.TemporaryFile
    calls = []

    def capture(*args, **kwargs):
        calls.append(kwargs["dir"])
        assert scratch.is_dir()
        return original(*args, **kwargs)

    monkeypatch.setattr(tempfile, "TemporaryFile", capture)
    with upload_stream(path, scratch_dir=str(scratch)) as (name, stream, content_type):
        assert calls == [scratch]
        assert name == "input.fasta.gz" and content_type == "application/gzip"
        assert gzip.decompress(stream.read()) == (tmp_path / "in.fa").read_bytes()
    assert stream.closed and not list(scratch.iterdir())


def test_protein_hint_does_not_depend_on_distinctive_residues(fasta):
    assert inspect_fasta(fasta("MTK", "MKK", name="short.faa"))["alphabet"] == "protein"


@pytest.mark.parametrize(
    "plan,method,values,leaf_counts",
    [
        (
            "minipoa",
            "minipoa",
            (
                244.0,
                18.76755318712535,
                0.015024211195325996,
                788.0,
                0.1839402427637722,
                0.3135944726207921,
                0.11739207196365663,
            ),
            (3, 26, 4, 120),
        ),
        (
            "halign5",
            "halign5",
            (
                246.0,
                1.7554426642213128,
                0.01817489969430848,
                653.0,
                0.18540601930721182,
                0.25729040074947995,
                0.1131521568466193,
            ),
            (0, 9, 3, 20),
        ),
        (
            "fmalign2_mafft",
            "fmalign2_mafft",
            (
                248.5,
                23.120906465566478,
                0.020556595788487276,
                767.0,
                0.1821420090239848,
                0.30609274142297055,
                0.10858761930269946,
            ),
            (5, 8, 0, 8),
        ),
        (
            "mafft_auto",
            "mafft",
            (
                250.0,
                17.48352608058587,
                0.01848359666979187,
                542.0,
                0.15001383891502906,
                0.3785261085960964,
                0.13554267998396952,
            ),
            (1, 10, 6, 3),
        ),
    ],
)
def test_backend_route_examples(plan, method, values, leaf_counts):
    names = (
        "length_median",
        "length_std",
        "gc_std",
        "kmer_distinct",
        "kmer_diversity",
        "similarity_mean",
        "similarity_std",
    )
    features = dict(n_sequences=20.0, **dict(zip(names, values, strict=True)))
    classes = ["fmalign2_mafft", "halign5", "mafft_auto", "minipoa"]
    probabilities = {k: round(v / sum(leaf_counts), 8) for k, v in zip(classes, leaf_counts)}
    decision = predict_nucleotide_plan(features)
    assert decision == {
        "model_id": "easymsa-halign5-n10000-20261111",
        "selected_plan": plan,
        "selection_route": "decision_tree",
        "in_domain": True,
        "probabilities": probabilities,
        "features": features,
    }
    assert list(decision["probabilities"]) == classes
    result = recommend_method(
        "dna",
        20,
        values[0],
        selector_features=features,
        available_local_tools=("mafft", "halign", "minipoa", "supermuscle", "fmalign2"),
    )
    assert result["selector_decision"] == decision
    assert result["resolved_local_method"] == result["recommended_method"] == method
    assert result["recommended_mode"] == ("auto" if method == "mafft" else None)
    assert result["inhouse_recommended"] is (method != "mafft")
    assert result["inhouse_tool_available"] and result["recommended_tool_available"]
    assert result["recommended_install_hint"] is None


@pytest.mark.parametrize(
    "n,median,std,similarity,route,in_domain",
    [
        (12, 321, 0, 1, "out_of_domain_fallback", False),
        (19, 127, 0, 1, "out_of_domain_fallback", False),
        (20, 126.5, 0, 1, "out_of_domain_fallback", False),
        (20, 127, 0, 1, "decision_tree", True),
        (9999, 10073, 10, 1, "decision_tree", True),
        (9999, 100000, 0, 0.8, "out_of_domain_fallback", False),
        (10000, 500, 0, 0, "forced_n_gte_10000", True),
        (10001, 500, 0, 0, "forced_n_gte_10000", False),
        (100000, 100000, 0, 0, "forced_n_gte_10000", False),
        (3000, 20000, 10, 0.995, "guarded_out_of_domain", False),
        (2999, 20000, 10, 0.995, "out_of_domain_fallback", False),
        (3000, 20000, 400, 0.99, "guarded_out_of_domain", False),
        (3000, 20000, 401, 0.99, "out_of_domain_fallback", False),
        (3000, 20000, 400, 0.989, "out_of_domain_fallback", False),
        (9999, 1000000, 0, 1, "guarded_out_of_domain", False),
        (9999, 1000001, 0, 1, "out_of_domain_fallback", False),
    ],
)
def test_routing_boundaries(n, median, std, similarity, route, in_domain):
    defaults = recommend_method("dna", n, median, similarity)["selector_decision"]["features"]
    features = dict(defaults, length_std=std)
    decision = predict_nucleotide_plan(features)
    assert decision["selection_route"] == route
    assert decision["in_domain"] is in_domain
    if route != "decision_tree":
        assert decision["probabilities"] == {}
        assert decision["selected_plan"] == (
            "minipoa" if route == "out_of_domain_fallback" else "halign5"
        )


def test_summary_only_defaults_and_invalid_input(fasta):
    result = recommend_method("rna", 9999, 100000)
    assert result["recommended_method"] == "minipoa"
    assert result["selector_decision"]["features"] == {
        "n_sequences": 9999.0,
        "length_median": 100000.0,
        "length_std": 0.0,
        "gc_std": 0.02,
        "kmer_distinct": 1024.0,
        "kmer_diversity": 0.2,
        "similarity_mean": 0.8,
        "similarity_std": 0.05,
    }
    assert result["resolved_local_method"] is None
    for info in (
        inspect_fasta(fasta("---")),
        inspect_fasta(fasta("TU")),
        recommend_method("dna", 0, 1),
    ):
        assert info["recommended_method"] is info["recommended_mode"] is None
        assert info["selector_decision"] is info["recommended_install_hint"] is None
        assert info["resolved_local_method"] is None
    features = inspect_fasta(fasta("N"))["selector_decision"]["features"]
    assert features["similarity_mean"] == 1.0
    assert not any(
        features[k]
        for k in ("length_std", "gc_std", "similarity_std", "kmer_diversity", "kmer_distinct")
    )


def test_real_large_file_and_reservoir(tmp_path):
    path = tmp_path / "many.fa"
    rows = ["AAAAA"] * 2000 + ["ACGTAC"] * 8000
    write_fasta(path, (Record(str(i), seq) for i, seq in enumerate(rows)))
    result = inspect_fasta(path)
    assert result["recommended_method"] == "halign5"
    assert result["selector_decision"]["selection_route"] == "forced_n_gte_10000"
    features = result["selector_decision"]["features"]
    rng = random.Random(42)
    sample = rows[:2000]
    for i in range(2000, len(rows)):
        if (j := rng.randint(0, i)) < len(sample):
            sample[j] = rows[i]
    assert features["kmer_distinct"] == 3.0
    assert features["kmer_diversity"] == 3 / (2000 + sample.count("ACGTAC"))
    assert features["length_std"] == pytest.approx(statistics.stdev(map(len, rows)))


@pytest.mark.parametrize(
    "n,mode", [(199, "align"), (500, "align"), (501, "super5"), (1001, "super5")]
)
def test_protein_recommendation_independent_of_local_tools(n, mode):
    for tools, resolved in [
        (("mafft",), "mafft"),
        (("muscle",), "muscle"),
        (("halign",), None),
        (("supermuscle", "mafft"), "supermuscle"),
    ]:
        result = recommend_method("protein", n, 500, available_local_tools=tools)
        assert result["recommended_method"] == "supermuscle" and result["recommended_mode"] == mode
        assert result["selector_decision"] is None
        assert result["resolved_local_method"] == resolved
        assert result["inhouse_tool_available"] is (resolved == "supermuscle")
        assert result["recommended_tool_available"] is result["inhouse_tool_available"]
        if resolved != "supermuscle":
            assert (
                "conda install -c malab -c conda-forge supermuscle"
                in result["recommended_install_hint"]
            )
        else:
            assert result["recommended_install_hint"] is None


def test_bad_headers_and_empty_archive(tmp_path):
    p = tmp_path / "input.fa"
    for raw in (">\nAC", "AC"):
        p.write_text(raw)
        with pytest.raises(ValueError):
            inspect_fasta(p)
    with zipfile.ZipFile(p.with_suffix(".zip"), "w") as archive:
        archive.writestr("notes.txt", "not FASTA")
    with pytest.raises(ValueError):
        inspect_fasta(p.with_suffix(".zip"))
