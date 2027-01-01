import gzip
import io
import tarfile
import tempfile
import zipfile

import pytest

from easymsa_mcp.fasta_stream import Record, read_fasta, upload_stream, write_fasta
from easymsa_mcp.qc_router import inspect_fasta, recommend_method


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
    "n,length,score,expected",
    [
        (10000, 25000, 0, "halign3"),
        (9999, 15000, 1, "fmalign2_mafft"),
        (200, 100, 0.9, "halign3"),
        (300, 500, 0.3, "minipoa"),
        (4, 990, 0.01, "mafft"),
        (201, 500, 0.03, "mafft"),
    ],
)
def test_routing(n, length, score, expected):
    assert recommend_method("dna", n, length, score)["recommended_method"] == expected


def test_real_large_file_and_protein_modes(tmp_path):
    path = tmp_path / "many.fa"
    write_fasta(path, (Record(str(i), "ACGT") for i in range(10000)))
    assert inspect_fasta(path)["recommended_method"] == "halign3"
    assert recommend_method("protein", 500, 500)["recommended_method"] == "supermuscle"
    assert recommend_method("protein", 500, 500)["recommended_mode"] == "align"
    assert recommend_method("protein", 501, 500)["recommended_mode"] == "super5"
    assert (
        recommend_method("protein", 199, 500, available_local_tools=("mafft",))["recommended_mode"]
        == "localpair"
    )
    assert (
        recommend_method("protein", 200, 500, available_local_tools=("mafft",))["recommended_mode"]
        == "auto"
    )
    for n, mode in ((1000, "-align"), (1001, "-super5")):
        result = recommend_method("protein", n, 10, available_local_tools=("muscle",))
        assert result["recommended_method"] == "muscle" and result["recommended_mode"] == mode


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
