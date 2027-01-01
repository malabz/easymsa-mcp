import io
import json
import tarfile
import zipfile
from pathlib import Path

import pytest

from easymsa_mcp.config import config_path
from easymsa_mcp.fasta_prepare import prepare_fasta
from easymsa_mcp.fasta_stream import Record, read_fasta, write_fasta
from easymsa_mcp.qc_router import inspect_fasta

FORWARD = "ACGTTACGTGCCATGACTCCTTAGTCTGATT"
REVERSE = "AATCAGACTAAGGAGTCATGGCACGTAACGT"


def test_prepare_stops_ids_empty_and_map(tmp_path):
    source = tmp_path / "in.faa"
    target = tmp_path / "out.faa.gz"
    rows = [
        Record("name first", "MFE*-.."),
        Record("name\tsecond entry", "MFE**"),
        Record("name  third entry", "mfe"),
        Record("skip", "-.-"),
        Record("blank", ""),
        Record("only_stop", "*--"),
    ]
    write_fasta(source, rows)
    original = source.read_bytes()
    result = prepare_fasta(str(source), str(target))
    assert result["status"] == "completed"
    assert result["alphabet"] == "protein"
    assert (result["input_records"], result["written_records"]) == (6, 3)
    assert result["deduplicated_count"] == 2 and result["terminal_stops_stripped"] == 4
    assert result["dropped_empty_count"] == 3
    assert result["dropped_empty_ids"] == ["skip", "blank", "only_stop"]
    assert list(read_fasta(target)) == [
        Record("name first", "MFE-.."),
        Record("name.2\tsecond entry", "MFE"),
        Record("name.3  third entry", "mfe"),
    ]
    assert result["id_map_path"] == str(target) + ".map.json"
    changes = json.loads(Path(result["id_map_path"]).read_text(encoding="utf-8"))
    assert changes["summary"] == result
    assert len(changes["records"]) == 6
    assert changes["records"][1] == {
        "input_record": 2,
        "original_id": "name",
        "output_id": "name.2",
        "actions": ["strip_terminal_stops", "deduplicate_id"],
    }
    assert changes["records"][-1]["output_id"] is None
    assert source.read_bytes() == original
    assert not config_path().exists()


def test_reserve_later_ids_and_skip_dropped_duplicates(tmp_path):
    source = tmp_path / "in.fa"
    source.write_text(">a\n--\n>a\nAC\n>a\nGA\n>a.2\nAG\n>a\nAA\n>a.4\nTG\n")
    target = tmp_path / "out.fa"
    result = prepare_fasta(str(source), str(target))
    assert result["deduplicated_count"] == 2
    assert [r.id for r in read_fasta(target)] == ["a", "a.3", "a.2", "a.5", "a.4"]


@pytest.mark.parametrize("strip_gaps", [False, True])
def test_internal_stop_position_and_atomic_failure(tmp_path, fasta, strip_gaps):
    source = fasta("MEE*", "ML--.KE*LF*-", name="test.faa")
    target = tmp_path / "prepared.faa"
    mapping = tmp_path / "changes.json"
    target.write_bytes(b"old output")
    mapping.write_bytes(b"old map")
    with pytest.raises(ValueError, match=r"Internal stop codon .*'row2' at residue 5\."):
        prepare_fasta(
            source, str(target), id_map_path=str(mapping), strip_gaps=strip_gaps, overwrite=True
        )
    assert target.read_bytes() == b"old output"
    assert mapping.read_bytes() == b"old map"
    assert not list(tmp_path.glob(".easymsa-*"))
    result = prepare_fasta(
        source,
        str(target),
        id_map_path=str(mapping),
        strip_gaps=strip_gaps,
        allow_internal_stops=True,
        overwrite=True,
    )
    assert result["terminal_stops_stripped"] == 2
    assert result["id_map_path"] == str(mapping)
    assert list(read_fasta(target))[1].sequence == ("MLKE*LF" if strip_gaps else "ML--.KE*LF-")


def test_opt_out_and_explicit_empty_map(tmp_path):
    source = tmp_path / "unchanged.faa"
    rows = [Record("p", "MF*-."), Record("p more", "ML*"), Record("blank", "")]
    write_fasta(source, rows)
    target = tmp_path / "out.faa"
    options = {"strip_terminal_stops": False, "deduplicate_ids": False, "drop_empty": False}
    result = prepare_fasta(str(source), str(target), **options)
    assert result["id_map_path"] is None and not Path(str(target) + ".map.json").exists()
    assert list(read_fasta(target)) == rows
    mapping = tmp_path / "audit" / "map.json"
    result = prepare_fasta(
        str(source), str(target), **options, id_map_path=str(mapping), overwrite=True
    )
    assert json.loads(mapping.read_text(encoding="utf-8")) == {"summary": result, "records": []}


@pytest.mark.parametrize("rna", [False, True])
def test_explicit_iupac_reverse_complement(tmp_path, rna):
    source, target = tmp_path / "in.fa", tmp_path / "out.fa"
    seq = "acgu-ryswkmbdhvn." if rna else "acgt-ryswkmbdhvn."
    reverse = ".NBDHVKMWSRY-ACGU" if rna else ".NBDHVKMWSRY-ACGT"
    write_fasta(source, [Record("a first", seq), Record("b second", seq), Record("b third", seq)])
    result = prepare_fasta(str(source), str(target), reverse_complement_ids=["b"])
    assert result["alphabet"] == ("rna" if rna else "dna")
    assert result["reverse_complemented_count"] == 2
    assert list(read_fasta(target)) == [
        Record("a first", seq),
        Record("b second", reverse),
        Record("b.2 third", reverse),
    ]


@pytest.mark.parametrize("rna", [False, True])
def test_auto_checks_entire_cohort_with_bounded_previews(tmp_path, fasta, rna):
    forward = "RYSWKMBDHVN" + (FORWARD.replace("T", "U") if rna else FORWARD)
    reverse = (REVERSE.replace("T", "U") if rna else REVERSE) + "NBDHVKMWSRY"
    source = fasta("NN", *(["-"] * 23), *([forward] * 210), *([reverse] * 56))
    assert inspect_fasta(source)["reverse_complement_count"] == 0
    target = tmp_path / "out.fa"
    result = prepare_fasta(source, str(target), reverse_complement_ids="auto")
    assert result["dropped_empty_count"] == 23 and len(result["dropped_empty_ids"]) == 20
    assert result["reverse_complemented_count"] == 56
    assert result["reverse_complemented_ids"] == [f"row{i}" for i in range(235, 285)]
    assert [r.sequence for r in read_fasta(target)] == ["NN"] + [forward] * 266
    changes = json.loads(Path(result["id_map_path"]).read_text(encoding="utf-8"))
    assert len(changes["records"]) == 79
    assert changes["records"][-1]["original_id"] == "row290"


@pytest.mark.parametrize("request_ids", ["auto", ["row1"]])
@pytest.mark.parametrize(
    "sequence,name", [("MEKL", "protein.fa"), ("MTK", "hint.faa"), ("ACTU", "mixed.fa")]
)
def test_reverse_complement_requires_nucleotides(tmp_path, fasta, request_ids, sequence, name):
    target = tmp_path / "out.fa"
    with pytest.raises(ValueError, match="nucleotide"):
        prepare_fasta(fasta(sequence, name=name), str(target), reverse_complement_ids=request_ids)
    assert not target.exists()


@pytest.mark.parametrize("requested", [["row1", "missing"], "row1", [False]])
def test_unknown_or_invalid_ids(tmp_path, fasta, requested):
    target = tmp_path / "out.fa"
    with pytest.raises(ValueError, match="missing|list of IDs"):
        prepare_fasta(fasta("ACGT"), str(target), reverse_complement_ids=requested)
    assert not target.exists()


def test_preserve_input_and_distinct_paths(tmp_path, fasta):
    source = Path(fasta("AC-G"))
    original = source.read_bytes()
    target = tmp_path / "out.fa"
    with pytest.raises(ValueError, match="preserve"):
        prepare_fasta(str(source), str(tmp_path / "subdir" / ".." / source.name))
    for mapping in (source, target):
        with pytest.raises(ValueError, match="id_map_path"):
            prepare_fasta(str(source), str(target), id_map_path=str(mapping))
    assert source.read_bytes() == original and not target.exists()


def test_default_map_cannot_overwrite_source(tmp_path, fasta):
    source = Path(fasta("AC-G", name="clean.fa.map.json"))
    original = source.read_bytes()
    with pytest.raises(ValueError, match="id_map_path"):
        prepare_fasta(str(source), str(tmp_path / "clean.fa"), strip_gaps=True)
    assert source.read_bytes() == original


@pytest.mark.parametrize(
    "suffix", [".fa", ".fa.gz", ".fa.bz2", ".fa.xz", ".zip", ".tar.gz", ".tar.xz", ".tar.bz2"]
)
def test_supported_containers_and_gap_only_changes(tmp_path, suffix):
    source = tmp_path / ("input" + suffix)
    body = b">seq\nAC-.G\n"
    if suffix == ".zip":
        with zipfile.ZipFile(source, "w") as archive:
            archive.writestr("one.fa", body)
    elif suffix.startswith(".tar"):
        with tarfile.open(source, "w:" + source.suffix[1:]) as archive:
            member = tarfile.TarInfo("one.fa")
            member.size = len(body)
            archive.addfile(member, io.BytesIO(body))
    else:
        write_fasta(source, [Record("seq", "AC-.G")])
    target = tmp_path / ("output" + (suffix if suffix.startswith(".fa") else ".fa"))
    result = prepare_fasta(str(source), str(target), strip_gaps=True)
    assert result["gaps_stripped"] == 2 and Path(result["id_map_path"]).is_file()
    assert list(read_fasta(target)) == [Record("seq", "ACG")]
