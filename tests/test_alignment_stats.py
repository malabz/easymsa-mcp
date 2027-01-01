import math

import pytest

from easymsa_mcp.alignment_stats import extract_subalignment, summarize_alignment
from easymsa_mcp.fasta_stream import read_fasta


def test_column_metrics_and_outliers(fasta):
    path = fasta("ACGT--", "ACG---", "ACG---", "ACG---", "TTT---")
    info = summarize_alignment(path)
    assert (info["sequence_count"], info["alignment_length"], info["total_cells"]) == (5, 6, 30)
    assert info["all_gap_columns"] == 2
    assert info["gap_gt_50pct_columns"] == 3
    assert info["overall_gap_fraction"] == 14 / 30
    assert info["fully_conserved_columns"] == 0
    assert info["mean_conservation"] == pytest.approx(0.85)
    assert info["median_conservation"] == 0.8
    h = -(0.8 * math.log(0.8) + 0.2 * math.log(0.2)) / math.log(4)
    assert info["mean_normalized_entropy"] == pytest.approx(3 * h / 4)
    assert info["median_normalized_entropy"] == pytest.approx(h)
    assert info["per_sequence_gap_summary"]["median"] == 0.5
    assert info["outlier_count"] == 1
    assert info["outlier_sequences"][0]["id"] == "row5"
    assert info["outlier_sequences"][0]["mismatch_rate"] == 1


def test_fully_conserved_and_all_gap_rows(fasta):
    assert summarize_alignment(fasta("ACGT", "ACGT"))["fully_conserved_columns"] == 4
    info = summarize_alignment(fasta("ACGT", "ACGT", "A---"))
    assert info["outlier_sequences"][0]["reasons"] == ["high_gap_fraction"]
    info = summarize_alignment(fasta("---", "..."))
    assert info["mean_conservation"] is None and info["all_gap_columns"] == 3
    with pytest.raises(ValueError, match="uniform"):
        summarize_alignment(fasta("AC", "ACG"))


def test_subalignment_reference_and_filters(fasta, tmp_path):
    path = fasta("-A-CG--T", "GA-CG-AT", "TA-CA-AC")
    target = tmp_path / "out.fa.gz"
    interval = extract_subalignment(
        path, str(target), id_regex="^row[23]$", reference_id="row1", ref_start=1, ref_end=3
    )
    assert (interval["start_col"], interval["end_col"]) == (2, 5)
    assert interval["preview"] == ">row2\nA-CG\n>row3\nA-CA\n"
    assert [r.sequence for r in read_fasta(target)] == ["A-CG", "A-CA"]
    result = extract_subalignment(path, str(target), sequence_ids=["row1"], start_col=5, end_col=8)
    assert result["preview"] == ">row1\nG--T\n"
    assert result["alignment_length"] == 4


@pytest.mark.parametrize("n,width,inline", [(25, 120, True), (26, 120, False), (25, 121, False)])
def test_preview_bound(tmp_path, fasta, n, width, inline):
    result = extract_subalignment(fasta(*(["A" * width] * n)), str(tmp_path / "out.fa"))
    assert ("preview" in result) == inline
    assert len(list(read_fasta(result["output_path"]))) == n


@pytest.mark.parametrize(
    "options",
    [
        {"ref_start": 1},
        {"reference_id": "row1", "ref_start": 1, "ref_end": 9},
        {"start_col": 0},
        {"end_col": 4},
        {"id_regex": "["},
        {"sequence_ids": ["row2", "absent"]},
        {"reference_id": "row1", "ref_start": 1, "ref_end": 1, "start_col": 1},
        {"id_regex": "never"},
        {"sequence_ids": ["row1"], "id_regex": "row1"},
    ],
)
def test_invalid_slice_preserves_destination(fasta, tmp_path, options):
    target = tmp_path / "existing.fa"
    target.write_text("old")
    with pytest.raises(ValueError):
        extract_subalignment(fasta("ACG", "TGC"), str(target), **options)
    assert target.read_text() == "old"
