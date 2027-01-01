import math
from itertools import combinations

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
    assert info["per_sequence_mismatch_summary"] == {
        "min": 0.0,
        "median": 0.0,
        "mean": 0.2,
        "max": 1.0,
    }
    assert info["outlier_count"] == 1
    assert info["outlier_sequences"][0]["id"] == "row5"
    assert info["outlier_sequences"][0]["mismatch_rate"] == 1


def test_fully_conserved_and_all_gap_rows(fasta):
    assert summarize_alignment(fasta("ACGT", "ACGT"))["fully_conserved_columns"] == 4
    info = summarize_alignment(fasta("ACGT", "ACGT", "A---"))
    assert info["outlier_sequences"][0]["reasons"] == ["high_gap_fraction"]
    info = summarize_alignment(fasta("---", "..."))
    assert info["mean_conservation"] is None and info["all_gap_columns"] == 3
    assert info["per_sequence_mismatch_summary"] == dict.fromkeys(
        ("min", "median", "mean", "max"), 0
    )
    assert all(r["mismatch_rate"] is None for r in info["outlier_sequences"])
    with pytest.raises(ValueError, match="uniform"):
        summarize_alignment(fasta("AC", "ACG"))


def test_divergent_protein_family_and_contaminant(fasta):
    # Nine shared sites and one shared site per pair give 10/24 pairwise identity.
    # Each row disagrees with the consensus at ten of the fifteen variable sites.
    family = [
        "MPELQFKIT" + "".join("L" if i in pair else aa for pair in combinations(range(6), 2))
        for i, aa in enumerate("ACDEFG")
    ]
    info = summarize_alignment(fasta(*family))
    assert info["outlier_count"] == 0 and info["outlier_sequences"] == []
    assert set(info["per_sequence_mismatch_summary"].values()) == {10 / 24}

    info = summarize_alignment(fasta(*family, "MPEWSRTNHYIKWVISPRHMQVTN"))
    assert info["per_sequence_mismatch_summary"]["median"] == 10 / 24
    assert info["outlier_count"] == 1
    assert info["outlier_sequences"] == [
        {
            "id": "row7",
            "gap_fraction": 0.0,
            "mismatch_rate": 0.875,
            "reasons": ["high_mismatch_rate"],
        }
    ]


@pytest.mark.parametrize(
    "symbol,errors,flagged",
    [
        ("T", [0, 0, 0, 3], True),  # Relative nucleotide threshold below 35%.
        ("T", [0, 0, 4], True),  # Conserved nucleotides, even in a small cohort.
        ("T", [0, 0, 3], False),
        ("E", [0, 0, 0, 3], False),  # Protein floor.
        ("E", [0, 0, 0, 4], True),
        ("E", [0, 0, 8], False),  # Three observations, exactly 80%.
        ("E", [0, 0, 9], True),
    ],
)
def test_relative_and_absolute_mismatch_cutoffs(fasta, symbol, errors, flagged):
    rows = [symbol * k + "A" * (10 - k) for k in errors]
    info = summarize_alignment(fasta(*rows, "-" * 10))
    assert info["per_sequence_mismatch_summary"]["mean"] == pytest.approx(
        sum(errors) / 10 / len(errors)
    )
    outliers = [r["id"] for r in info["outlier_sequences"] if "high_mismatch_rate" in r["reasons"]]
    assert outliers == ([f"row{len(rows)}"] if flagged else [])


@pytest.mark.parametrize(
    "symbol,errors,flagged", [("G", 6, False), ("G", 7, True), ("E", 7, False)]
)
def test_mismatch_mad_and_nucleotide_ceiling(fasta, symbol, errors, flagged):
    # Rates of 0, 0, 0.3, 0.4 and 0.6 or 0.7 give a median and MAD of 0.3.
    rows = ["A" * 10, "A" * 10, "TTTAAAAAAA", "CCCCAAAAAA", symbol * errors + "A" * (10 - errors)]
    info = summarize_alignment(fasta(*rows))
    assert info["per_sequence_mismatch_summary"]["median"] == 0.3
    assert [r["id"] for r in info["outlier_sequences"]] == (["row5"] if flagged else [])


def test_gap_variability_changes_relative_cutoff(fasta):
    tight = summarize_alignment(fasta("AAAA", "AAAA", "AAAA", "AA--"))
    assert tight["outlier_count"] == 1
    broad = summarize_alignment(fasta("AAAA", "AAAA", "AAA-", "AA--"))
    assert broad["outlier_count"] == 0


def test_subalignment_reference_and_filters(fasta, tmp_path):
    path = fasta("-A-CG--T", "GA-CG-AT", "TA-CA-AC")
    target = tmp_path / "out.fa.gz"
    interval = extract_subalignment(
        path, str(target), id_regex="^row[23]$", reference_id="row1", ref_start=1, ref_end=3
    )
    assert (interval["start_col"], interval["end_col"]) == (2, 5)
    assert interval["preview"] == ">row2\nA-CG\n>row3\nA-CA\n"
    assert [r.sequence for r in read_fasta(target)] == ["A-CG", "A-CA"]
    result = extract_subalignment(
        path, str(target), sequence_ids=["row1"], start_col=5, end_col=8, overwrite=True
    )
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
        extract_subalignment(fasta("ACG", "TGC"), str(target), overwrite=True, **options)
    assert target.read_text() == "old"
