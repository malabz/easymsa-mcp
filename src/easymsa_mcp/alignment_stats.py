"""Column-wise audits and inclusive coordinate extraction for aligned FASTA."""

from __future__ import annotations

import math
import re
import statistics
from array import array
from pathlib import Path

from .config import atomic_path
from .fasta_stream import Record, read_fasta, write_fasta
from .models import AlignmentSummary
from .qc_router import GAPS, NT


def _uniform_rows(path: str):
    width = None
    for record in read_fasta(path):
        if width is None:
            width = len(record.sequence)
            if not width:
                raise ValueError("An alignment must contain at least one column.")
        elif len(record.sequence) != width:
            raise ValueError("Alignment rows must have uniform length.")
        yield record
    if width is None:
        raise ValueError("The alignment contains no records.")


def _median(data):
    return statistics.median(data) if data else None


def _distribution(values: list[float]) -> tuple[dict[str, float], float]:
    """Return a summary and the median absolute deviation for the observed rows."""
    if not values:
        return dict.fromkeys(("min", "median", "mean", "max"), 0.0), 0.0
    med = statistics.median(values)
    mad = statistics.median(abs(x - med) for x in values)
    return {
        "min": min(values),
        "median": med,
        "mean": statistics.fmean(values),
        "max": max(values),
    }, mad


def summarize_alignment(input_path: str) -> dict:
    """Audit equal-length FASTA rows. Compute non-gap consensus and normalized entropy in two passes."""
    # Packed arrays scale with alignment width and alphabet, independent of row count.
    columns = {}
    for n, record in enumerate(_uniform_rows(input_path), 1):
        row = record.sequence.upper().replace(".", "-")
        width = len(row)
        if not row.isascii():
            raise ValueError("Alignment contains non-ASCII residues.")
        for symbol in set(row) - columns.keys():
            columns[symbol] = array("Q", [0]) * width
        for j, symbol in enumerate(row):
            columns[symbol][j] += 1
    gap_counts = columns.pop("-", None)
    is_nt = bool(columns) and columns.keys() <= NT
    base = max(4 if is_nt else 20, len(columns))
    conserved = all_gap = majority_gap = 0
    conservation, entropies = [], []
    consensus = []
    for col in range(width):
        gaps = gap_counts[col] if gap_counts is not None else 0
        majority_gap += 2 * gaps > n
        observed = n - gaps
        if not observed:
            all_gap += 1
            consensus.append("")
            continue
        counts = {symbol: values[col] for symbol, values in columns.items() if values[col]}
        high = max(counts.values())
        # All tied modes count as matches, independent of FASTA row order.
        consensus.append("".join(sorted(k for k, v in counts.items() if v == high)))
        conserved += high == n
        conservation.append(high / observed)
        entropy = -sum((v / observed) * math.log(v / observed) for v in counts.values())
        entropies.append(entropy / math.log(base))
    rows = []
    for record in _uniform_rows(input_path):
        row = record.sequence.upper()
        residues = width - row.count("-") - row.count(".")
        gap_fraction = (width - residues) / width
        mismatches = sum(c not in choices for c, choices in zip(row, consensus) if c not in GAPS)
        mismatch_rate = mismatches / residues if residues else None
        rows.append((record.id[:128], gap_fraction, mismatch_rate))

    gaps, gap_mad = _distribution([gap for _, gap, _ in rows])
    observed_mismatches = [rate for _, _, rate in rows if rate is not None]
    mismatch, mismatch_mad = _distribution(observed_mismatches)
    gap_limit = gaps["median"] + max(0.30, 3.5 * gap_mad)
    mismatch_limit = mismatch["median"] + max(0.20, 3.5 * mismatch_mad)
    outliers = []
    outlier_count = 0
    for identifier, gap_fraction, mismatch_rate in rows:
        reasons = []
        if gap_fraction > 0.50 or gap_fraction > gap_limit:
            reasons.append("high_gap_fraction")
        if mismatch_rate is not None:
            extreme = mismatch_rate > (0.65 if is_nt else 0.80)
            conserved_nt = is_nt and mismatch["median"] <= 0.20 and mismatch_rate > 0.35
            divergent = (
                len(observed_mismatches) >= 4
                and mismatch_rate > (0.25 if is_nt else 0.35)
                and mismatch_rate > mismatch_limit
            )
            if extreme or conserved_nt or divergent:
                reasons.append("high_mismatch_rate")
        if reasons:
            outlier_count += 1
            if len(outliers) < 25:
                outliers.append(
                    {
                        "id": identifier,
                        "gap_fraction": gap_fraction,
                        "mismatch_rate": mismatch_rate,
                        "reasons": reasons,
                    }
                )
    return AlignmentSummary(
        sequence_count=n,
        alignment_length=width,
        total_cells=n * width,
        overall_gap_fraction=sum(gap_counts) / (n * width) if gap_counts is not None else 0.0,
        all_gap_columns=all_gap,
        gap_gt_50pct_columns=majority_gap,
        fully_conserved_columns=conserved,
        mean_conservation=statistics.fmean(conservation) if conservation else None,
        median_conservation=_median(conservation),
        mean_normalized_entropy=statistics.fmean(entropies) if entropies else None,
        median_normalized_entropy=_median(entropies),
        per_sequence_gap_summary=gaps,
        per_sequence_mismatch_summary=mismatch,
        outlier_count=outlier_count,
        outlier_sequences=outliers,
    ).model_dump(mode="json")


def _reference_bounds(path: str, reference_id: str, start: int, end: int) -> tuple[int, int]:
    result = None
    for record in _uniform_rows(path):
        if record.id != reference_id:
            continue
        if result is not None:
            raise ValueError("Reference ID is not unique.")
        index = 0
        for column, char in enumerate(record.sequence, 1):
            if char in GAPS:
                continue
            index += 1
            if index == start:
                first = column
            if index == end:
                result = first, column
                break
        if result is None:
            raise ValueError("Reference coordinates exceed ungapped length.")
    if result is None:
        raise ValueError("Reference ID was not found.")
    return result


def extract_subalignment(
    input_path: str,
    output_path: str,
    sequence_ids: list[str] | None = None,
    id_regex: str | None = None,
    start_col: int | None = None,
    end_col: int | None = None,
    reference_id: str | None = None,
    ref_start: int | None = None,
    ref_end: int | None = None,
) -> dict:
    """Select IDs or an ID regex and 1-based inclusive columns or ungapped reference coordinates."""
    target = Path(output_path).expanduser().absolute()
    if target.resolve() == Path(input_path).expanduser().resolve():
        raise ValueError("Use a different output path to preserve the input.")
    if sequence_ids is not None and id_regex is not None:
        raise ValueError("Choose sequence_ids or id_regex.")
    wanted = set(sequence_ids) if sequence_ids is not None else None
    try:
        pattern = re.compile(id_regex) if id_regex is not None else None
    except re.error as exc:
        raise ValueError(f"Invalid id_regex: {exc}") from exc
    if any(v is not None for v in (reference_id, ref_start, ref_end)):
        if start_col is not None or end_col is not None:
            raise ValueError("Column and reference coordinates cannot be combined.")
        if (
            not reference_id
            or ref_start is None
            or ref_end is None
            or not 1 <= ref_start <= ref_end
        ):
            raise ValueError(
                "Provide reference_id and a positive inclusive ref_start to ref_end interval."
            )
        start_col, end_col = _reference_bounds(input_path, reference_id, ref_start, ref_end)
    first = 1 if start_col is None else start_col
    last = end_col
    preview = []
    count = 0
    missing = wanted.copy() if wanted is not None else set()

    def selected():
        nonlocal last, count
        for row in _uniform_rows(input_path):
            if last is None:
                last = len(row.sequence)
            if not 1 <= first <= last <= len(row.sequence):
                raise ValueError("Column interval is outside the alignment.")
            if wanted is not None and row.id not in wanted:
                continue
            if pattern is not None and not pattern.search(row.id):
                continue
            missing.discard(row.id)
            count += 1
            seq = row.sequence[first - 1 : last]
            if count <= 25 and len(seq) <= 120:
                preview.append(f">{row.id[:128]}\n{seq}\n")
            yield Record(row.header, seq)
        if not count:
            raise ValueError("No matching sequence IDs.")
        if missing:
            raise ValueError(f"{len(missing)} requested sequence IDs were not found.")

    with atomic_path(target) as stage:
        write_fasta(stage, selected())
    result = {
        "output_path": str(target),
        "sequence_count": count,
        "alignment_length": last - first + 1,
        "start_col": first,
        "end_col": last,
    }
    if count <= 25 and last - first + 1 <= 120:
        result["preview"] = "".join(preview)
    return result
