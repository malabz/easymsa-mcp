"""Column-wise audits and inclusive coordinate extraction for aligned FASTA."""

from __future__ import annotations

import math
import os
import re
import statistics
from array import array
from functools import cache
from pathlib import Path

from .bundle import JOB_FILE
from .config import atomic_path
from .fasta_stream import Record, read_fasta, write_fasta
from .models import AlignmentSummary
from .output_paths import (
    MANAGED_OUTPUTS,
    RUN_LOCK,
    STAGE_PREFIXES,
    SUBMIT_LOCK,
    check_new_file,
    reserve_output,
)
from .qc_router import GAPS, NT, _numpy

_NORMALIZE = bytes.maketrans(b"abcdefghijklmnopqrstuvwxyz.", b"ABCDEFGHIJKLMNOPQRSTUVWXYZ-")
_GAP = ord("-")
_BATCH_ROWS = 2048
_BLOCK_BYTES = 16 * 1024 * 1024
_BYTE_ROWS = 255
# Leave room for the copies made by unique(), reduction outputs and index arrays.
_TILE_BYTES = 4 * 1024 * 1024
_MAX_TILE_WIDTH = 65536


def _uniform_rows(path: str):
    width = None
    for number, record in enumerate(read_fasta(path), 1):
        if width is None:
            width = len(record.sequence)
            if not width:
                raise ValueError("An alignment must contain at least one column.")
        elif len(record.sequence) != width:
            raise ValueError(
                f"Alignment rows must have uniform length. Record {number} ('{record.id}') has "
                f"length {len(record.sequence)}, first row length {width}. "
                "Run 'easymsa-mcp align' first if the sequences are unaligned."
            )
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


def _normalized_rows(path: str):
    for record in _uniform_rows(path):
        if not record.sequence.isascii():
            raise ValueError("Alignment contains non-ASCII residues.")
        yield record.id[:128], record.sequence.encode("ascii").translate(_NORMALIZE)


def _blocks(path: str, np):
    """Reuse one buffer. Views remain valid until the next iteration."""
    buf = None
    used = 0
    ids = []
    for identifier, row in _normalized_rows(path):
        if buf is None:
            width = len(row)
            batch_rows = max(1, min(_BATCH_ROWS, _BLOCK_BYTES // width))
            if width > _BLOCK_BYTES:
                # Avoid another full copy when a single record exceeds the budget.
                yield np.frombuffer(row, dtype=np.uint8).reshape(1, width), [identifier]
                continue
            buf = memoryview(bytearray(batch_rows * width))
        buf[used : used + width] = row
        used += width
        ids.append(identifier)
        if used == len(buf):
            yield np.frombuffer(buf, dtype=np.uint8).reshape(batch_rows, width), ids
            ids = []
            used = 0
    if used:
        yield np.frombuffer(buf[:used], dtype=np.uint8).reshape(len(ids), width), ids


def _tiles(block):
    rows, width = block.shape
    step = min(width, _MAX_TILE_WIDTH, max(1024, _TILE_BYTES // rows))
    for start in range(0, width, step):
        selection = slice(start, start + step)
        yield selection, block[:, selection]


def _column_counts(tile, symbol: int, np):
    """Sum eight adjacent 0/1 byte counters with each uint64 addition."""
    rows, width = tile.shape
    aligned = width - width % 8
    if not aligned or rows < 8:
        return np.count_nonzero(tile == symbol, axis=0)
    counts = np.zeros(width, dtype=np.int64)
    # Both views use native byte order. No byte can carry into its neighbor
    # until the 256th row, so widen to int64 before then.
    for start in range(0, rows, _BYTE_ROWS):
        hits = tile[start : start + _BYTE_ROWS, :aligned] == symbol
        counts[:aligned] += hits.view(np.uint64).sum(axis=0).view(np.uint8)
    if aligned < width:
        counts[aligned:] = np.count_nonzero(tile[:, aligned:] == symbol, axis=0)
    return counts


def _count_numpy(path: str, np):
    columns = {}
    n = 0
    for block, ids in _blocks(path, np):
        n += len(ids)
        for selection, tile in _tiles(block):
            remaining = tile.size
            for symbol, values in columns.items():
                counts = _column_counts(tile, symbol, np)
                values[selection] += counts
                remaining -= int(counts.sum())
            # Most tiles reuse the same alphabet. Only discover new symbols if
            # the exact counts leave some cells unaccounted for.
            if remaining:
                for symbol in np.unique(tile).tolist():
                    if symbol not in columns:
                        values = np.zeros(block.shape[1], dtype=np.int64)
                        values[selection] = _column_counts(tile, symbol, np)
                        columns[symbol] = values
    return n, {key: memoryview(values) for key, values in columns.items()}


@cache
def _indicator(symbol: int) -> bytes:
    """Translation table producing one byte per column, either 0 or 1."""
    return bytes(symbol) + b"\x01" + bytes(255 - symbol)


def _count_python(path: str):
    # Treat each byte of a big integer as an independent counter. Flush every
    # 255 rows, before an addition could carry into the neighboring column.
    columns = {}
    packed = {}
    alphabet = b""

    def flush():
        for symbol, word in packed.items():
            values = columns[symbol]
            for j, count in enumerate(word.to_bytes(width, "little")):
                values[j] += count
            packed[symbol] = 0

    for n, (_, row) in enumerate(_normalized_rows(path), 1):
        width = len(row)
        if unknown := row.translate(None, alphabet):
            for symbol in set(unknown):
                columns[symbol] = array("Q", [0]) * width
                packed[symbol] = 0
            alphabet = bytes(columns)
        for symbol in packed:
            packed[symbol] += int.from_bytes(row.translate(_indicator(symbol)), "little")
        if n % _BYTE_ROWS == 0:
            flush()
    if n % _BYTE_ROWS:
        flush()
    return n, columns


def _column_stats(n: int, columns: dict):
    """Both engines expose Python integer counts in deterministic ASCII order."""
    width = len(next(iter(columns.values())))
    gap_counts = columns.pop(_GAP, None)
    is_nt = bool(columns) and all(chr(symbol) in NT for symbol in columns)
    log_base = math.log(max(4 if is_nt else 20, len(columns)))
    conserved = all_gap = majority_gap = 0
    conservation, entropies = array("d"), array("d")
    ordered = sorted(columns.items())
    consensus = {symbol: bytearray(width) for symbol in columns}
    for col in range(width):
        gaps = gap_counts[col] if gap_counts is not None else 0
        majority_gap += 2 * gaps > n
        observed = n - gaps
        if not observed:
            all_gap += 1
            continue
        counts = {symbol: value for symbol, values in ordered if (value := values[col])}
        high = max(counts.values())
        # All tied modes count as matches, independent of FASTA row order.
        for symbol, count in counts.items():
            if count == high:
                consensus[symbol][col] = 1
        conserved += high == n
        conservation.append(high / observed)
        entropy = -sum((v / observed) * math.log(v / observed) for v in counts.values())
        entropies.append(entropy / log_base)
    metrics = {
        "sequence_count": n,
        "alignment_length": width,
        "total_cells": n * width,
        "overall_gap_fraction": sum(gap_counts) / (n * width) if gap_counts is not None else 0.0,
        "all_gap_columns": all_gap,
        "gap_gt_50pct_columns": majority_gap,
        "fully_conserved_columns": conserved,
        "mean_conservation": statistics.fmean(conservation) if conservation else None,
        "median_conservation": _median(conservation),
        "mean_normalized_entropy": statistics.fmean(entropies) if entropies else None,
        "median_normalized_entropy": _median(entropies),
    }
    return metrics, consensus, is_nt


def _row_rates(identifier: str, width: int, gaps: int, matches: int):
    residues = width - gaps
    return identifier, gaps / width, (residues - matches) / residues if residues else None


def _rows_python(path: str, consensus: dict):
    masks = [(_indicator(sym), int.from_bytes(bits, "little")) for sym, bits in consensus.items()]
    rows = []
    for identifier, row in _normalized_rows(path):
        matches = sum(
            (int.from_bytes(row.translate(table), "little") & mask).bit_count()
            for table, mask in masks
        )
        rows.append(_row_rates(identifier, len(row), row.count(_GAP), matches))
    return rows


def _mode_vectors(consensus: dict, width: int, np):
    """One or two direct byte comparisons are faster than indirect lookup."""
    # ASCII inputs cannot match the sentinel, including at all-gap columns.
    modes = np.full((2, width), 128, dtype=np.uint8)
    for symbol, mask in consensus.items():
        selected = np.frombuffer(mask, dtype=np.bool_)
        if np.any(selected & (modes[1] != 128)):
            return None
        modes[1, selected] = modes[0, selected]
        modes[0, selected] = symbol
    return modes if np.any(modes[1] != 128) else modes[:1]


def _match_table(consensus: dict, width: int, np):
    # Use compact row indices for ultra-wide alignments. Index zero never matches.
    remap = None
    if width > _MAX_TILE_WIDTH:
        remap = np.zeros(128, dtype=np.uint8)
        for index, symbol in enumerate(consensus, 1):
            remap[symbol] = index
    match_lut = np.zeros((128 if remap is None else len(consensus) + 1, width), dtype=np.bool_)
    for symbol, mask in consensus.items():
        match_lut[symbol if remap is None else remap[symbol]] = np.frombuffer(mask, dtype=np.bool_)
    return match_lut, remap


def _tile_row_counts(mask, np):
    # For long contiguous rows the flat count_nonzero kernel avoids widening
    # every cell to an integer for the axis reduction.
    if mask.shape[1] >= 2048:
        return np.fromiter(map(np.count_nonzero, mask), dtype=np.int64, count=len(mask))
    return np.count_nonzero(mask, axis=1)


def _rows_numpy(path: str, consensus: dict, width: int, has_gaps: bool, np):
    modes = _mode_vectors(consensus, width, np)
    if modes is None:
        match_lut, remap = _match_table(consensus, width, np)
    rows = []
    for block, ids in _blocks(path, np):
        gaps = np.zeros(len(ids), dtype=np.int64)
        matches = np.zeros(len(ids), dtype=np.int64)
        for selection, tile in _tiles(block):
            if has_gaps:
                gaps += _tile_row_counts(tile == _GAP, np)
            if modes is not None:
                for mode in modes:
                    matches += _tile_row_counts(tile == mode[selection], np)
                continue
            symbols = tile if remap is None else remap[tile]
            matches += _tile_row_counts(
                match_lut[:, selection][symbols, np.arange(tile.shape[1])], np
            )
        for i, identifier in enumerate(ids):
            rows.append(_row_rates(identifier, width, int(gaps[i]), int(matches[i])))
    return rows


def summarize_alignment(input_path: str) -> dict:
    """Audit equal-length FASTA rows. Compute non-gap consensus and normalized entropy in two passes."""
    np = _numpy()
    n, columns = _count_python(input_path) if np is None else _count_numpy(input_path, np)
    has_gaps = _GAP in columns
    metrics, consensus, is_nt = _column_stats(n, columns)
    del columns
    if np is None:
        rows = _rows_python(input_path, consensus)
    else:
        rows = _rows_numpy(input_path, consensus, metrics["alignment_length"], has_gaps, np)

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
        **metrics,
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
    overwrite: bool = False,
) -> dict:
    """Select IDs or an ID regex and 1-based inclusive columns or ungapped reference coordinates.

    Use overwrite=True to replace an ordinary file. Managed run artifacts are protected.
    """
    target = Path(output_path).expanduser().absolute()
    with reserve_output(target):
        if target.is_dir():
            raise ValueError(
                f"Output path '{target}' is a directory; provide an output file path such as "
                f"'{target / 'slice.fasta'}'."
            )
        name = os.path.normcase(target.name)
        if (name in MANAGED_OUTPUTS or name.startswith(STAGE_PREFIXES)) and any(
            (target.parent / marker).exists()
            for marker in ("alignment_report.json", JOB_FILE, RUN_LOCK, SUBMIT_LOCK)
        ):
            raise ValueError(
                f"Refusing to overwrite managed run artifact '{target}'. "
                f"Write the slice to a separate file such as '{target.parent / 'slice.fasta'}'."
            )
        if not overwrite:
            check_new_file(target)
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
