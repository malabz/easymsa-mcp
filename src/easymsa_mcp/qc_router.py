"""Streaming FASTA inspection and advisory routing, shared with the skill."""

from __future__ import annotations

import sqlite3
import statistics
from collections import Counter
from contextlib import closing
from pathlib import Path

from .config import configure_backend_preference
from .discovery import PROTEIN_TOOLS, discover_tools
from .fasta_stream import read_fasta

NT = frozenset("ACGTURYSWKMBDHVN")
AA = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
GAPS = frozenset("-.")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
K = 7
MAX_EXAMPLES = 20
MAX_PAIRS = 2000


def recommend_method(
    alphabet: str,
    n: int,
    median_length: float,
    similarity: float | None = None,
    available_local_tools: tuple[str, ...] = (),
) -> dict:
    """Explain the routing heuristic. Cloud auto delegates nucleotide selection to the server and uses SuperMUSCLE for proteins."""
    mode = None
    if alphabet == "protein":
        method = next((t for t in PROTEIN_TOOLS if t in available_local_tools), "supermuscle")
        reason = (
            "Protein cohorts use SuperMUSCLE on EasyMSA cloud "
            "(or local SuperMUSCLE / MAFFT / MUSCLE 5 / Clustal Omega)."
        )
    elif alphabet not in {"dna", "rna"}:
        method, reason = None, "Check the alphabet and nonempty records before alignment."
    elif n >= 10000:
        method, reason = "halign3", "The high-throughput guard applies at 10,000 sequences."
    elif median_length >= 15000:
        method, reason = "fmalign2_mafft", "Long sequences favor FMAlign2 with MAFFT."
    elif n >= 200 and similarity is not None and similarity >= 0.65:
        method, reason = "halign3", "High sampled k-mer overlap in a large cohort."
    elif n >= 200 and (similarity is None or similarity >= 0.15):
        method, reason = "minipoa", "Consider partial-order alignment for this intermediate cohort."
    else:
        method, reason = "mafft", "Small or divergent cohort suitable for MAFFT."
    if method in ("supermuscle", "muscle5"):
        mode = "align" if n <= 500 else "super5"
    elif method == "mafft":
        mode = "localpair" if n < 200 else "auto"
    elif method == "muscle":
        mode = "-align" if n <= 1000 else "-super5"
    return {"recommended_method": method, "recommended_mode": mode, "rationale": reason}


def _lengths(db: sqlite3.Connection, n: int, total: int, squares: int) -> dict:
    # Exact linearly interpolated quartiles over an on-disk ordered histogram.
    result = dict.fromkeys(("min", "p25", "median", "mean", "p75", "max", "stdev"), 0)
    if n:
        ranks = [(n - 1) * i / 4 for i in range(5)]
        positions = {int(r) for r in ranks} | {min(int(r) + 1, n - 1) for r in ranks}
        values = {}
        index = 0
        for length, count in db.execute("SELECT width, count FROM lengths ORDER BY width"):
            for rank in positions:
                if index <= rank < index + count:
                    values[rank] = length
            index += count
        for key, rank in zip(("min", "p25", "median", "p75", "max"), ranks):
            low = int(rank)
            result[key] = values[low] + (values[min(low + 1, n - 1)] - values[low]) * (rank - low)
        result["mean"] = total / n
        result["stdev"] = (max(0, squares * n - total * total) ** 0.5) / n
    return result


def _kmers(sequence: str, is_nt: bool) -> set[str]:
    # Bound CPU even for multi-megabase genomes. Use the same windows on each strand.
    if len(sequence) > 32768:
        sequence = sequence[:16384] + "!" * K + sequence[-16384:]
    if is_nt:
        sequence = sequence.replace("U", "T")
    allowed = "ACGT" if is_nt else "ACDEFGHIKLMNPQRSTVWY"
    words = {sequence[i : i + K] for i in range(len(sequence) - K + 1)}
    return {word for word in words if all(c in allowed for c in word)}


def _looks_coding(row: str) -> bool:
    seq = row.replace("U", "T")
    stops = {"TAA", "TAG", "TGA"}
    return (
        len(seq) >= 9
        and len(seq) % 3 == 0
        and seq.startswith("ATG")
        and seq[-3:] in stops
        and not set(seq) - set("ACGT")
        and all(seq[i : i + 3] not in stops for i in range(3, len(seq) - 3, 3))
    )


def inspect_fasta(input_path: str, sample_pairs: int = 200) -> dict:
    """Inspect a FASTA path locally. Return QC, strand warnings, routing and preference without uploading."""
    if not 0 <= sample_pairs <= MAX_PAIRS:
        raise ValueError(f"sample_pairs must be between 0 and {MAX_PAIRS}.")
    counts = Counter()
    n = total = squares = empty = cds = duplicates = checked = reversed_count = 0
    duplicate_ids, reversed_ids, scores = [], [], []
    reference, reverse, reference_id = set(), set(), None
    has_nt = has_aa = False
    protein_hint = any(x.lower() == ".faa" for x in Path(input_path).suffixes)
    with closing(sqlite3.connect("")) as db:
        db.execute("PRAGMA cache_size=-2048")
        db.execute("CREATE TABLE ids (id TEXT PRIMARY KEY, copies INTEGER) WITHOUT ROWID")
        db.execute("CREATE TABLE lengths (width INTEGER PRIMARY KEY, count INTEGER)")
        for n, record in enumerate(read_fasta(input_path), 1):
            identifier, row = record.id, record.sequence.upper()
            width = len(row)
            total += width
            squares += width * width
            db.execute(
                "INSERT INTO lengths VALUES (?,1) ON CONFLICT DO UPDATE SET count=count+1", (width,)
            )
            if not db.execute("INSERT OR IGNORE INTO ids VALUES (?,1)", (identifier,)).rowcount:
                duplicates += 1
                if (
                    len(duplicate_ids) < MAX_EXAMPLES
                    and db.execute(
                        "UPDATE ids SET copies=2 WHERE id=? AND copies=1", (identifier,)
                    ).rowcount
                ):
                    duplicate_ids.append(identifier[:128])
            counts.update(row)
            bases = row.replace("-", "").replace(".", "")
            if not bases:
                empty += 1
                continue
            letters = set(bases)
            nucleotide = letters <= NT and not protein_hint
            if nucleotide:
                has_nt |= letters <= set("ACGTUN") and bool(letters & set("ACGTU"))
                cds += int(_looks_coding(bases))
            elif letters <= AA:
                has_aa = True
            if len(scores) >= sample_pairs or n > sample_pairs + 1:
                continue
            words = _kmers(bases, nucleotide)
            if not words:
                continue
            if not reference:
                reference, reference_id = words, identifier[:128]
                if nucleotide:
                    reverse = {w.translate(COMPLEMENT)[::-1] for w in words}
                continue
            forward_hits = len(words & reference)
            reverse_hits = len(words & reverse)
            hits = max(forward_hits, reverse_hits)
            scores.append(hits / (len(words) + len(reference) - hits))
            if reverse:
                checked += 1
                if (
                    reverse_hits >= 3
                    and reverse_hits > 2 * forward_hits
                    and reverse_hits >= 0.25 * min(len(words), len(reference))
                ):
                    reversed_count += 1
                    if len(reversed_ids) < MAX_EXAMPLES:
                        reversed_ids.append(identifier[:128])
        lengths = _lengths(db, n, total, squares)

    letters = set(counts) - GAPS
    gaps = counts["-"] + counts["."]
    invalid = sum(counts[c] for c in letters - AA)
    if not letters:
        alphabet = "empty"
    elif invalid or (has_nt and has_aa):
        alphabet = "mixed_or_invalid"
    elif has_aa or protein_hint:
        alphabet = "protein"
    elif {"T", "U"} <= letters:
        alphabet = "mixed_or_invalid"
    else:
        alphabet = "rna" if "U" in letters else "dna"
    nt = alphabet in ("dna", "rna")
    canonical = sum(counts[c] for c in "ACGTU")
    ambiguous = sum(counts[c] for c in ("BXZJ" if alphabet == "protein" else "RYSWKMBDHVN"))
    similarity = statistics.fmean(scores) if scores else None
    coding = bool(nt and n and cds >= n * 0.8)
    tools = sorted(discover_tools())
    pref = configure_backend_preference()
    warnings = []
    if alphabet in ("empty", "mixed_or_invalid"):
        warnings.append("Check for mixed alphabets, invalid symbols or missing residues.")
    if duplicates:
        warnings.append(f"Found {duplicates} repeated IDs. IDs end at the first whitespace.")
    if empty:
        warnings.append(f"Found {empty} empty or all-gap rows.")
    if gaps:
        warnings.append(
            "Input contains gaps. Check whether an existing alignment should be refined."
        )
    if nt and reversed_count:
        warnings.append(
            f"{reversed_count} sampled sequences appear reverse-complemented relative to the reference."
        )
    if coding:
        warnings.append("Possible intact CDS. For dN/dS consider codon-aware PAL2NAL or MACSE.")
    if alphabet == "protein" and counts["*"]:
        warnings.append("Stop markers (*) are rejected by EasyMSA SuperMUSCLE protein jobs.")
    return {
        "input_path": str(Path(input_path).expanduser().absolute()),
        "n": n,
        "sequence_count": n,
        "alphabet": alphabet,
        "lengths": lengths,
        "is_aligned_length_uniform": bool(n and lengths["min"] == lengths["max"]),
        "has_gaps": bool(gaps),
        "gap_count": gaps,
        "empty_rows": empty,
        "duplicate_count": duplicates,
        "duplicate_ids": duplicate_ids,
        "ambiguous_count": ambiguous,
        "invalid_count": invalid,
        "gc_fraction": (counts["G"] + counts["C"]) / canonical if nt and canonical else None,
        "kmer_size": K,
        "sampled_pairs": len(scores),
        "kmer_similarity": similarity,
        "strand_reference": reference_id if nt else None,
        "strand_checked": checked if nt else 0,
        "reverse_complement_count": reversed_count if nt else 0,
        "reverse_complement_ids": reversed_ids if nt else [],
        "cds_hint": coding,
        "warnings": warnings,
        "available_local_tools": tools,
        "preference_status": {
            key: pref[key] for key in ("configured", "default_backend", "config_path")
        },
        "recommended_backend": pref["default_backend"],
        "scale_tier": "large" if n >= 10000 else "medium" if n >= 200 else "small",
        **recommend_method(alphabet, n, lengths["median"], similarity, tuple(tools)),
    }
