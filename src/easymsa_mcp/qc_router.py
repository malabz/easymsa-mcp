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
DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
RNA_COMPLEMENT = str.maketrans("ACGURYSWKMBDHVN", "UGCAYRSWMKVHDBN")
K = 7
MAX_EXAMPLES = 20
MAX_PAIRS = 2000


class AlphabetDetector:
    """Accumulate the same file and residue hints for inspection and preparation."""

    def __init__(self, path: str | Path):
        self.protein_hint = any(suffix.lower() == ".faa" for suffix in Path(path).suffixes)
        self.letters: set[str] = set()
        self.has_nt = self.has_aa = False

    def observe(self, bases: str) -> bool:
        """Record an uppercase, ungapped row and return whether it looks nucleotide."""
        letters = set(bases)
        self.letters.update(letters)
        if not letters:
            return False
        if letters <= NT and not self.protein_hint:
            self.has_nt |= letters <= set("ACGTUN") and bool(letters & set("ACGTU"))
            return True
        if letters <= AA:
            self.has_aa = True
        return False

    @property
    def alphabet(self) -> str:
        if not self.letters:
            return "empty"
        if self.letters - AA or (self.has_nt and self.has_aa):
            return "mixed_or_invalid"
        if self.has_aa or self.protein_hint:
            return "protein"
        if {"T", "U"} <= self.letters:
            return "mixed_or_invalid"
        return "rna" if "U" in self.letters else "dna"


def reverse_complement(sequence: str, *, rna: bool = False) -> str:
    return sequence.upper().translate(RNA_COMPLEMENT if rna else DNA_COMPLEMENT)[::-1]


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


def kmers(sequence: str, is_nt: bool) -> set[str]:
    # Bound CPU even for multi-megabase genomes. Use the same windows on each strand.
    if len(sequence) > 32768:
        sequence = sequence[:16384] + "!" * K + sequence[-16384:]
    if is_nt:
        sequence = sequence.replace("U", "T")
    allowed = "ACGT" if is_nt else "ACDEFGHIKLMNPQRSTVWY"
    words = {sequence[i : i + K] for i in range(len(sequence) - K + 1)}
    return {word for word in words if all(c in allowed for c in word)}


class KmerReference:
    """Score one informative row against the first informative row in a cohort."""

    def __init__(self, words: set[str], nucleotide: bool):
        self.words = words
        self.reverse = {reverse_complement(w) for w in words} if nucleotide else set()

    def compare(self, words: set[str]) -> tuple[float, bool]:
        forward_hits = len(words & self.words)
        reverse_hits = len(words & self.reverse)
        hits = max(forward_hits, reverse_hits)
        score = hits / (len(words) + len(self.words) - hits)
        reversed_strand = (
            reverse_hits >= 3
            and reverse_hits > 2 * forward_hits
            and reverse_hits >= 0.25 * min(len(words), len(self.words))
        )
        return score, reversed_strand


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
    reference = reference_id = None
    detector = AlphabetDetector(input_path)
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
            nucleotide = detector.observe(bases)
            if nucleotide:
                cds += int(_looks_coding(bases))
            if len(scores) >= sample_pairs or n > sample_pairs + 1:
                continue
            words = kmers(bases, nucleotide)
            if not words:
                continue
            if reference is None:
                reference = KmerReference(words, nucleotide)
                reference_id = identifier[:128]
                continue
            score, reversed_strand = reference.compare(words)
            scores.append(score)
            if reference.reverse:
                checked += 1
                if reversed_strand:
                    reversed_count += 1
                    if len(reversed_ids) < MAX_EXAMPLES:
                        reversed_ids.append(identifier[:128])
        lengths = _lengths(db, n, total, squares)

    gaps = counts["-"] + counts["."]
    invalid = sum(counts[c] for c in detector.letters - AA)
    alphabet = detector.alphabet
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
