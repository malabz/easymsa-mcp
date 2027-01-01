"""Streaming FASTA inspection and advisory routing, shared with the skill."""

from __future__ import annotations

import os
import sqlite3
import statistics
import sys
from collections import Counter
from functools import cache
from pathlib import Path

from .config import configure_backend_preference
from .discovery import PROTEIN_TOOLS, discover_tools
from .fasta_stream import read_fasta, temporary_index

NT = frozenset("ACGTURYSWKMBDHVN")
AA = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
GAPS = frozenset("-.")
DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
RNA_COMPLEMENT = str.maketrans("ACGURYSWKMBDHVN", "UGCAYRSWMKVHDBN")
K = 7
MAX_EXAMPLES = 20
MAX_PAIRS = 2000
_CANONICAL = frozenset("ACGTU")
_SIMPLE_NT = _CANONICAL | {"N"}
_COMMON = "ACGTN-"
_OTHER = "".join(sorted(AA - set(_COMMON + "U")))
_KNOWN_STRIP = str.maketrans("", "", _COMMON + "U." + _OTHER)
_GAP_STRIP = str.maketrans("", "", "-.")
_STOPS = ("TAA", "TAG", "TGA")
_WORD_SPACE = 1 << (2 * K)
_BASE_CODES = dict(zip(b"ACGTU", (0, 1, 2, 3, 3)))
_NT_CODES = bytes(_BASE_CODES.get(c, 16) for c in range(256))


def _numpy():
    """Keep the standalone script and explicitly disabled runs free of NumPy."""
    if sys.flags.no_site or os.environ.get("EASYMSA_DISABLE_NUMPY"):
        return None
    return _load_numpy()


@cache
def _load_numpy():
    try:
        import numpy as np
    except ImportError:
        return None
    return np


def _row_counts(row: str) -> dict[str, int]:
    """Use a byte histogram on long ASCII rows, with bounded intp conversion."""
    if len(row) >= 4096 and row.isascii() and (np := _numpy()) is not None:
        histogram = np.zeros(128, dtype=np.int64)
        step = 1024 * 1024
        for start in range(0, len(row), step):
            data = np.frombuffer(row[start : start + step].encode("ascii"), dtype=np.uint8)
            histogram += np.bincount(data, minlength=128)
        return {chr(i): int(histogram[i]) for i in histogram.nonzero()[0].tolist()}

    # Six C scans cover clean DNA. Only count rarer symbols if needed.
    counts = {}
    for symbols in (_COMMON, "U.", _OTHER):
        counts.update({c: n for c in symbols if (n := row.count(c))})
        if sum(counts.values()) == len(row):
            return counts
    counts.update(Counter(row.translate(_KNOWN_STRIP)))
    return counts


def _ungapped(row: str) -> str:
    return row.translate(_GAP_STRIP) if "-" in row or "." in row else row


class AlphabetDetector:
    """Accumulate the same file and residue hints for inspection and preparation."""

    def __init__(self, path: str | Path):
        self.protein_hint = any(suffix.lower() == ".faa" for suffix in Path(path).suffixes)
        self.letters: set[str] = set()
        self.has_nt = self.has_aa = False

    def observe(self, bases: str) -> bool:
        """Classify an uppercase row without counting every occurrence."""
        letters = {c for c in AA if c in bases}
        if extra := bases.translate(_KNOWN_STRIP):
            letters.update(extra)
        return self.observe_letters(letters)

    def observe_letters(self, letters: set[str]) -> bool:
        """Reuse the inspector's distinct non-gap symbols."""
        self.letters.update(letters)
        if not letters:
            return False
        if letters <= NT:
            if self.protein_hint:
                return False
            self.has_nt |= letters <= _SIMPLE_NT and not letters.isdisjoint(_CANONICAL)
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


def _window(sequence: str) -> str:
    # Bound CPU even for multi-megabase genomes. Use the same windows on each strand.
    if len(sequence) > 32768:
        return sequence[:16384] + "!" * K + sequence[-16384:]
    return sequence


def _nt_kmer_mask(sequence: str) -> int:
    """One bit per distinct unambiguous 7-mer, in A/C/G/T lexical order."""
    if len(sequence) < K:
        return 0
    data = _window(sequence).encode("ascii", "replace").translate(_NT_CODES)
    np = _numpy()
    if np is None:
        packed = bytearray(_WORD_SPACE // 8)
        for run in data.split(b"\x10"):
            if len(run) < K:
                continue
            word = 0
            for code in run[: K - 1]:
                word = (word << 2) | code
            for code in run[K - 1 :]:
                word = ((word << 2) | code) & (_WORD_SPACE - 1)
                packed[word >> 3] |= 1 << (word & 7)
        return int.from_bytes(packed, "little")

    codes = np.frombuffer(data, dtype=np.uint8).astype(np.uint16)
    size = len(codes) - K + 1
    words = codes[:size] << (2 * (K - 1))
    # Track invalid windows separately: the sentinel can overflow a 14-bit word.
    flags = codes[:size].copy() if codes.max() > 3 else None
    for offset in range(1, K):
        part = codes[offset : offset + size]
        words |= part << (2 * (K - 1 - offset))
        if flags is not None:
            flags |= part
    if flags is not None:
        words = words[flags < 4]
    present = np.zeros(_WORD_SPACE, dtype=np.bool_)
    present[words] = True
    return int.from_bytes(np.packbits(present, bitorder="little"), "little")


@cache
def _rc_permutation() -> list[int]:
    # Appending a base prepends its complement to the reverse word.
    codes = [0]
    for i in range(K):
        codes = [word | (base << (2 * i)) for word in codes for base in (3, 2, 1, 0)]
    return codes


def _indices(mask: int):
    for offset, byte in enumerate(mask.to_bytes(_WORD_SPACE // 8, "little")):
        while byte:
            bit = byte.bit_length() - 1
            yield offset * 8 + bit
            byte ^= 1 << bit


def _reverse_mask(mask: int) -> int:
    permutation = _rc_permutation()
    packed = bytearray(_WORD_SPACE // 8)
    for word in _indices(mask):
        rc = permutation[word]
        packed[rc >> 3] |= 1 << (rc & 7)
    return int.from_bytes(packed, "little")


def _as_words(words: int | set[str]) -> set[str]:
    """Materialize strings only for public set access or mixed-alphabet comparisons."""
    if isinstance(words, set):
        return words
    return {
        "".join("ACGT"[(word >> shift) & 3] for shift in range(2 * K - 2, -1, -2))
        for word in _indices(words)
    }


def kmers(sequence: str, is_nt: bool) -> set[str]:
    if is_nt:
        return _as_words(_nt_kmer_mask(sequence))
    sequence = _window(sequence)
    words = {sequence[i : i + K] for i in range(len(sequence) - K + 1)}
    return {word for word in words if all(c in "ACDEFGHIKLMNPQRSTVWY" for c in word)}


class KmerReference:
    """Score one informative row against the first informative row in a cohort."""

    def __init__(self, words: set[str] | int, nucleotide: bool):
        self.words = words
        if isinstance(words, int):
            self.reverse = _reverse_mask(words) if nucleotide else 0
            self.size = words.bit_count()
        else:
            self.reverse = {reverse_complement(w) for w in words} if nucleotide else set()
            self.size = len(words)

    def compare(self, words: set[str] | int) -> tuple[float, bool]:
        if isinstance(words, int) and isinstance(self.words, int):
            size = words.bit_count()
            forward_hits = (words & self.words).bit_count()
            reverse_hits = (words & self.reverse).bit_count()
        else:
            words = _as_words(words)
            size = len(words)
            forward_hits = len(words & _as_words(self.words))
            reverse_hits = len(words & _as_words(self.reverse))
        hits = max(forward_hits, reverse_hits)
        score = hits / (size + self.size - hits)
        reversed_strand = (
            reverse_hits >= 3
            and reverse_hits > 2 * forward_hits
            and reverse_hits >= 0.25 * min(size, self.size)
        )
        return score, reversed_strand


def _looks_coding(row: str, letters: set[str]) -> bool:
    if len(row) < 9 or len(row) % 3 or not letters <= _CANONICAL:
        return False
    seq = row.replace("U", "T") if "U" in letters else row
    return (
        seq.startswith("ATG")
        and seq[-3:] in _STOPS
        and all(seq[i : i + 3] not in _STOPS for i in range(3, len(seq) - 3, 3))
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
    with temporary_index() as db:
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
            row_counts = _row_counts(row)
            counts.update(row_counts)
            letters = row_counts.keys() - GAPS
            if not letters:
                empty += 1
                continue
            nucleotide = detector.observe_letters(letters)
            bases = row.translate(_GAP_STRIP) if "-" in row_counts or "." in row_counts else row
            if nucleotide:
                cds += int(_looks_coding(bases, letters))
            if len(scores) >= sample_pairs or n > sample_pairs + 1:
                continue
            words = _nt_kmer_mask(bases) if nucleotide else kmers(bases, False)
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
    if (
        alphabet == "protein"
        and detector.protein_hint
        and not detector.has_aa
        and detector.letters
        and detector.letters <= NT
    ):
        warnings.append(
            "All residues also belong to the nucleotide alphabet; "
            "protein classification relied on the .faa extension."
        )
    if alphabet == "protein" and counts["*"]:
        warnings.append("Stop markers (*) are rejected by EasyMSA SuperMUSCLE protein jobs.")
    return {
        "input_path": str(Path(input_path).expanduser().absolute()),
        "n": n,
        "sequence_count": n,
        "alphabet": alphabet,
        "mixed_t_u": alphabet == "mixed_or_invalid" and {"T", "U"} <= detector.letters <= NT,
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
