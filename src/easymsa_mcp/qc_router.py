"""Streaming FASTA inspection and advisory routing, shared with the skill."""

from __future__ import annotations

import base64
import json
import math
import os
import random
import sqlite3
import statistics
import sys
import zlib
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import combinations
from pathlib import Path

from ._tree_data import _DECISION_TREE_Z85
from .config import configure_backend_preference
from .discovery import (
    INHOUSE_METHODS,
    INHOUSE_TOOLS,
    TOOL_KEY,
    discover_tools,
    install_hint,
    resolve_auto_method,
    source_build_hint,
)
from .fasta_stream import read_fasta, temporary_index

NT = frozenset("ACGTURYSWKMBDHVN")
AA = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
GAPS = frozenset("-.")
DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
RNA_COMPLEMENT = str.maketrans("ACGURYSWKMBDHVN", "UGCAYRSWMKVHDBN")
K = 7
MAX_EXAMPLES = 20
MAX_PAIRS = 2000
MODEL_ID = "easymsa-halign5-n10000-20261111"
KMER_SAMPLE_SIZE = 2000
SELECTOR_SEED = 42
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


@cache
def _decision_tree() -> dict:
    path = Path(__file__).resolve().parent / "assets" / "decision_tree.json"
    try:
        data = path.read_bytes()
    except FileNotFoundError:
        data = zlib.decompress(base64.b85decode(_DECISION_TREE_Z85))
    return json.loads(data)


def predict_nucleotide_plan(features: dict[str, float]) -> dict:
    """Apply the EasyMSA priority rule, domain guard and trained CART in that order."""
    n = features["n_sequences"]
    median = features["length_median"]
    in_domain = 20 <= n <= 10000 and 127 <= median <= 10073
    probabilities = {}
    if n >= 10000:
        plan, route = "halign5", "forced_n_gte_10000"
    elif not in_domain:
        guarded = (
            3000 <= n < 10000
            and 10073 < median <= 1000000
            and features["length_std"] / median <= 0.02
            and features["similarity_mean"] >= 0.99
        )
        if guarded:
            plan, route = "halign5", "guarded_out_of_domain"
        else:
            plan, route = "minipoa", "out_of_domain_fallback"
    else:
        node = _decision_tree()["tree"]
        while "prediction" not in node:
            left = features[node["feature"]] <= float(node["threshold"])
            node = node["left"] if left else node["right"]
        plan, route = str(node["prediction"]), "decision_tree"
        counts = node["class_counts"]
        total = sum(float(v) for v in counts.values())
        probabilities = {str(k): round(float(v) / total, 8) for k, v in sorted(counts.items())}
    return {
        "model_id": MODEL_ID,
        "selected_plan": plan,
        "selection_route": route,
        "in_domain": in_domain,
        "probabilities": probabilities,
        "features": features,
    }


def recommend_method(
    alphabet: str,
    n: int,
    median_length: float,
    similarity: float | None = None,
    available_local_tools: tuple[str, ...] = (),
    *,
    selector_features: dict[str, float] | None = None,
    platform: str | None = None,
    local_tool_paths: dict[str, str] | None = None,
) -> dict:
    """Keep the cohort recommendation independent of installed local executables."""
    method = mode = decision = None
    protein = alphabet == "protein"
    if protein:
        method = "supermuscle"
        mode = "align" if n <= 500 else "super5"
        reason = (
            "Protein cohorts use in-house SuperMUSCLE (EasyMSA cloud or cross-platform local CLI; "
            "legacy local fallbacks: MAFFT, MUSCLE 5, Clustal Omega)."
        )
    elif alphabet not in {"dna", "rna"} or n < 1:
        reason = "Check the alphabet and nonempty records before alignment."
    else:
        if selector_features is None:
            # Compatibility for callers with only summary statistics. Inspection supplies all eight.
            selector_features = {
                "n_sequences": float(n),
                "length_median": float(median_length),
                "length_std": 0.0,
                "gc_std": 0.02,
                "kmer_distinct": float(min(1024, max(1, int(median_length)))),
                "kmer_diversity": 0.2,
                "similarity_mean": 0.8 if similarity is None else float(similarity),
                "similarity_std": 0.05,
            }
        decision = predict_nucleotide_plan(selector_features)
        plan = decision["selected_plan"]
        if plan == "mafft_auto":
            method, mode = "mafft", "auto"
            reason = "EasyMSA CART decision tree selected MAFFT (--auto) for this cohort."
        else:
            method, label = {
                "halign5": ("halign5", "HAlign-5 (method='halign5')"),
                "fmalign2_mafft": ("fmalign2_mafft", "FMAlign2 (method='fmalign2_mafft')"),
                "minipoa": ("minipoa", "minipoa"),
            }[plan]
            reason = f"EasyMSA selector ({decision['selection_route']}) selected in-house {label}."

    inhouse = method in INHOUSE_METHODS
    lookup = local_tool_paths if local_tool_paths is not None else available_local_tools
    installed = bool(method and TOOL_KEY.get(method, method) in lookup)
    compatible = {"supermuscle"} if protein else set(INHOUSE_TOOLS) - {"realign_n"}
    return {
        "recommended_method": method,
        "recommended_mode": mode,
        "rationale": reason,
        "selector_decision": decision,
        "resolved_local_method": (resolve_auto_method(method, protein, lookup) if method else None),
        "inhouse_recommended": inhouse,
        "recommended_tool_available": installed,
        "inhouse_tool_available": bool(method and compatible.intersection(available_local_tools)),
        "recommended_install_hint": (
            install_hint(method, platform=platform) if inhouse and not installed else None
        ),
        "recommended_source_hint": (
            source_build_hint(method) if inhouse and not installed else None
        ),
    }


def _length_ranks(histogram: sqlite3.Cursor, positions: set[int]) -> dict[int, int]:
    values = {}
    index = 0
    for length, count in histogram:
        for rank in positions:
            if index <= rank < index + count:
                values[rank] = length
        index += count
        if len(values) == len(positions):
            break
    return values


def _lengths(db: sqlite3.Connection, n: int, total: int, squares: int) -> dict:
    # Exact linearly interpolated quartiles over an on-disk ordered histogram.
    result = dict.fromkeys(("min", "p25", "median", "mean", "p75", "max", "stdev"), 0)
    if n:
        ranks = [(n - 1) * i / 4 for i in range(5)]
        positions = {int(r) for r in ranks} | {min(int(r) + 1, n - 1) for r in ranks}
        values = _length_ranks(
            db.execute("SELECT width, count FROM lengths ORDER BY width"), positions
        )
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
    return _word_mask(_window(sequence), K)


def _nt_5mer_mask(bases_t: str) -> int:
    """Scan every 5-mer, including the four windows crossing each chunk boundary."""
    step = 65536
    mask = 0
    for start in range(0, len(bases_t) - 4, step):
        mask |= _word_mask(bases_t[start : start + step + 4], 5)
        if mask.bit_count() == 1024:
            break
    return mask


def _word_mask(sequence: str, k: int) -> int:
    if len(sequence) < k:
        return 0
    space = 1 << (2 * k)
    # U and T share code 3. Ambiguities split canonical runs in both implementations.
    data = sequence.encode("ascii", "replace").translate(_NT_CODES)
    np = _numpy()
    if np is None:
        packed = bytearray(space // 8)
        for run in data.split(b"\x10"):
            if len(run) < k:
                continue
            word = 0
            for code in run[: k - 1]:
                word = (word << 2) | code
            for code in run[k - 1 :]:
                word = ((word << 2) | code) & (space - 1)
                packed[word >> 3] |= 1 << (word & 7)
        return int.from_bytes(packed, "little")

    codes = np.frombuffer(data, dtype=np.uint8).astype(np.uint16)
    size = len(codes) - k + 1
    words = codes[:size] << (2 * (k - 1))
    # Track invalid windows separately: the sentinel can overflow a 14-bit word.
    flags = codes[:size].copy() if codes.max() > 3 else None
    for offset in range(1, k):
        part = codes[offset : offset + size]
        words |= part << (2 * (k - 1 - offset))
        if flags is not None:
            flags |= part
    if flags is not None:
        words = words[flags < 4]
    present = np.zeros(space, dtype=np.bool_)
    present[words] = True
    return int.from_bytes(np.packbits(present, bitorder="little"), "little")


def _selector_pairs(size: int):
    """Uniform unordered pairs in lexicographic order, without a quadratic pair list."""
    total = size * (size - 1) // 2
    if total <= MAX_PAIRS:
        yield from combinations(range(size), 2)
        return
    # Each successive first index accounts for one fewer pair. Walk the sorted
    # ranks once, carrying the rank of the first pair in the current row.
    first = start = 0
    for rank in sorted(random.Random(SELECTOR_SEED).sample(range(total), MAX_PAIRS)):
        while rank >= start + size - first - 1:
            start += size - first - 1
            first += 1
        yield first, first + 1 + rank - start


@dataclass
class _Moments:
    """Welford's running sample variance."""

    n: int = 0
    mean: float = 0.0
    m2: float = 0.0

    def add(self, value: float) -> None:
        self.n += 1
        delta = value - self.mean
        self.mean += delta / self.n
        self.m2 += delta * (value - self.mean)

    def stdev(self) -> float:
        return math.sqrt(self.m2 / (self.n - 1)) if self.n > 1 else 0.0


class _NucleotideFeatures:
    """Collect uniform-jaccard-2000-v1 statistics in the FASTA inspection pass."""

    def __init__(self):
        self.length = _Moments()
        self.gc = _Moments()
        self.masks: list[int] = []
        self.rng = random.Random(SELECTOR_SEED)

    def observe(self, bases: str, counts: dict[str, int]) -> None:
        self.length.add(len(bases))
        gc = counts.get("G", 0) + counts.get("C", 0)
        canonical = gc + counts.get("A", 0) + counts.get("T", 0) + counts.get("U", 0)
        self.gc.add(gc / canonical if canonical else 0.0)
        # Draw the reservoir slot before scanning so discarded rows cost no 5-mer work.
        if len(self.masks) < KMER_SAMPLE_SIZE:
            self.masks.append(_nt_5mer_mask(bases))
        elif (slot := self.rng.randrange(self.length.n)) < KMER_SAMPLE_SIZE:
            self.masks[slot] = _nt_5mer_mask(bases)

    def features(self, db: sqlite3.Connection, raw_median: float, gapped_or_empty: bool) -> dict:
        n = self.length.n
        median = raw_median
        if gapped_or_empty:
            ranks = {(n - 1) // 2, n // 2}
            rows = db.execute("SELECT width, effective FROM lengths ORDER BY width")
            median = statistics.fmean(_length_ranks(rows, ranks).values())
        union = total = 0
        for mask in self.masks:
            union |= mask
            total += mask.bit_count()
        distinct = union.bit_count()
        similarities = []
        for i, j in _selector_pairs(len(self.masks)):
            a, b = self.masks[i], self.masks[j]
            size = (a | b).bit_count()
            similarities.append((a & b).bit_count() / size if size else 1.0)
        return {
            "n_sequences": float(n),
            "length_median": float(median),
            "length_std": self.length.stdev(),
            "gc_std": self.gc.stdev(),
            "kmer_distinct": float(distinct),
            "kmer_diversity": distinct / total if total else 0.0,
            "similarity_mean": statistics.fmean(similarities) if similarities else 1.0,
            "similarity_std": statistics.stdev(similarities) if len(similarities) > 1 else 0.0,
        }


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
    selector = _NucleotideFeatures()
    with temporary_index() as db:
        db.execute("CREATE TABLE ids (id TEXT PRIMARY KEY, copies INTEGER) WITHOUT ROWID")
        # Raw and effective histograms share one upsert for the common ungapped case.
        db.execute(
            "CREATE TABLE lengths (width INTEGER PRIMARY KEY, count INTEGER, effective INTEGER)"
        )
        for n, record in enumerate(read_fasta(input_path), 1):
            identifier, row = record.id, record.sequence.upper()
            width = len(row)
            total += width
            squares += width * width
            row_counts = _row_counts(row)
            counts.update(row_counts)
            ungapped = width - row_counts.get("-", 0) - row_counts.get(".", 0)
            db.execute(
                "INSERT INTO lengths VALUES (?,1,?) ON CONFLICT DO UPDATE SET "
                "count=count+1, effective=effective+excluded.effective",
                (width, 0 < ungapped == width),
            )
            if 0 < ungapped < width:
                db.execute(
                    "INSERT INTO lengths VALUES (?,0,1) ON CONFLICT DO UPDATE SET effective=effective+1",
                    (ungapped,),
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
            letters = row_counts.keys() - GAPS
            if not letters:
                empty += 1
                continue
            nucleotide = detector.observe_letters(letters)
            bases = row.translate(_GAP_STRIP) if ungapped < width else row
            if nucleotide:
                selector.observe(bases, row_counts)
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
        alphabet = detector.alphabet
        nt = alphabet in ("dna", "rna")
        features = selector.features(db, lengths["median"], bool(gaps or empty)) if nt else None

    invalid = sum(counts[c] for c in detector.letters - AA)
    canonical = sum(counts[c] for c in "ACGTU")
    ambiguous = sum(counts[c] for c in ("BXZJ" if alphabet == "protein" else "RYSWKMBDHVN"))
    similarity = statistics.fmean(scores) if scores else None
    coding = bool(nt and n and cds >= n * 0.8)
    discovered = discover_tools()
    tools = sorted(discovered)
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
        "recommended_backend": pref["default_backend"] or "easymsa_cloud",
        "scale_tier": "large" if n >= 10000 else "medium" if n >= 200 else "small",
        **recommend_method(
            alphabet,
            n - empty if nt else n,
            lengths["median"],
            similarity,
            tuple(tools),
            selector_features=features,
            local_tool_paths=discovered,
        ),
    }
