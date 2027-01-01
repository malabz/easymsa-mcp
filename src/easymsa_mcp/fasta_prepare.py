"""Local, record-wise FASTA repair with a separate change log."""

from __future__ import annotations

import json
import sqlite3
from contextlib import ExitStack, closing, contextmanager
from pathlib import Path
from typing import Literal

from .config import atomic_path
from .fasta_stream import TAR_SUFFIXES, Record, read_fasta, write_fasta
from .qc_router import AlphabetDetector, KmerReference, kmers, reverse_complement


def _index_input(
    source: Path, db: sqlite3.Connection, reserve_ids: bool, requested: set[str]
) -> tuple[int, str]:
    """Reserve even IDs that occur after a duplicate, without keeping the cohort in RAM."""
    detector = AlphabetDetector(source)
    missing = requested.copy()
    count = 0
    if reserve_ids:
        db.execute("CREATE TABLE ids (id TEXT PRIMARY KEY, suffix INTEGER) WITHOUT ROWID")
    for count, row in enumerate(read_fasta(source), 1):
        detector.observe(row.sequence.upper().replace("-", "").replace(".", ""))
        identifier = row.id
        missing.discard(identifier)
        if reserve_ids:
            db.execute("INSERT OR IGNORE INTO ids VALUES (?, 1)", (identifier,))
    if missing:
        raise ValueError(
            f"Requested reverse-complement IDs not found: {', '.join(sorted(missing)[:20])}."
        )
    return count, detector.alphabet


def _unique_id(db: sqlite3.Connection, identifier: str) -> str:
    (suffix,) = db.execute("SELECT suffix FROM ids WHERE id=?", (identifier,)).fetchone()
    if suffix == 1:
        output = identifier
    else:
        output = f"{identifier}.{suffix}"
        while db.execute("SELECT 1 FROM ids WHERE id=?", (output,)).fetchone():
            suffix += 1
            output = f"{identifier}.{suffix}"
    db.execute("UPDATE ids SET suffix=? WHERE id=?", (suffix + 1, identifier))
    return output


def _check_stops(row: Record, strip_terminal: bool, allow_internal: bool) -> tuple[str, int]:
    # Preserve gap characters even when the last residue precedes a run of gaps.
    body = row.sequence.rstrip("*-.")
    if not allow_internal and "*" in body:
        preceding = body[: body.index("*")]
        position = len(preceding.replace("-", "").replace(".", "")) + 1
        raise ValueError(
            f"Internal stop codon (*) in record '{row.id}' at residue {position}. "
            "Check translation table or pseudogene/frameshift."
        )
    if not strip_terminal:
        return row.sequence, 0
    tail = row.sequence[len(body) :]
    return body + tail.replace("*", ""), tail.count("*")


@contextmanager
def _change_log(path: Path, summary: dict, *, requested: bool):
    """Stream full per-record provenance while keeping the tool response bounded."""
    with ExitStack() as stack:

        def start():
            stage = stack.enter_context(atomic_path(path))
            stream = stack.enter_context(stage.open("w", encoding="utf-8", newline="\n"))
            summary["id_map_path"] = str(path)
            stream.write('{"records": [')
            return stream

        out = start() if requested else None
        first = True

        def append(number: int, original_id: str, output_id: str | None, actions: list[str]):
            nonlocal out, first
            if out is None:
                out = start()
            out.write("\n" if first else ",\n")
            first = False
            json.dump(
                {
                    "input_record": number,
                    "original_id": original_id,
                    "output_id": output_id,
                    "actions": actions,
                },
                out,
                ensure_ascii=False,
            )

        yield append
        if out is not None:
            out.write('\n], "summary": ')
            json.dump(summary, out, ensure_ascii=False)
            out.write("}\n")


def prepare_fasta(
    input_path: str,
    output_path: str,
    strip_terminal_stops: bool = True,
    allow_internal_stops: bool = False,
    reverse_complement_ids: list[str] | Literal["auto"] | None = None,
    deduplicate_ids: bool = True,
    drop_empty: bool = True,
    strip_gaps: bool = False,
    id_map_path: str | None = None,
) -> dict:
    """Write a separate FASTA locally without a backend preference.

    Strip terminal stops, disambiguate IDs and drop empty rows by default.
    For nucleotide strand repair, specify original IDs or use 'auto' to check
    all rows against the first informative sequence. Changes produce an ID map.
    """
    source = Path(input_path).expanduser().absolute()
    target = Path(output_path).expanduser().absolute()
    mapping = (
        Path(id_map_path).expanduser().absolute()
        if id_map_path is not None
        else target.with_name(target.name + ".map.json")
    )
    if source.resolve() == target.resolve():
        raise ValueError("Use a different output path to preserve the input.")
    if mapping.resolve() in (source.resolve(), target.resolve()):
        raise ValueError("id_map_path must differ from both input and output paths.")
    if target.is_dir() or target.name.lower().endswith((*TAR_SUFFIXES, ".zip")):
        raise ValueError("Choose a plain FASTA output file or use .gz, .xz or .bz2.")
    auto = reverse_complement_ids == "auto"
    requested = set()
    if reverse_complement_ids is not None and not auto:
        if not isinstance(reverse_complement_ids, list) or not all(
            isinstance(item, str) and item for item in reverse_complement_ids
        ):
            raise ValueError("reverse_complement_ids must be 'auto' or a list of IDs.")
        requested = set(reverse_complement_ids)

    with closing(sqlite3.connect("")) as db:
        count, alphabet = _index_input(source, db, deduplicate_ids, requested)
        if reverse_complement_ids is not None and alphabet not in ("dna", "rna"):
            raise ValueError(
                f"Reverse-complement repair requires nucleotide input, got {alphabet}."
            )
        result = {
            "status": "completed",
            "alphabet": alphabet,
            "input_path": str(source),
            "output_path": str(target),
            "id_map_path": None,
            "input_records": count,
            "written_records": 0,
            "dropped_empty_count": 0,
            "dropped_empty_ids": [],
            "deduplicated_count": 0,
            "terminal_stops_stripped": 0,
            "gaps_stripped": 0,
            "reverse_complemented_count": 0,
            "reverse_complemented_ids": [],
        }

        def prepared():
            reference = None
            for number, row in enumerate(read_fasta(source), 1):
                identifier, sequence = row.id, row.sequence
                actions = []
                if "*" in sequence:
                    sequence, removed = _check_stops(
                        row, strip_terminal_stops, allow_internal_stops
                    )
                    if removed:
                        result["terminal_stops_stripped"] += removed
                        actions.append("strip_terminal_stops")
                ungapped = sequence.replace("-", "").replace(".", "")
                if strip_gaps and ungapped != sequence:
                    result["gaps_stripped"] += len(sequence) - len(ungapped)
                    sequence = ungapped
                    actions.append("strip_gaps")
                if drop_empty and not ungapped:
                    result["dropped_empty_count"] += 1
                    if len(result["dropped_empty_ids"]) < 20:
                        result["dropped_empty_ids"].append(identifier[:128])
                    actions.append("drop_empty")
                    output_id = None
                else:
                    flip = identifier in requested
                    if auto:
                        words = kmers(ungapped.upper(), is_nt=True)
                        if reference is None and words:
                            reference = KmerReference(words, nucleotide=True)
                        elif reference is not None:
                            _, flip = reference.compare(words)
                    if flip:
                        sequence = reverse_complement(sequence, rna=alphabet == "rna")
                        result["reverse_complemented_count"] += 1
                        if len(result["reverse_complemented_ids"]) < 50:
                            result["reverse_complemented_ids"].append(identifier[:128])
                        actions.append("reverse_complement")
                    output_id = _unique_id(db, identifier) if deduplicate_ids else identifier
                    if output_id != identifier:
                        result["deduplicated_count"] += 1
                        actions.append("deduplicate_id")
                if actions:
                    log(number, identifier, output_id, actions)
                if output_id is not None:
                    result["written_records"] += 1
                    yield Record(output_id + row.header[len(identifier) :], sequence)

        with (
            atomic_path(target) as stage,
            _change_log(mapping, result, requested=id_map_path is not None) as log,
        ):
            write_fasta(stage, prepared())
    return result
