"""Read one record at a time. Archives are never extracted to the filesystem."""

from __future__ import annotations

import bz2
import gzip
import io
import lzma
import shutil
import sqlite3
import tarfile
import tempfile
import zipfile
from collections.abc import Iterable, Iterator
from contextlib import closing, contextmanager, suppress
from pathlib import Path
from typing import BinaryIO, NamedTuple, TextIO

FASTA_SUFFIXES = (".fa", ".fas", ".fasta", ".fna", ".faa", ".aln")
TAR_SUFFIXES = (".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tbz2", ".tar.xz", ".txz")
COMPRESSORS = {".gz": gzip.open, ".xz": lzma.open, ".bz2": bz2.open}
GZIP_THRESHOLD = 32 * 1024
_WHITESPACE = " \t\r\n\v\f\x1c\x1d\x1e\x1f"
_WS_STRIP = str.maketrans("", "", _WHITESPACE)


class Record(NamedTuple):
    header: str
    sequence: str

    @property
    def id(self) -> str:
        return self.header.split(None, 1)[0]


@contextmanager
def temporary_index() -> Iterator[sqlite3.Connection]:
    """Batch FASTA index updates in one transaction on a disposable database."""
    with closing(sqlite3.connect("")) as db:
        db.executescript(
            "PRAGMA synchronous=OFF; PRAGMA journal_mode=MEMORY;"
            "PRAGMA temp_store=MEMORY; PRAGMA cache_size=-16384;"
        )
        with db:
            yield db


class _TarReader(io.BufferedReader):
    # TextIOWrapper probes seekable(), which some streaming tar readers lack.
    def seekable(self) -> bool:
        return False


def _members(path: Path) -> Iterator[BinaryIO]:
    name = path.name.lower()
    if name.endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            for info in archive.infolist():
                if not info.is_dir() and info.filename.lower().endswith(FASTA_SUFFIXES):
                    with archive.open(info) as stream:
                        yield stream
    elif name.endswith(TAR_SUFFIXES):
        with tarfile.open(path, "r|*") as archive:
            for member in archive:
                if member.isfile() and member.name.lower().endswith(FASTA_SUFFIXES):
                    stream = archive.extractfile(member)
                    if stream is not None:
                        with _TarReader(stream) as reader:
                            yield reader
                archive.members.clear()
    else:
        opener = COMPRESSORS.get(path.suffix.lower(), open)
        with opener(path, "rb") as stream:
            yield stream


def _records(stream: TextIO) -> Iterator[Record]:
    header = None
    parts = []
    for number, line in enumerate(stream, 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield Record(header, "".join(parts))
            header = line[1:].strip()
            if not header or any(ord(c) < 32 and c != "\t" for c in header):
                raise ValueError(f"Invalid or empty FASTA header at line {number}.")
            parts = []
        elif header is None:
            raise ValueError(f"Expected a FASTA header before line {number}.")
        else:
            if not line.isascii():
                line = "".join(line.split())  # Preserve Unicode whitespace handling.
            elif len(line) < 2048 or any(c in line for c in _WHITESPACE):
                line = line.translate(_WS_STRIP)
            parts.append(line)
    if header is not None:
        yield Record(header, "".join(parts))


def read_fasta(path: str | Path) -> Iterator[Record]:
    """Iterate FASTA members in archive order, preserving headers and letter case."""
    found = False
    try:
        for stream in _members(Path(path).expanduser()):
            found = True
            with io.TextIOWrapper(stream, encoding="utf-8-sig") as text:
                # CPython normally asks for only 8 KiB per read1(). Other
                # implementations can keep their native read size.
                with suppress(AttributeError):
                    text._CHUNK_SIZE = 256 * 1024
                yield from _records(text)
    except (EOFError, zipfile.BadZipFile, tarfile.TarError, lzma.LZMAError, UnicodeError) as exc:
        raise ValueError(f"Unreadable FASTA or archive: {exc}") from exc
    if not found:
        raise ValueError("Archive contains no FASTA files.")


def write_records(stream: TextIO, records: Iterable[Record]) -> None:
    stream.writelines(f">{header}\n{sequence}\n" for header, sequence in records)


def write_fasta(path: str | Path, records: Iterable[Record]) -> None:
    target = Path(path)
    writer = COMPRESSORS.get(target.suffix.lower(), open)
    options = {"buffering": 1024 * 1024} if writer is open else {}
    with writer(target, "wt", encoding="utf-8", newline="\n", **options) as stream:
        write_records(stream, records)


@contextmanager
def upload_stream(
    path: str | Path, *, scratch_dir: str | Path | None = None
) -> Iterator[tuple[str, BinaryIO, str]]:
    """Provide a seekable multipart file. Normalize containers unsupported by v1."""
    path = Path(path).expanduser()
    if scratch_dir is not None:
        scratch_dir = Path(scratch_dir).expanduser()
        scratch_dir.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()
    archive = path.name.lower().endswith((*TAR_SUFFIXES, ".zip", ".bz2", ".xz"))
    if not archive and (suffix == ".gz" or path.stat().st_size <= GZIP_THRESHOLD):
        with path.open("rb") as stream:
            if suffix == ".gz":
                yield "input.fasta.gz", stream, "application/gzip"
            else:
                yield "input.fasta", stream, "text/plain"
        return
    with tempfile.TemporaryFile(dir=scratch_dir) as temp:
        with gzip.GzipFile(fileobj=temp, mode="wb", mtime=0) as compressed:
            if archive:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="\n") as out:
                    write_records(out, read_fasta(path))
            else:
                with path.open("rb") as raw:
                    shutil.copyfileobj(raw, compressed, length=1024 * 1024)
        temp.seek(0)
        yield "input.fasta.gz", temp, "application/gzip"
