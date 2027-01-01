"""Shared reservations and conflict checks for files published by EasyMSA."""

import shlex
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import get_args

from .bundle import JOB_FILE
from .models import Stage

RUN_LOCK = ".easymsa-run.lock"
SUBMIT_LOCK = ".easymsa-submit.lock"
LOCAL_RESULTS = ("alignment_report.json", "report.md", "reproduce.sh", "initial.fasta")
STAGE_PREFIXES = tuple(f"aligned.{stage}.fasta" for stage in get_args(Stage))
MANAGED_OUTPUTS = {
    "aligned.fasta",
    "aligned.fasta.gz",
    *LOCAL_RESULTS,
    JOB_FILE,
    *(name + suffix for name in STAGE_PREFIXES for suffix in ("", ".gz")),
}


@contextmanager
def reserve_marker(marker: Path, conflict: str) -> Iterator[None]:
    """Only the caller that created the exclusive marker may remove it."""
    marker.parent.mkdir(parents=True, exist_ok=True)
    try:
        marker.touch(exist_ok=False)
    except FileExistsError:
        raise ValueError(conflict) from None
    try:
        yield
    finally:
        marker.unlink(missing_ok=True)


def reserve_output(target: Path):
    return reserve_marker(
        target.with_name(f".{target.name}.easymsa.lock"),
        f"Another operation is currently writing '{target}'.",
    )


def check_new_file(path: Path, label: str = "Output file") -> None:
    if path.exists():
        raise ValueError(
            f"{label} '{path}' already exists. "
            "Choose a new output path or pass --overwrite (overwrite=True)."
        )


def _check_output(path: Path, directory: Path) -> None:
    source = path.resolve()
    if any(source == (directory / name).resolve() for name in MANAGED_OUTPUTS):
        raise ValueError("Choose a different output directory to preserve the input.")
    if (directory / JOB_FILE).exists():
        raise ValueError(
            f"An EasyMSA job is already saved in '{directory}'. Resume or inspect it with "
            f"'easymsa-mcp status -o {shlex.quote(str(directory))}' (or get_msa_job), "
            "or choose a new output directory."
        )
    if any((directory / name).exists() for name in MANAGED_OUTPUTS):
        raise ValueError(
            f"Output directory '{directory}' already contains alignment results. "
            f"Review '{directory / 'report.md'}' or choose a new output directory."
        )
