"""Write restartable job handles and reproducibility records."""

from __future__ import annotations

import hashlib
import shlex
import time
from pathlib import Path

from . import __version__
from .config import atomic_path, write_json

JOB_FILE = "easymsa_job.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def provenance(path: Path, qc: dict, arguments: list[str], started: float) -> dict:
    return {
        "input_path": str(path),
        "input_sha256": sha256(path),
        "qc": qc,
        "cli_arguments": arguments,
        "started_at": started,
        "version": __version__,
    }


def _text(path: Path, text: str) -> None:
    with atomic_path(path) as temp:
        temp.write_text(text, encoding="utf-8", newline="\n")


def write_bundle(directory: Path, metadata: dict, result: dict) -> dict:
    """Persist selected engine, version, arguments and checksums without embedding sequence data."""
    outputs = {
        key: sha256(Path(result[key]))
        for key in ("alignment_path", "compressed_path", "initial_path")
        if result.get(key)
    }
    elapsed = max(0.0, time.time() - metadata.get("started_at", time.time()))
    args = metadata.get("cli_arguments")
    if args:
        command = shlex.join(["easymsa-mcp", *args]) + ' --output-dir "$out"'
        replay = (
            "out="
            + shlex.quote(str(directory) + ".replay")
            + '\nif [ "$#" -gt 0 ]; then out=$1; fi\n'
            + command
        )
    else:
        replay = shlex.join(
            [
                "easymsa-mcp",
                "status",
                "--output-dir",
                str(directory),
                "--stage",
                result.get("stage", "final"),
            ]
        )
    report = {
        **result,
        "provenance": metadata,
        "runtime_seconds": round(elapsed, 4),
        "sha256": {"input": metadata.get("input_sha256"), **outputs},
    }
    qc = metadata.get("qc", {})
    lines = [
        "# EasyMSA alignment",
        "",
        f"- Backend and method — {result['backend']} / {result['method']}",
        f"- Elapsed time — {elapsed:.2f} seconds",
        f"- Alignment — {Path(result['alignment_path']).name}",
    ]
    if qc:
        lines.append(f"- Input — {qc['n']} {qc['alphabet']} records")
        lines.extend(f"- {warning}" for warning in qc["warnings"])
    summary = result.get("summary", {})
    if "overall_gap_fraction" in summary and result["backend"] == "local":
        lines.append(
            f"- Output — {summary['sequence_count']} rows × {summary['alignment_length']} columns, "
            f"{summary['overall_gap_fraction']:.2%} gaps and {summary['outlier_count']} flagged rows"
        )
    if result.get("viewer_url"):
        lines += [
            "",
            f"[Open the {result['stage']} alignment]({result['viewer_url']})",
            "",
            "This link grants access to the job. Keep this report private.",
        ]
    if result.get("realignment"):
        lines.append(f"- ReAlign-N — {result['realignment'].get('status')}")
    paths = {
        "report_path": directory / "alignment_report.json",
        "markdown_path": directory / "report.md",
        "reproduce_path": directory / "reproduce.sh",
    }
    write_json(paths["report_path"], report)
    _text(paths["markdown_path"], "\n".join(lines) + "\n")
    _text(paths["reproduce_path"], "#!/bin/sh\nset -eu\n" + replay + "\n")
    paths["reproduce_path"].chmod(0o700)
    return {
        **result,
        "runtime_seconds": report["runtime_seconds"],
        **{k: str(v) for k, v in paths.items()},
    }
