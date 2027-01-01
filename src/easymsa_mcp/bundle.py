"""Write restartable job handles and reproducibility records."""

from __future__ import annotations

import hashlib
import re
import shlex
import time
from datetime import datetime, timezone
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


def residue_digest(sequence: str) -> bytes:
    residues = sequence.upper().replace("-", "").replace(".", "")
    return hashlib.sha256(residues.encode("utf-8")).digest()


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


def alignment_dimensions(summary: dict) -> tuple[int | None, int | None, float | None]:
    """Normalize local fractions and cloud percentages to percent units."""
    nested = summary.get("summary")
    if not isinstance(nested, dict):
        nested = summary
    aln = nested.get("alignment")
    if not isinstance(aln, dict):
        aln = nested if "sequenceCount" in nested or "alignmentLength" in nested else summary
    rows = summary.get("sequence_count", aln.get("sequenceCount"))
    width = summary.get("alignment_length", aln.get("alignmentLength"))
    fraction = summary.get("overall_gap_fraction")
    percent = fraction * 100 if type(fraction) in (float, int) else aln.get("gapPercentage")
    return (
        rows if type(rows) is int else None,
        width if type(width) is int else None,
        percent if type(percent) in (float, int) else None,
    )


def format_dimensions(summary: dict) -> str:
    rows, width, percent = alignment_dimensions(summary)
    if rows is None or width is None:
        return ""
    text = f"{rows} rows × {width} columns"
    if percent is not None:
        text += f", {percent:.2f}% gaps"
    return text


def _methods(report: dict) -> str:
    """Only include public measurements and labels, never job links, paths or diagnostics."""
    qc = report["provenance"].get("qc") or {}
    count = qc.get("n", qc.get("sequence_count"))
    rows, width, _ = alignment_dimensions(report.get("summary", {}))
    method = report["method"]
    if (
        not isinstance(method, str)
        or not re.fullmatch(r"[\w .+()/-]{1,100}", method)
        or re.search(r"\b(bearer|token)\b", method, re.IGNORECASE)
    ):
        method = "an unspecified method"
    if report["provenance"].get("requested_method") == "auto" and report["method"] != "auto":
        method += " (requested: auto)"
    stage = report.get("stage", "final")
    text = f"EasyMSA-MCP {__version__} used {method} on the {report['backend']} backend"
    if type(count) is int:
        text += f" with {count} input records"
    realign = report.get("realignment") or {}
    if stage != "initial" and (report.get("initial_path") or realign.get("status") == "completed"):
        version = realign.get("version")
        if isinstance(version, str) and re.fullmatch(r"[\w.+/-]{1,64}", version):
            text += f" followed by ReAlign-N ({version}) refinement"
        else:
            text += " followed by ReAlign-N refinement"
    text += f". The {stage} alignment"
    if rows is not None and width is not None:
        text += f" contained {rows} rows and {width} columns."
    elif rows is not None:
        text += f" contained {rows} rows. The width was unavailable."
    else:
        text += " dimensions were unavailable."
    digest = report["sha256"]["input"]
    if isinstance(digest, str) and re.fullmatch(r"[0-9a-fA-F]{64}", digest):
        text += f" The input SHA-256 was `{digest}`."
    else:
        text += " The input SHA-256 was unavailable."
    return text + f" The output SHA-256 was `{report['sha256']['alignment_path']}`."


def write_bundle(directory: Path, metadata: dict, result: dict) -> dict:
    """Persist selected engine, version, arguments and checksums without embedding sequence data."""
    outputs = {
        key: sha256(Path(result[key]))
        for key in ("alignment_path", "compressed_path", "initial_path")
        if result.get(key)
    }
    if "runtime_seconds" in result:
        elapsed = float(result["runtime_seconds"])
    else:
        now = time.time()
        elapsed = round(max(0.0, now - metadata.get("started_at", now)), 4)
    args = metadata.get("cli_arguments")
    if args:
        if metadata.get("input_sha256"):
            args = [*args, "--expected-input-sha256", metadata["input_sha256"]]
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
        "runtime_seconds": elapsed,
        "report_generated_at": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "sha256": {"input": metadata.get("input_sha256"), **outputs},
    }
    qc = metadata.get("qc") or {}
    lines = [
        "# EasyMSA alignment",
        "",
        f"- Backend and method — {result['backend']} / {result['method']}",
        f"- Elapsed time — {elapsed:.2f} seconds",
        f"- Alignment — {Path(result['alignment_path']).name}",
    ]
    if qc:
        count = qc.get("n", qc.get("sequence_count"))
        if count is not None:
            lines.append(f"- Input — {count} {qc.get('alphabet', 'FASTA')} records")
        lines.extend(f"- {warning}" for warning in qc.get("warnings", []))
    summary = result.get("summary", {})
    if dimensions := format_dimensions(summary):
        if "outlier_count" in summary:
            dimensions += f" and {summary['outlier_count']} flagged rows"
        lines.append(f"- Output — {dimensions}")
    if result.get("input_verification"):
        lines.append(f"- Input verification — {result['input_verification']}")
    if result.get("viewer_url"):
        lines += [
            "",
            f"[Open the {result['stage']} alignment]({result['viewer_url']})",
            "",
            "This link grants access to the job. Keep this report private.",
        ]
    if result.get("realignment"):
        lines.append(f"- ReAlign-N — {result['realignment'].get('status')}")
    if result.get("promotion_notice"):
        lines.append(f"- Recommendation — {result['promotion_notice']}")
    lines += ["", "## Methods summary (no private credentials)", "", _methods(report)]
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
        "report_generated_at": report["report_generated_at"],
        **{k: str(v) for k, v in paths.items()},
    }
