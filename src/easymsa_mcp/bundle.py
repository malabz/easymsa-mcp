"""Write restartable job handles and reproducibility records."""

from __future__ import annotations

import hashlib
import os
import re
import shlex
import shutil
import sys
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


def detect_launcher() -> tuple[str, list[str]]:
    """Identify how EasyMSA was invoked so replay scripts and CLI hints work in place."""
    this_file = Path(__file__).resolve()
    argv0 = Path(sys.argv[0]) if sys.argv and sys.argv[0] else Path()
    if (
        globals().get("_DEMO_FASTA") is not None
        or this_file.name in ("easymsa_cli.py", "fasta_qc.py")
        or argv0.name in ("easymsa_cli.py", "fasta_qc.py")
    ):
        if this_file.name == "easymsa_cli.py":
            script = this_file
        elif this_file.name == "fasta_qc.py" and (this_file.parent / "easymsa_cli.py").is_file():
            script = this_file.parent / "easymsa_cli.py"
        else:
            script = argv0.resolve()
        flags: list[str] = []
        if getattr(sys.flags, "isolated", 0):
            flags.append("-I")
        if getattr(sys.flags, "no_site", 0):
            flags.append("-S")
        return ("skill", [sys.executable, *flags, str(script)])

    prefix_posix = Path(sys.prefix).as_posix()
    if re.search(r"/(archive|environments)-v\d+(/|$)", prefix_posix):
        uvx_bin = shutil.which("uvx")
        if not uvx_bin and (uv_env := os.environ.get("UV")):
            sibling = Path(uv_env).with_name("uvx.exe" if os.name == "nt" else "uvx")
            if sibling.is_file():
                uvx_bin = str(sibling)
        return ("uvx", [uvx_bin or "uvx", "--from", f"easymsa-mcp=={__version__}", "easymsa-mcp"])

    exe_name = "easymsa-mcp.exe" if os.name == "nt" else "easymsa-mcp"
    scripts_dir = "Scripts" if os.name == "nt" else "bin"
    for candidate in (
        Path(sys.executable).resolve().parent / exe_name,
        Path(sys.prefix) / scripts_dir / exe_name,
    ):
        if candidate.is_file():
            return ("venv", [str(candidate)])

    return ("module", [sys.executable, "-m", "easymsa_mcp.cli"])


def config_cli_commands() -> dict[str, str]:
    """Return copy-pasteable backend configuration commands matching the active entrypoint."""
    kind, prefix = detect_launcher()
    if kind == "skill":
        display_prefix = list(prefix)
        with_rel = display_prefix[-1]
        try:
            rel = Path(with_rel).resolve().relative_to(Path.cwd().resolve())
            display_prefix[-1] = rel.as_posix()
        except (OSError, ValueError):
            pass
        base = shlex.join(display_prefix)
    elif kind == "uvx":
        uvx_cmd = "uvx" if shutil.which("uvx") else shlex.quote(prefix[0])
        base = f"{uvx_cmd} --from {shlex.quote(f'easymsa-mcp=={__version__}')} easymsa-mcp"
    elif kind == "venv":
        on_path = shutil.which("easymsa-mcp")
        if on_path and Path(on_path).resolve() == Path(prefix[0]).resolve():
            base = "easymsa-mcp"
        else:
            base = shlex.quote(prefix[0])
    else:
        base = shlex.join(prefix)
    return {
        "easymsa_cloud": f"{base} config --default-backend easymsa_cloud --json",
        "local": f"{base} config --default-backend local --json",
    }


def _replay_commands(sub_args: list[str], *, out_expr: str | None) -> str:
    """Emit POSIX sh launcher logic preferring the original entrypoint with portable fallbacks."""
    kind, prefix = detect_launcher()
    suffix = f" {shlex.join(sub_args)}" + (f" {out_expr}" if out_expr else "")
    uvx_pkg = shlex.quote(f"easymsa-mcp=={__version__}")
    lines: list[str] = []
    if kind == "skill":
        py_q = shlex.quote(prefix[0])
        script_q = shlex.quote(prefix[-1])
        lines.extend(
            [
                f"if [ -x {py_q} ] && [ -f {script_q} ]; then",
                f"  exec {shlex.join(prefix)}{suffix}",
                "fi",
                "if ! command -v easymsa-mcp >/dev/null 2>&1 && command -v uvx >/dev/null 2>&1; then",
                f"  exec uvx --from {uvx_pkg} easymsa-mcp{suffix}",
                "fi",
            ]
        )
    elif kind == "uvx":
        if prefix[0] != "uvx":
            uvx_q = shlex.quote(prefix[0])
            lines.extend(
                [
                    f"if [ -x {uvx_q} ]; then",
                    f"  exec {uvx_q} --from {uvx_pkg} easymsa-mcp{suffix}",
                    "fi",
                ]
            )
        lines.extend(
            [
                "if command -v uvx >/dev/null 2>&1; then",
                f"  exec uvx --from {uvx_pkg} easymsa-mcp{suffix}",
                "fi",
            ]
        )
    elif kind == "venv":
        exe_q = shlex.quote(prefix[0])
        lines.extend(
            [
                f"if [ -x {exe_q} ]; then",
                f"  exec {exe_q}{suffix}",
                "fi",
                "if ! command -v easymsa-mcp >/dev/null 2>&1 && command -v uvx >/dev/null 2>&1; then",
                f"  exec uvx --from {uvx_pkg} easymsa-mcp{suffix}",
                "fi",
            ]
        )
    else:
        py_q = shlex.quote(prefix[0])
        lines.extend(
            [
                f"if [ -x {py_q} ]; then",
                f"  exec {shlex.join(prefix)}{suffix}",
                "fi",
            ]
        )
    lines.append(f"easymsa-mcp{suffix}")
    return "\n".join(lines)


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
    cloud_notice = ""
    if result.get("backend") == "easymsa_cloud" and args:
        cloud_notice = (
            "# Cloud job notice: running this script uploads the input FASTA to EasyMSA again as a new job.\n"
            "# No job token or private access credentials from the original run are stored in this script.\n"
        )
    if args:
        if metadata.get("input_sha256"):
            args = [*args, "--expected-input-sha256", metadata["input_sha256"]]
        replay = (
            cloud_notice
            + "out="
            + shlex.quote(str(directory) + ".replay")
            + '\nif [ "$#" -gt 0 ]; then out=$1; fi\n'
            + _replay_commands(args, out_expr='--output-dir "$out"')
        )
    else:
        replay = _replay_commands(
            [
                "status",
                "--output-dir",
                str(directory),
                "--stage",
                result.get("stage", "final"),
            ],
            out_expr=None,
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
