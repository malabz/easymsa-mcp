"""Human and JSON CLI sharing the MCP execution policy."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from contextlib import ExitStack
from pathlib import Path
from typing import get_args

from . import __version__
from .bundle import format_dimensions, sha256
from .cloud_client import poll_progress
from .config import BACKENDS
from .models import BackendChoice, Method, Pattern, Preprocess, Stage, Strictness
from .workflows import TOOLS

COMMANDS = dict(
    zip(
        ("config", "inspect", "prepare", "align", "status", "refine", "summarize", "slice"),
        TOOLS,
        strict=True,
    )
)


def _algorithm_params(value: str) -> dict:
    params = json.loads(value)
    if not isinstance(params, dict):
        raise argparse.ArgumentTypeError("Expected a JSON object for --algorithm-params.")
    return params


def _transport(parser):
    parser.add_argument("--transport", choices=["stdio", "streamable-http"], default="stdio")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8000)


def _parser():
    parser = argparse.ArgumentParser(
        prog="easymsa-mcp",
        description="Inspect, align and audit FASTA paths. Defaults to an MCP stdio server.",
    )
    parser.add_argument("--version", action="version", version=__version__)
    _transport(parser)
    commands = parser.add_subparsers(dest="command")
    _transport(commands.add_parser("serve", help="Start the MCP server"))
    for name, fn in COMMANDS.items():
        sub = commands.add_parser(name, help=fn.__doc__, description=fn.__doc__)
        sub.add_argument(
            "--json", action="store_true", help="Machine-readable result, no interactive prompts"
        )
        sub.add_argument("-v", "--verbose", action="store_true", help="Include full diagnostics")
        if name == "config":
            group = sub.add_mutually_exclusive_group()
            group.add_argument("--default-backend", choices=BACKENDS)
            group.add_argument("--reset", action="store_true")
            continue
        if name != "status":
            sub.add_argument("path", nargs="?", help="FASTA input path")
            sub.add_argument("--input", "--input-path", "-i", dest="input_path")
        if name == "inspect":
            sub.add_argument("--demo", action="store_true")
            sub.add_argument("--sample-pairs", type=int, default=200)
        if name in ("prepare", "slice"):
            sub.add_argument(
                "--output", "--output-path", "-o", dest="output_path", metavar="FILE", required=True
            )
        if name == "prepare":
            sub.add_argument(
                "--overwrite",
                action="store_true",
                help="Replace an existing FASTA and provenance map",
            )
            for flag, help_text in (
                ("strip-terminal-stops", "Remove trailing * markers, including before gaps"),
                ("deduplicate-ids", "Give repeated IDs unique numeric suffixes"),
                ("drop-empty", "Skip empty and all-gap records"),
            ):
                sub.add_argument(
                    "--" + flag, action=argparse.BooleanOptionalAction, default=True, help=help_text
                )
            sub.add_argument(
                "--allow-internal-stops", action="store_true", help="Keep internal * markers"
            )
            sub.add_argument("--strip-gaps", action="store_true", help="Remove hyphens and dots")
            sub.add_argument(
                "--id-map-path", help="Write JSON provenance here even for an unchanged file"
            )
            group = sub.add_mutually_exclusive_group()
            group.add_argument(
                "--reverse-complement-ids", nargs="+", metavar="ID", help="IDs or auto"
            )
            group.add_argument(
                "--auto-reverse-complement",
                dest="reverse_complement_ids",
                action="store_const",
                const="auto",
                help="Check the full nucleotide cohort",
            )
        if name in ("align", "refine", "status"):
            sub.add_argument("--output-dir", "-o", metavar="DIR", required=True)
            sub.add_argument(
                "--decompress-fasta", action=argparse.BooleanOptionalAction, default=True
            )
        if name in ("align", "refine"):
            sub.add_argument(
                "--expected-input-sha256",
                metavar="SHA256",
                help="Abort before execution if the input differs from the original run",
            )
            sub.add_argument("--backend", choices=get_args(BackendChoice), default="auto")
            sub.add_argument(
                "--save-preference-and-run",
                action="store_true",
                help="Save the first explicit backend choice and run",
            )
            sub.add_argument("--privacy", choices=["default", "local_only"], default="default")
            sub.add_argument("--job-name")
            sub.add_argument("--threads", type=int)
            sub.add_argument("--timeout-seconds", type=float, help="Local subprocess limit")
            sub.add_argument("--wait", action=argparse.BooleanOptionalAction, default=True)
            sub.add_argument("--max-wait-seconds", type=float, default=120)
            sub.add_argument(
                "--realign-pattern", choices=get_args(Pattern), default="local_then_global"
            )
        if name == "align":
            sub.add_argument("--method", choices=get_args(Method), default="auto")
            sub.add_argument("--realign-enabled", action="store_true")
            sub.add_argument(
                "--allow-protein-local-fallback",
                action=argparse.BooleanOptionalAction,
                default=True,
            )
            sub.add_argument(
                "--allow-legacy-local-fallback",
                action=argparse.BooleanOptionalAction,
                default=False,
                help="Allow falling back to legacy third-party tools (MAFFT/MUSCLE/ClustalO) when local malab tools and easymsa_cloud are unavailable",
            )
            sub.add_argument("--preprocess-mode", choices=get_args(Preprocess), default="audit")
            sub.add_argument(
                "--preprocess-strictness", choices=get_args(Strictness), default="normal"
            )
            sub.add_argument(
                "--algorithm-params",
                type=_algorithm_params,
                help="Method-specific options as a JSON object",
            )
            sub.add_argument("--gpu", action="store_true", help="Enable GPU on local SuperMUSCLE")
            sub.add_argument(
                "--gpu-device", type=int, help="Local SuperMUSCLE GPU index (implies --gpu)"
            )
        if name == "status":
            sub.add_argument("--job-id")
            sub.add_argument("--token")
            sub.add_argument("--wait-seconds", type=float, default=30)
            sub.add_argument("--stage", choices=get_args(Stage), default="final")
        if name == "slice":
            sub.add_argument(
                "--overwrite", action="store_true", help="Replace an ordinary output file"
            )
            sub.add_argument("--sequence-ids", nargs="+")
            sub.add_argument("--id-regex")
            sub.add_argument("--reference-id")
            for flag in ("start-col", "end-col", "ref-start", "ref-end"):
                sub.add_argument("--" + flag, type=int)
    return parser


def _invoke(command: str, args: dict, expected: str | None) -> dict:
    if expected is not None:
        source = Path(args["input_path"]).expanduser()
        try:
            actual = sha256(source)
        except OSError as exc:
            message = f"Cannot verify the original input SHA-256 for '{source}'. {exc}"
        else:
            if actual == expected.lower():
                return COMMANDS[command](**args)
            message = (
                f"Input file SHA-256 changed since the original run for '{source}'. "
                "Restore the original input or start a new run."
            )
        return {"status": "error", "code": "INPUT_CHANGED", "message": message}
    return COMMANDS[command](**args)


def _prompt_backend() -> str:
    print(
        "No execution has started and no files were uploaded. Choose your default backend once:\n"
        "  1) easymsa_cloud (Recommended) — Upload to EasyMSA (https://easymsa.cn) for managed in-house alignment "
        "and interactive browser viewer\n"
        "  2) local                       — Run installed command-line aligners offline on this machine\n"
        "Press Enter to cancel (reset later anytime with: easymsa-mcp config --reset).",
        file=sys.stderr,
    )
    try:
        answer = input("").strip()
    except EOFError:
        return ""
    return {"1": "easymsa_cloud", "2": "local"}.get(answer, answer)


def _prompt_inhouse_unavailable(result: dict) -> str:
    method = result.get("recommended_method", "in-house aligner")
    legacy = result.get("available_legacy_fallbacks") or []
    lines = [
        f"No local EasyMSA in-house aligner for '{method}' was found on this machine (nothing executed or uploaded).",
        f"  Conda:  {result.get('conda_install_hint')}",
        f"  Source: {result.get('source_build_hint')}",
        "Choose how to proceed for this run:",
        "  1) easymsa_cloud (Recommended) — Run this job on remote EasyMSA Cloud (https://easymsa.cn)",
    ]
    if legacy:
        lines.append(
            f"  2) legacy                      — Fall back to local '{legacy[0]}' for this run"
        )
    lines.append("Press Enter to cancel and install EasyMSA's in-house tool locally.")
    print("\n".join(lines), file=sys.stderr)
    try:
        answer = input("").strip()
    except EOFError:
        return ""
    if answer in ("1", "easymsa_cloud"):
        return "easymsa_cloud"
    if legacy and answer in ("2", "legacy"):
        return "legacy"
    return ""


def _progress(status: str, elapsed: float) -> None:
    print(
        f"[easymsa] waiting: remote_status={status} ({elapsed:.0f}s elapsed)...",
        file=sys.stderr,
    )


def _print_field(key: str, value) -> None:
    if value is None:
        return
    if isinstance(value, (dict, list)):
        value = json.dumps(value, ensure_ascii=False, indent=2)
    print(f"{key.replace('_', ' ').capitalize()}    {value}")


def _print_human(command: str, result: dict, verbose: bool) -> None:
    if result.get("status") == "preference_required":
        cmds = result.get("cli_commands") or {}
        if globals().get("_DEMO_FASTA") is not None and cmds:
            cloud_cmd = cmds.get(
                "easymsa_cloud", "easymsa-mcp config --default-backend easymsa_cloud"
            )
            local_cmd = cmds.get("local", "easymsa-mcp config --default-backend local")
        else:
            cloud_cmd = "easymsa-mcp config --default-backend easymsa_cloud"
            local_cmd = "easymsa-mcp config --default-backend local"
        print(
            "Status    preference_required (no alignment started; no data uploaded)\n"
            "Configure your default backend once (easymsa_cloud is recommended):\n"
            f"  {cloud_cmd}\n"
            f"  {local_cmd}"
        )
        return
    if result.get("status") == "inhouse_local_unavailable":
        legacy = result.get("available_legacy_fallbacks") or []
        lines = [
            "Status    inhouse_local_unavailable (no alignment started; no data uploaded)",
            f"Recommended in-house tool '{result.get('recommended_method')}' is not installed locally:",
            f"  1) Conda:  {result.get('conda_install_hint')}",
            f"  2) Source: {result.get('source_build_hint')}",
            "  3) Remote (Recommended if local install is infeasible): re-run with --backend easymsa_cloud",
        ]
        if legacy:
            lines.append(
                f"  4) Legacy fallback (last resort): re-run with --allow-legacy-local-fallback to use '{legacy[0]}'"
            )
        print("\n".join(lines))
        return
    if (
        not verbose
        and result.get("status") == "error"
        and "backend" not in result
        and result.get("message")
    ):
        _print_field("error", result["message"])
        return
    fields = dict(result)
    if command == "inspect" and "sequence_count" in fields:
        fields.pop("n", None)
    if command in ("align", "refine", "status"):
        for key in (
            "status",
            "backend",
            "method",
            "stage",
            "runtime_seconds",
            "alignment_path",
            "report_path",
            "viewer_url",
            "remote_status",
            "job_file",
            "stage_alignment_path",
            "input_verification",
            "fallback_reason",
            "promotion_notice",
            "code",
            "message",
            "failure",
        ):
            _print_field(key, fields.pop(key, None))
        if dimensions := format_dimensions(result.get("summary", {})):
            _print_field("output", dimensions)
        if not verbose:
            return
    for key, value in fields.items():
        _print_field(key, value)


def _resolve_demo_fasta(stack: ExitStack) -> str:
    here = Path(__file__).resolve().parent
    for candidate in (
        here / "assets" / "demo_viral_nt.fasta",
        here.parent / "assets" / "demo_viral_nt.fasta",
    ):
        if candidate.is_file():
            return str(candidate)
    embedded = globals().get("_DEMO_FASTA")
    if isinstance(embedded, str) and embedded:
        tmp_dir = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        demo_file = tmp_dir / "demo_viral_nt.fasta"
        demo_file.write_text(embedded, encoding="utf-8", newline="\n")
        return str(demo_file)
    return str(here / "assets" / "demo_viral_nt.fasta")


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    transport = {k: args.pop(k) for k in ("transport", "host", "port")}
    if command in (None, "serve"):
        try:
            from .server import serve
        except ImportError:
            parser.error(
                "MCP server mode requires the installed package ('uvx easymsa-mcp'). "
                "In standalone skill mode, invoke a subcommand directly: "
                "config, inspect, prepare, align, status, refine, summarize, or slice."
            )

        serve(**transport)
        return 0
    machine = args.pop("json")
    verbose = args.pop("verbose")
    expected = args.pop("expected_input_sha256", None)
    if command == "prepare" and args["reverse_complement_ids"] == ["auto"]:
        args["reverse_complement_ids"] = "auto"
    if command == "align":
        gpu, device = args.pop("gpu"), args.pop("gpu_device")
        if gpu or device is not None:
            params = args["algorithm_params"] or {}
            if gpu:
                params["gpu"] = True
            if device is not None:
                params["gpu_device"] = device
            args["algorithm_params"] = params
    with ExitStack() as demo_stack:
        if "path" in args:
            path, demo = args.pop("path"), args.pop("demo", False)
            if sum(bool(v) for v in (path, args["input_path"], demo)) != 1:
                parser.error("Give exactly one input FASTA path or use inspect --demo.")
            args["input_path"] = (
                _resolve_demo_fasta(demo_stack) if demo else path or args["input_path"]
            )
        token = poll_progress.set(_progress if not machine and sys.stderr.isatty() else None)
        try:
            result = _invoke(command, args, expected)
            just_chose_local = False
            if result.get("status") == "preference_required" and not machine and sys.stdin.isatty():
                chosen = _prompt_backend()
                if chosen in BACKENDS:
                    result = COMMANDS["config"](default_backend=chosen)
                    if result.get("configured"):
                        print(f"Saved default backend: {chosen}", file=sys.stderr)
                        just_chose_local = chosen == "local"
                        result = _invoke(command, args, expected)
            if (
                result.get("status") == "inhouse_local_unavailable"
                and not machine
                and sys.stdin.isatty()
            ):
                if just_chose_local and not result.get("available_legacy_fallbacks"):
                    result = {
                        "status": "error",
                        "message": f"{result.get('conda_install_hint')} {result.get('source_build_hint')}",
                    }
                else:
                    choice = _prompt_inhouse_unavailable(result)
                    if choice == "easymsa_cloud":
                        args["backend"] = "easymsa_cloud"
                        result = _invoke(command, args, expected)
                    elif choice == "legacy" and "allow_legacy_local_fallback" in args:
                        args["allow_legacy_local_fallback"] = True
                        result = _invoke(command, args, expected)
        finally:
            poll_progress.reset(token)
        if machine:
            print(json.dumps(result, allow_nan=False))
        else:
            _print_human(command, result, verbose)
        if result.get("status") in ("preference_required", "inhouse_local_unavailable"):
            return 2
        return int(result.get("status") in ("error", "failed", "expired", "cancelled", "canceled"))


if __name__ == "__main__":
    raise SystemExit(main())
