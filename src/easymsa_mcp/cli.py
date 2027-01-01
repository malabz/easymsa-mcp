"""Human and JSON CLI sharing the MCP execution policy."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import get_args

from . import __version__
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
            sub.add_argument("--output", "--output-path", "-o", dest="output_path", required=True)
        if name == "prepare":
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
            sub.add_argument("--output-dir", "-o", required=True)
            sub.add_argument(
                "--decompress-fasta", action=argparse.BooleanOptionalAction, default=True
            )
        if name in ("align", "refine"):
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
            sub.add_argument("--sequence-ids", nargs="+")
            sub.add_argument("--id-regex")
            sub.add_argument("--reference-id")
            for flag in ("start-col", "end-col", "ref-start", "ref-end"):
                sub.add_argument("--" + flag, type=int)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    transport = {k: args.pop(k) for k in ("transport", "host", "port")}
    if command in (None, "serve"):
        from .server import serve

        serve(**transport)
        return 0
    machine = args.pop("json")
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
    if "path" in args:
        path, demo = args.pop("path"), args.pop("demo", False)
        if sum(bool(v) for v in (path, args["input_path"], demo)) != 1:
            parser.error("Give exactly one input FASTA path or use inspect --demo.")
        args["input_path"] = (
            str(Path(__file__).parent / "assets" / "demo_viral_nt.fasta")
            if demo
            else path or args["input_path"]
        )
    result = COMMANDS[command](**args)
    if result.get("status") == "preference_required" and not machine and sys.stdin.isatty():
        for key, explanation in result["options"].items():
            print(f"{key} — {explanation}", file=sys.stderr)
        try:
            answer = input("Choose the default once (easymsa_cloud or local) > ").strip()
        except EOFError:
            answer = ""
        if answer in BACKENDS:
            saved = COMMANDS["config"](default_backend=answer)
            result = COMMANDS[command](**args) if saved.get("configured") else saved
    if machine:
        print(json.dumps(result, allow_nan=False))
    else:
        for key, value in result.items():
            if value is not None:
                if isinstance(value, (dict, list)):
                    value = json.dumps(value, ensure_ascii=False, indent=2)
                print(f"{key.replace('_', ' ').capitalize()}    {value}")
    if result.get("status") == "preference_required":
        return 2
    return int(result.get("status") in ("error", "failed", "expired", "cancelled", "canceled"))


if __name__ == "__main__":
    raise SystemExit(main())
