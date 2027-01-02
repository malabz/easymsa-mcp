"""Single execution policy for direct Python calls, CLI and MCP tools."""

import json
import math
import sqlite3
import time
from contextlib import contextmanager
from functools import wraps
from pathlib import Path
from typing import Literal

from .alignment_stats import extract_subalignment, summarize_alignment
from .bundle import config_cli_commands, provenance, write_bundle
from .cloud_client import CloudError, EasyMSAClient, HTTPError, validate_realign_input
from .config import Settings, configure_backend_preference
from .discovery import (
    DISPLAY_NAMES,
    HALIGN_METHODS,
    INHOUSE_METHODS,
    LEGACY_METHODS,
    LEGACY_TOOLS,
    TOOL_KEY,
    discover_tools,
    install_hint,
    source_build_hint,
)
from .fasta_prepare import check_protein_stops, prepare_fasta
from .fasta_stream import read_fasta
from .local_runner import run_local, select_method
from .models import (
    BackendChoice,
    FastaInspectionReport,
    Method,
    Pattern,
    Preprocess,
    Stage,
    Strictness,
    ValidationError,
    validate_algorithm_params,
    validate_call,
)
from .output_paths import RUN_LOCK, SUBMIT_LOCK, _check_output, reserve_marker
from .qc_router import inspect_fasta

Privacy = Literal["default", "local_only"]


def structured(fn):
    """Translate expected input, filesystem and network errors into compact tool results."""

    @wraps(fn)
    def call(*args, **kwargs) -> dict:
        try:
            return fn(*args, **kwargs)
        except ValidationError as exc:
            return {
                "status": "error",
                "message": str(exc.errors(include_input=False, include_url=False)[:3])[:800],
            }
        except CloudError as exc:
            return {"status": "error", "code": exc.code, "message": str(exc)}
        except HTTPError:
            return {
                "status": "error",
                "message": "The EasyMSA request was interrupted. Check existing jobs before retrying.",
            }
        except (OSError, ValueError, EOFError, sqlite3.Error) as exc:
            return {"status": "error", "message": str(exc)[:2200]}

    return call


def preference_required(preference: dict) -> dict:
    settings = Settings()
    cli_commands = config_cli_commands()
    return {
        "status": "preference_required",
        "configured": False,
        "started": False,
        "uploaded": False,
        "notice": "No alignment has started and no data has been uploaded.",
        "recommended_backend": "easymsa_cloud",
        "config_path": preference["config_path"],
        "available_local_tools": sorted(discover_tools()),
        "options": {
            "easymsa_cloud": f"(Recommended) Run nucleotide (HAlign-5/FMAlign2/minipoa/MAFFT/ReAlign-N) and protein (SuperMUSCLE) alignments on {settings.frontend_base_url} (API: {settings.api_base_url}) with auto-compressed upload, CART decision tree routing, and billion-cell interactive browser viewer — zero local setup required.",
            "local": "Run offline with installed EasyMSA tools (SuperMUSCLE, HAlign-5/4, FMAlign2, minipoa, ReAlign-N via Conda or GitHub source build) or last-resort legacy fallbacks without uploading sequences.",
        },
        "cli_commands": cli_commands,
        "action_required": (
            "No alignment has started and no data has been uploaded. "
            "Ask the user ONCE which default backend they prefer — recommending 'easymsa_cloud' first "
            "('easymsa_cloud' or 'local'). In an MCP client, call configure_backend_preference(default_backend=...) "
            f"and re-run this tool; in a terminal or standalone skill CLI, run `{cli_commands['easymsa_cloud']}` "
            f"or `{cli_commands['local']}` and retry. Future runs will use their saved choice automatically without asking again."
        ),
    }


def inhouse_local_unavailable(
    recommended: str,
    discovered: dict[str, str],
    *,
    protein: bool,
) -> dict:
    key = TOOL_KEY.get(recommended, recommended)
    display = DISPLAY_NAMES.get(key, recommended)
    legacy = [] if recommended == "realign_n" else [m for m in LEGACY_TOOLS if m in discovered]
    conda_hint = install_hint(recommended)
    src_hint = source_build_hint(recommended)
    options = {
        "easymsa_cloud": (
            f"(Recommended) Run this job on remote EasyMSA Cloud ({Settings().frontend_base_url}) "
            f"to execute genuine '{display}' with zero local installation (pass backend='easymsa_cloud', "
            "or call configure_backend_preference('easymsa_cloud') to switch future defaults)."
        ),
        "install_conda": conda_hint,
        "install_source": src_hint,
    }
    if legacy:
        options["legacy_local_fallback"] = (
            "Last resort only (if Conda, source build, and remote easymsa_cloud are all declined): "
            f"re-run with allow_legacy_local_fallback=True (CLI: --allow-legacy-local-fallback) to use local '{legacy[0]}'."
        )
    return {
        "status": "inhouse_local_unavailable",
        "recommended_backend": "easymsa_cloud",
        "recommended_method": recommended,
        "available_local_tools": sorted(discovered),
        "available_legacy_fallbacks": legacy,
        "conda_install_hint": conda_hint,
        "source_build_hint": src_hint,
        "options": options,
        "action_required": (
            f"EasyMSA's in-house engine '{display}' is not installed locally. Do NOT silently downgrade to legacy tools. "
            "Follow this order: (1) install via Conda ('-c malab') if convenient; "
            f"(2) otherwise compile from GitHub source and set EASYMSA_{key.upper()}_BIN; "
            "(3) if local installation/compilation cannot run our software, ASK THE USER AGAIN whether to run on remote "
            "'easymsa_cloud' (pass backend='easymsa_cloud'); "
            "(4) ONLY if Conda, source build, and remote 'easymsa_cloud' are all ruled out"
            + (
                f", re-run with allow_legacy_local_fallback=True to use legacy '{legacy[0]}'."
                if legacy
                else ", report that no compatible local aligner is installed."
            )
        ),
    }


@contextmanager
def _reserve_run_dir(path: Path, directory: Path):
    conflict = (
        f"Another alignment or refinement is currently running in '{directory}'. "
        "Choose a separate output directory."
    )
    with reserve_marker(directory / RUN_LOCK, conflict):
        if (directory / SUBMIT_LOCK).exists():
            raise ValueError(
                "Another submission has reserved this directory. Check its job status."
            )
        _check_output(path, directory)
        yield


def _validate_input(report: FastaInspectionReport) -> None:
    if report.n == 0:
        raise ValueError(
            "Input FASTA contains 0 sequences. Check the file path and FASTA '>' headers."
        )
    if report.n == 1:
        raise ValueError(
            "Input FASTA contains only 1 sequence; multiple sequence alignment requires "
            "at least 2 sequences."
        )
    if report.empty_rows:
        raise ValueError(
            f"Input FASTA contains {report.empty_rows} empty or all-gap sequence(s). "
            "Run 'easymsa-mcp prepare <input> -o clean.fasta' (or prepare_fasta) "
            "to remove empty records first."
        )
    if report.alphabet in ("empty", "mixed_or_invalid"):
        if report.mixed_t_u:
            raise ValueError(
                "Input mixes DNA 'T' and RNA 'U' residues. Standardize to one nucleotide alphabet "
                "(inspect with 'easymsa-mcp inspect <input> --json')."
            )
        raise ValueError(
            "Input contains mixed alphabets or unsupported residue symbols. "
            "Run 'easymsa-mcp inspect <input> --json' to review invalid_count and warnings."
        )


def _local_fallback_details(recommended: str | None, method: str) -> dict:
    if recommended not in INHOUSE_METHODS:
        return {}
    key = TOOL_KEY.get(recommended, recommended)
    display_name = DISPLAY_NAMES[key]
    legacy = method in LEGACY_METHODS
    if legacy:
        notice = (
            f"Local auto mode fell back to legacy aligner '{method}' because EasyMSA's "
            f"recommended in-house aligner '{display_name}' was not found on PATH."
        )
    elif method == "supermuscle" and key != "supermuscle":
        notice = (
            "Aligned locally with EasyMSA's cross-platform SuperMUSCLE because "
            f"'{display_name}' was not found locally."
        )
    else:
        return {}
    return {
        "inhouse_recommended_method": recommended,
        "legacy_fallback_used": legacy,
        "promotion_notice": f"{notice} {install_hint(recommended)}",
    }


def _execute(
    *,
    input_path: str,
    output_dir: str,
    backend: BackendChoice,
    method: Method,
    refine: bool,
    realign_enabled: bool,
    realign_pattern: Pattern,
    threads: int | None,
    wait: bool,
    max_wait_seconds: float,
    timeout_seconds: float | None,
    save_preference_and_run: bool,
    privacy: Privacy,
    job_name: str | None,
    decompress_fasta: bool,
    allow_protein_local_fallback: bool = False,
    allow_legacy_local_fallback: bool = False,
    preprocess_mode: Preprocess = "audit",
    preprocess_strictness: Strictness = "normal",
    algorithm_params: dict | None = None,
) -> dict:
    if privacy == "local_only" and backend == "easymsa_cloud":
        raise ValueError("privacy='local_only' cannot be combined with backend='easymsa_cloud'.")
    pref = configure_backend_preference()
    if not pref["configured"]:
        if save_preference_and_run and backend != "auto":
            pref = configure_backend_preference(backend)
        elif privacy != "local_only":
            return preference_required(pref)
    active = pref["default_backend"] if backend == "auto" else backend
    if privacy == "local_only":
        active = "local"
    if (
        (threads is not None and threads < 1)
        or max_wait_seconds < 0
        or not math.isfinite(max_wait_seconds)
    ):
        raise ValueError("Threads must be positive and wait time must be finite and nonnegative.")
    if timeout_seconds is not None and (not math.isfinite(timeout_seconds) or timeout_seconds <= 0):
        raise ValueError("Timeout must be positive and finite.")
    started = time.time()
    path = Path(input_path).expanduser().absolute()
    directory = Path(output_dir).expanduser().absolute()
    _check_output(path, directory)
    if (directory / RUN_LOCK).exists():
        raise ValueError(
            f"Another alignment or refinement is currently running in '{directory}'. "
            "Choose a separate output directory."
        )
    if (directory / SUBMIT_LOCK).exists():
        raise ValueError("Another submission has reserved this directory. Check its job status.")
    if active == "easymsa_cloud" and {"gpu", "gpu_device"}.intersection(algorithm_params or {}):
        raise ValueError(
            "GPU options ('gpu' / 'gpu_device') are only supported for local SuperMUSCLE "
            "(backend='local', method='supermuscle'), not on easymsa_cloud."
        )
    qc = inspect_fasta(str(path))
    report = FastaInspectionReport.model_validate(qc)
    _validate_input(report)
    if refine and active == "easymsa_cloud":
        validate_realign_input(path)
    protein = report.alphabet == "protein"
    if protein and not refine:
        for row in read_fasta(path):
            check_protein_stops(row, path)
    if protein and (refine or realign_enabled):
        raise ValueError("ReAlign-N only supports nucleotide alignments.")
    requested_method = method
    fallback = False
    if protein and active == "easymsa_cloud":
        if method in HALIGN_METHODS or method in ("fmalign2_mafft", "minipoa"):
            raise ValueError(
                f"{method} only supports nucleotide sequences. Use method='supermuscle' or 'auto' for protein alignment."
            )
        if method in LEGACY_METHODS:
            if allow_protein_local_fallback and method in discover_tools():
                active = "local"
                fallback = True
            else:
                return {
                    "status": "error",
                    "code": "PROTEIN_LOCAL_REQUIRED",
                    "message": f"EasyMSA cloud protein jobs use SuperMUSCLE (method='auto' or 'supermuscle'). Running {method} on proteins requires backend='local'. "
                    + install_hint(method),
                }
        else:
            method = "muscle5"
    if active == "local" and refine:
        discovered = discover_tools()
        if "realign_n" not in discovered and privacy != "local_only":
            validate_realign_input(path, trial_limits=False)
            return inhouse_local_unavailable("realign_n", discovered, protein=False)
    if active == "local" and not refine:
        if preprocess_mode != "audit" or preprocess_strictness != "normal":
            raise ValueError(
                "Local alignment requires preprocess_mode='audit' and preprocess_strictness='normal'."
            )
        discovered = discover_tools()
        if (
            privacy != "local_only"
            and requested_method == "auto"
            and report.recommended_method in INHOUSE_METHODS
            and not qc.get("inhouse_tool_available")
            and not allow_legacy_local_fallback
        ):
            return inhouse_local_unavailable(report.recommended_method, discovered, protein=protein)
        method = select_method(method, report.recommended_method, protein, discovered)
        if (
            requested_method == "auto"
            and method == report.recommended_method == "mafft"
            and not {"mode", "maxiterate"}.intersection(algorithm_params or {})
        ):
            # A mafft_auto leaf overrides the small-cohort MAFFT default. Record it for replay.
            algorithm_params = {"mode": "auto", **(algorithm_params or {})}
        if algorithm_params:
            validate_algorithm_params(method, algorithm_params, local=True)
            if threads is None:
                threads = algorithm_params.get("thread")
    args = [
        "refine" if refine else "align",
        "--input",
        str(path),
        "--backend",
        active,
        "--realign-pattern",
        realign_pattern,
    ]
    if active == "local":
        args.extend(["--privacy", "local_only"])
    if not refine:
        args.extend(
            [
                "--method",
                method,
                "--preprocess-mode",
                preprocess_mode,
                "--preprocess-strictness",
                preprocess_strictness,
            ]
        )
        if realign_enabled:
            args.append("--realign-enabled")
        if algorithm_params:
            args.extend(["--algorithm-params", json.dumps(algorithm_params, sort_keys=True)])
    if threads is not None:
        args.extend(["--threads", str(threads)])
    if timeout_seconds is not None:
        args.extend(["--timeout-seconds", str(timeout_seconds)])
    if not decompress_fasta:
        args.append("--no-decompress-fasta")
    metadata = provenance(path, qc, args, started)
    if not refine:
        metadata["requested_method"] = requested_method
    if active == "local":
        with _reserve_run_dir(path, directory):
            options = {
                "threads": threads,
                "timeout_seconds": timeout_seconds,
                "realign_pattern": realign_pattern,
            }
            result = run_local(
                path,
                directory,
                "realign_n" if refine else method,
                output_name="initial.fasta" if realign_enabled else "aligned.fasta",
                protein=protein,
                algorithm_params=algorithm_params,
                **options,
            )
            if realign_enabled:
                initial = result
                result = run_local(
                    Path(initial["alignment_path"]), directory, "realign_n", **options
                )
                result.update(
                    method=method,
                    initial_path=initial["alignment_path"],
                    initial_command=initial["command"],
                    realignment={"status": "completed", "pattern": realign_pattern},
                )
            if fallback:
                result["fallback_reason"] = (
                    "Protein input was routed to a local aligner. No upload was made."
                )
            if not refine and requested_method == "auto":
                result.update(_local_fallback_details(report.recommended_method, method))
            result["summary"] = summarize_alignment(result["alignment_path"])
            return write_bundle(directory, metadata, result)

    with EasyMSAClient() as client:
        kwargs = {"job_name": job_name, "realign_pattern": realign_pattern, "metadata": metadata}
        if refine:
            result = client.submit_realign(path, directory, **kwargs)
        else:
            if not protein and method in ("supermuscle", "muscle5", "muscle", "clustalo"):
                raise ValueError(
                    f"{method} requires backend='local' for nucleotide sequences (on EasyMSA cloud, SuperMUSCLE is for protein jobs)."
                )
            if method in ("muscle", "clustalo"):
                raise ValueError(f"{method} requires backend='local'.")
            params = dict(algorithm_params or {})
            if threads is not None:
                params["thread"] = threads
            result = client.submit_job(
                path,
                directory,
                algorithm=method,
                algorithm_params=params,
                realign_enabled=realign_enabled,
                preprocess_mode=preprocess_mode,
                preprocess_strictness=preprocess_strictness,
                **kwargs,
            )
        if not wait or max_wait_seconds == 0:
            if wait:
                result.update(status="running", remote_status="queued")
            return result
        return client.resume(
            directory, wait_seconds=max_wait_seconds, decompress_fasta=decompress_fasta
        )


@structured
@validate_call
def run_msa(
    input_path: str,
    output_dir: str,
    backend: BackendChoice = "auto",
    method: Method = "auto",
    realign_enabled: bool = False,
    realign_pattern: Pattern = "local_then_global",
    threads: int | None = None,
    wait: bool = True,
    max_wait_seconds: float = 120,
    save_preference_and_run: bool = False,
    allow_protein_local_fallback: bool = True,
    allow_legacy_local_fallback: bool = False,
    privacy: Privacy = "default",
    job_name: str | None = None,
    preprocess_mode: Preprocess = "audit",
    preprocess_strictness: Strictness = "normal",
    algorithm_params: dict | None = None,
    decompress_fasta: bool = True,
    timeout_seconds: float | None = None,
) -> dict:
    """Align FASTA in a fresh directory. Ask once on preference_required and only save an explicit choice. Use local_only for private data. Local SuperMUSCLE accepts mode, gpu, gpu_device and thread in algorithm_params. Resume with get_msa_job (CLI: easymsa-mcp status -o DIR)."""
    return _execute(refine=False, **locals())


@structured
@validate_call
def refine_alignment(
    input_path: str,
    output_dir: str,
    backend: BackendChoice = "auto",
    realign_pattern: Pattern = "local_then_global",
    threads: int | None = None,
    wait: bool = True,
    max_wait_seconds: float = 120,
    save_preference_and_run: bool = False,
    privacy: Privacy = "default",
    job_name: str | None = None,
    decompress_fasta: bool = True,
    timeout_seconds: float | None = None,
) -> dict:
    """Refine an existing nucleotide alignment with ReAlign-N. Honor the saved choice and validate cloud trial limits before uploading."""
    return _execute(refine=True, method="auto", realign_enabled=False, **locals())


@structured
@validate_call
def get_msa_job(
    output_dir: str,
    job_id: str | None = None,
    token: str | None = None,
    stage: Stage = "final",
    decompress_fasta: bool = True,
    wait_seconds: float = 30,
) -> dict:
    """Resume from easymsa_job.json or a job ID and token. Poll and download the selected stage without submitting."""
    if not math.isfinite(wait_seconds):
        raise ValueError("Use a finite wait time.")
    with EasyMSAClient() as client:
        return client.resume(
            output_dir,
            job_id=job_id,
            token=token,
            stage=stage,
            decompress_fasta=decompress_fasta,
            wait_seconds=wait_seconds,
        )


TOOLS = (
    structured(configure_backend_preference),
    structured(inspect_fasta),
    structured(prepare_fasta),
    run_msa,
    get_msa_job,
    refine_alignment,
    structured(summarize_alignment),
    structured(extract_subalignment),
)
