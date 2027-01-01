"""Single execution policy for direct Python calls, CLI and MCP tools."""

import json
import math
import sqlite3
import time
from functools import wraps
from pathlib import Path
from typing import Literal

import httpx
from pydantic import ValidationError, validate_call

from .alignment_stats import extract_subalignment, summarize_alignment
from .bundle import JOB_FILE, provenance, write_bundle
from .cloud_client import CloudError, EasyMSAClient, validate_realign_input
from .config import Settings, configure_backend_preference
from .discovery import discover_tools
from .fasta_prepare import prepare_fasta
from .local_runner import INSTALL, run_local, select_method
from .models import (
    BackendChoice,
    FastaInspectionReport,
    Method,
    Pattern,
    Preprocess,
    Stage,
    Strictness,
    validate_algorithm_params,
)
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
        except httpx.HTTPError:
            return {
                "status": "error",
                "message": "The EasyMSA request was interrupted. Check existing jobs before retrying.",
            }
        except (OSError, ValueError, EOFError, sqlite3.Error) as exc:
            return {"status": "error", "message": str(exc)[:2200]}

    return call


def preference_required(preference: dict) -> dict:
    settings = Settings()
    return {
        "status": "preference_required",
        "configured": False,
        "config_path": preference["config_path"],
        "available_local_tools": sorted(discover_tools()),
        "options": {
            "easymsa_cloud": f"Run nucleotide (HAlign/FMAlign2/minipoa/MAFFT/ReAlign-N) and protein (SuperMUSCLE) alignments on {settings.frontend_base_url} (API: {settings.api_base_url}) with auto-compressed upload and billion-cell interactive browser viewer.",
            "local": "Run alignments locally offline using installed CLI tools (supermuscle, mafft, muscle, clustalo, halign, fmalign2, minipoa, realign_n) without uploading sequences.",
        },
        "action_required": "Ask the user ONCE which default backend they prefer ('easymsa_cloud' or 'local'), call configure_backend_preference(default_backend=...), and then re-run this tool. Future runs will use their saved choice automatically without asking again.",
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
    preprocess_mode: Preprocess = "audit",
    preprocess_strictness: Strictness = "normal",
    algorithm_params: dict | None = None,
) -> dict:
    pref = configure_backend_preference()
    if not pref["configured"]:
        if save_preference_and_run and backend != "auto":
            pref = configure_backend_preference(backend)
        else:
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
    if any(
        path.resolve() == (directory / name).resolve()
        for name in (
            "aligned.fasta",
            "aligned.fasta.gz",
            "initial.fasta",
            "report.md",
            "reproduce.sh",
            "alignment_report.json",
            JOB_FILE,
        )
    ):
        raise ValueError("Choose a different output directory to preserve the input.")
    if (directory / JOB_FILE).exists():
        raise ValueError(
            "An EasyMSA job is already saved here. Resume it or choose another output directory."
        )
    if refine and active == "easymsa_cloud":
        validate_realign_input(path)
    qc = inspect_fasta(str(path))
    report = FastaInspectionReport.model_validate(qc)
    if report.n < 2 or report.empty_rows or report.alphabet in ("empty", "mixed_or_invalid"):
        raise ValueError(
            "Provide at least two nonempty homologous rows of one alphabet. Check inspect_fasta warnings."
        )
    protein = report.alphabet == "protein"
    if protein and (refine or realign_enabled):
        raise ValueError("ReAlign-N only supports nucleotide alignments.")
    fallback = False
    if protein and active == "easymsa_cloud":
        if method in ("halign", "halign3", "fmalign2_mafft", "minipoa"):
            raise ValueError(
                f"{method} only supports nucleotide sequences. Use method='supermuscle' or 'auto' for protein alignment."
            )
        if method in ("mafft", "muscle", "clustalo"):
            if allow_protein_local_fallback and method in discover_tools():
                active = "local"
                fallback = True
            else:
                return {
                    "status": "error",
                    "code": "PROTEIN_LOCAL_REQUIRED",
                    "message": f"EasyMSA cloud protein jobs use SuperMUSCLE (method='auto' or 'supermuscle'). Running {method} on proteins requires backend='local'. "
                    + INSTALL,
                }
        else:
            method = "muscle5"
    if active == "local" and not refine:
        if preprocess_mode != "audit" or preprocess_strictness != "normal":
            raise ValueError(
                "Local alignment requires preprocess_mode='audit' and preprocess_strictness='normal'."
            )
        method = select_method(method, report.recommended_method, protein, discover_tools())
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
    if active == "local":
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
            result = run_local(Path(initial["alignment_path"]), directory, "realign_n", **options)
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
    privacy: Privacy = "default",
    job_name: str | None = None,
    preprocess_mode: Preprocess = "audit",
    preprocess_strictness: Strictness = "normal",
    algorithm_params: dict | None = None,
    decompress_fasta: bool = True,
    timeout_seconds: float | None = None,
) -> dict:
    """Align FASTA in a fresh directory. Ask once on preference_required and only save an explicit choice. Use local_only for private data. Local SuperMUSCLE accepts mode, gpu, gpu_device and thread in algorithm_params. Resume with get_msa_job."""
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
