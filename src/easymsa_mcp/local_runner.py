"""Local CLI execution without a shell, with isolated scratch space and residue checks."""

from __future__ import annotations

import os
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

from .bundle import residue_digest
from .cloud_client import validate_realign_input
from .config import Settings, atomic_path
from .discovery import PROTEIN_TOOLS, discover_tools
from .fasta_stream import Record, read_fasta, temporary_index, write_fasta
from .models import PATTERNS, Pattern, validate_algorithm_params

TOOL = {"halign3": "halign", "fmalign2_mafft": "fmalign2", "muscle5": "supermuscle"}


def install_hint(method: str) -> str:
    key = TOOL.get(method, method)
    if key == "supermuscle":
        hint = (
            "Install SuperMUSCLE with 'conda install -c malab -c conda-forge supermuscle' "
            "(https://github.com/pinglu-zhang/SuperMUSCLE)"
        )
    elif key in ("mafft", "muscle", "clustalo"):
        hint = f"Install {key} with 'conda install -c bioconda {key}'"
    else:
        hint = {
            "halign": "Install HAlign on PATH (Java is required for the HAlign 3 JAR)",
            "fmalign2": "Install FMAlign2 with its ext directory and MAFFT on PATH",
            "realign_n": "Install ReAlign-N and MAFFT on PATH",
        }.get(key, f"Install {key} on PATH")
    return f"{hint} or set EASYMSA_{key.upper()}_BIN to its executable path."


def select_method(method: str, recommended: str, protein: bool, tools: dict) -> str:
    allowed = PROTEIN_TOOLS if protein else (*PROTEIN_TOOLS, "halign3", "fmalign2_mafft", "minipoa")
    if method == "auto":
        method = next((m for m in (recommended, *allowed) if TOOL.get(m, m) in tools), recommended)
    if method == "halign":
        method = "halign3"
    elif method == "muscle5":
        method = "supermuscle"
    if method not in allowed:
        raise ValueError("Local protein alignment requires supermuscle, mafft, muscle or clustalo.")
    if TOOL.get(method, method) not in tools:
        raise ValueError(install_hint(method))
    return method


def _mafft_options(n: int, params: dict) -> list[str]:
    mode = params.get("mode")
    if mode is None:
        if n < 200:
            mode = "localpair"
        else:
            mode = "fast" if "maxiterate" in params else "auto"
    if mode == "auto":
        args = ["--auto"]
    elif mode == "fast":
        args = ["--retree", "2", "--maxiterate", str(params.get("maxiterate", 0))]
    else:
        args = ["--" + mode, "--maxiterate", str(params.get("maxiterate", 1000))]
    if params.get("reorder"):
        args.append("--reorder")
    return args


def build_command(
    binary: str,
    method: str,
    n: int,
    threads: int,
    pattern: Pattern,
    *,
    protein: bool = True,
    algorithm_params: dict | None = None,
) -> tuple[list[str], bool]:
    """Return arguments and whether stdout is the aligned FASTA."""
    params = algorithm_params or {}
    validate_algorithm_params(method, params, local=True)
    prefix = [binary]
    suffix = Path(binary).suffix.lower()
    if suffix == ".py":
        prefix = [sys.executable, binary]
    elif suffix == ".jar":
        prefix = ["java", "-jar", binary]
    t = str(threads)
    src, dest = "input.fasta", "result.fasta"
    if method == "mafft":
        alphabet = "--amino" if protein else "--nuc"
        return prefix + [alphabet] + _mafft_options(n, params) + ["--thread", t, src], True
    if method == "minipoa":
        return prefix + [src, "-S", "-t", t, "-r1"], True
    if method in ("supermuscle", "muscle5", "muscle"):
        mode = params.get("mode", "auto")
        if mode == "auto":
            limit = 1000 if method == "muscle" else 500
            mode = "align" if n <= limit else "super5"
        args = ["-" + mode, src]
        if method == "muscle":
            args.extend(["-output", dest, "-threads", t])
        else:
            if mode == "super5":
                args.append("-amino" if protein else "-nt")
            args.extend(["-t", t, "-o", dest])
            if params.get("gpu", "gpu_device" in params):
                args.append("-gpu")
                if "gpu_device" in params:
                    args.extend(["-gpu-device", str(params["gpu_device"])])
    elif method == "clustalo":
        args = ["-i", src, "-o", dest, "--outfmt=fasta", "--threads", t, "--force"]
    elif method == "halign3":
        args = ["-t", t, "-o", dest, src] if suffix == ".jar" else ["-i", src, "-o", dest, "-t", t]
    elif method == "fmalign2_mafft":
        args = ["-i", src, "-o", dest, "-p", "mafft", "-t", t]
    elif method == "realign_n":
        args = ["-r", "raw.fasta", "-a", src, "-o", dest, "-p", PATTERNS[pattern]]
    else:
        raise ValueError("Unsupported local method.")
    return prefix + args, False


def _prepare(path: Path, work: Path, db: sqlite3.Connection, refine: bool) -> tuple[int, bool]:
    db.execute(
        "CREATE TABLE records (id TEXT PRIMARY KEY, header TEXT, residues BLOB) WITHOUT ROWID"
    )
    rna = False
    count = 0

    def normalized():
        nonlocal count, rna
        for count, row in enumerate(read_fasta(path), 1):
            key = f"seq{count:09d}"
            seq = row.sequence.upper().replace(".", "-")
            if refine:
                rna |= "U" in seq
                seq = seq.replace("U", "T")
            else:
                seq = seq.replace("-", "")
            db.execute("INSERT INTO records VALUES (?,?,?)", (key, row.header, residue_digest(seq)))
            yield Record(key, seq)

    write_fasta(work / "input.fasta", normalized())
    if refine:
        write_fasta(
            work / "raw.fasta",
            (Record(r.id, r.sequence.replace("-", "")) for r in read_fasta(work / "input.fasta")),
        )
    return count, rna


def _verified(path: Path, db: sqlite3.Connection, rna: bool):
    width = None
    if not path.is_file() or not path.stat().st_size:
        raise ValueError("Aligner produced no FASTA output.")
    for row in read_fasta(path):
        found = db.execute("SELECT header,residues FROM records WHERE id=?", (row.id,)).fetchone()
        if not found or residue_digest(row.sequence) != found[1]:
            raise ValueError("Aligner changed IDs or ungapped residues.")
        if width is None:
            width = len(row.sequence)
        if len(row.sequence) != width or not width:
            raise ValueError("Aligner output has empty or unequal-length rows.")
        db.execute("DELETE FROM records WHERE id=?", (row.id,))
        seq = row.sequence.upper().replace(".", "-")
        yield Record(found[0], seq.replace("T", "U") if rna else seq)
    if width is None or db.execute("SELECT 1 FROM records LIMIT 1").fetchone():
        raise ValueError("Aligner output is missing FASTA records.")


if os.name == "nt":
    import win32api
    import win32con
    import win32job


def _wait(proc: subprocess.Popen, timeout: float) -> None:
    """Contain child writers spawned by virtualenv launchers or CLI wrappers."""
    job = None
    try:
        if os.name == "nt":
            job = win32job.CreateJobObject(None, "")
            access = win32con.PROCESS_SET_QUOTA | win32con.PROCESS_TERMINATE
            try:
                handle = win32api.OpenProcess(access, False, proc.pid)
                try:
                    win32job.AssignProcessToJobObject(job, handle)
                finally:
                    handle.Close()
            except win32api.error as exc:
                if proc.poll() is not None:
                    return
                proc.kill()
                raise OSError("Unable to isolate the aligner process tree.") from exc
        proc.wait(timeout=timeout)
    except (subprocess.TimeoutExpired, KeyboardInterrupt):
        if job is not None:
            win32job.TerminateJobObject(job, 1)
        else:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        proc.wait()
        raise
    finally:
        if job is not None:
            job.Close()


@contextmanager
def _scratch(directory: Path):
    temp = tempfile.TemporaryDirectory(dir=directory)
    try:
        yield Path(temp.name)
    finally:
        # Windows can briefly keep inherited handles open after job termination.
        for attempt in range(7):
            try:
                temp.cleanup()
                break
            except PermissionError:
                if os.name != "nt" or attempt == 6:
                    raise
                time.sleep(0.02 * 2**attempt)


def run_local(
    input_path: Path,
    output_dir: Path,
    method: str,
    *,
    threads: int | None = None,
    timeout_seconds: float | None = None,
    realign_pattern: Pattern = "local_then_global",
    output_name: str = "aligned.fasta",
    protein: bool = False,
    algorithm_params: dict | None = None,
) -> dict:
    tools = discover_tools()
    key = TOOL.get(method, method)
    if key not in tools:
        raise ValueError(install_hint(method))
    timeout = timeout_seconds if timeout_seconds is not None else Settings().local_timeout
    if threads is None:
        threads = (algorithm_params or {}).get("thread", 1)
    if type(threads) is not int or threads < 1 or timeout <= 0:
        raise ValueError("Threads and timeout must be positive.")
    refine = method == "realign_n"
    if refine:
        validate_realign_input(input_path, trial_limits=False)
    output_dir.mkdir(parents=True, exist_ok=True)
    target = output_dir / output_name
    if input_path.resolve() == target.resolve():
        raise ValueError("Choose a different output directory to preserve the input.")
    with _scratch(output_dir) as work, temporary_index() as db:
        n, rna = _prepare(input_path, work, db, refine)
        cmd, stdout = build_command(
            tools[key],
            method,
            n,
            threads,
            realign_pattern,
            protein=protein,
            algorithm_params=algorithm_params,
        )
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        if "mafft" in tools:
            env["PATH"] = str(Path(tools["mafft"]).parent) + os.pathsep + env.get("PATH", "")
        if method == "fmalign2_mafft":
            for name in ("temp", "input", "output"):
                (work / name).mkdir()
            ext = Path(tools[key]).parent / "ext"
            if ext.is_dir():
                shutil.copytree(ext, work / "ext")
                shutil.copy2(tools[key], work / "FMAlign2")
        with (
            (work / ("result.fasta" if stdout else "stdout.log")).open("wb") as out,
            (work / "stderr.log").open("w+b") as log,
        ):
            with subprocess.Popen(
                cmd,
                cwd=work,
                env=env,
                shell=False,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=log,
                start_new_session=os.name != "nt",
            ) as proc:
                try:
                    _wait(proc, timeout)
                except subprocess.TimeoutExpired:
                    raise ValueError(f"{method} timed out after {timeout:g} seconds.") from None
            log.seek(max(0, log.tell() - 2000))
            tail = log.read().decode("utf-8", errors="replace").strip()
            if proc.returncode:
                raise ValueError(f"{method} exited with code {proc.returncode}. {tail}")
        with atomic_path(target) as temp:
            write_fasta(temp, _verified(work / "result.fasta", db, rna))
        return {
            "backend": "local",
            "method": method,
            "status": "completed",
            "alignment_path": str(target),
            "command": cmd,
            "stderr": tail,
            "threads": threads,
        }
