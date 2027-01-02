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
from .discovery import (
    HALIGN_METHODS,
    TOOL_KEY,
    discover_tools,
    halign_method_for_binary,
    install_hint,
    local_priority_order,
    resolve_auto_method,
)
from .fasta_stream import Record, read_fasta, temporary_index, write_fasta
from .models import PATTERNS, Pattern, validate_algorithm_params

_RESIDUE_ERROR = "Aligner changed IDs or ungapped residues."


def _local_method(method: str, tools: dict[str, str] | None = None) -> str:
    if method in HALIGN_METHODS:
        if tools and "halign" in tools:
            return halign_method_for_binary(tools["halign"], requested=method)
        return "halign5" if method == "halign" else method
    return "supermuscle" if method == "muscle5" else method


def select_method(method: str, recommended: str | None, protein: bool, tools: dict) -> str:
    allowed = local_priority_order(recommended, protein)
    if method == "auto":
        resolved = resolve_auto_method(recommended, protein, tools)
        if resolved is None:
            raise ValueError(install_hint(allowed[0]))
        return resolved
    if protein and (method in HALIGN_METHODS or _local_method(method) not in allowed):
        raise ValueError("Local protein alignment requires supermuscle, mafft, muscle or clustalo.")
    resolved = _local_method(method, tools)
    if resolved not in allowed and resolved not in HALIGN_METHODS:
        raise ValueError("Local protein alignment requires supermuscle, mafft, muscle or clustalo.")
    if TOOL_KEY.get(resolved, resolved) not in tools:
        raise ValueError(install_hint(method))
    return resolved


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
    elif method in HALIGN_METHODS:
        stem = Path(binary).stem.lower()
        h5_opts = {"msa_tool", "insertion_merge", "enable_wfa"}.intersection(params)
        is_h5 = suffix != ".jar" and (
            "halign5" in stem or (suffix == ".py" and method == "halign5" and bool(h5_opts))
        )
        if h5_opts and not is_h5:
            raise ValueError(
                "HAlign-5 options (msa_tool, insertion_merge, enable_wfa) require an halign5 executable."
            )
        if is_h5:
            args = [
                "--no-reference-output",
                "-w",
                "halign5_work",
                "-i",
                src,
                "-o",
                dest,
                "-t",
                t,
            ]
            if "msa_tool" in params:
                args.extend(["--msa-tool", str(params["msa_tool"])])
            if "insertion_merge" in params:
                args.extend(["--insertion-merge", str(params["insertion_merge"])])
            if params.get("enable_wfa"):
                args.append("--enable-wfa")
        elif suffix != ".jar" and "halign4" in stem:
            args = ["-i", src, "-o", dest, "-t", t]
        else:
            args = ["-t", t, "-o", dest, src]
    elif method == "fmalign2_mafft":
        args = ["-i", src, "-o", dest, "-p", "mafft", "-t", t]
    elif method == "realign_n":
        args = ["-r", "raw.fasta", "-a", src, "-o", dest, "-p", PATTERNS[pattern]]
    else:
        raise ValueError("Unsupported local method.")
    return prefix + args, False


def _prepare(
    path: Path,
    work: Path,
    db: sqlite3.Connection,
    *,
    refine: bool,
    normalize_rna: bool,
    allow_iupac_n_restore: bool,
) -> tuple[int, bool]:
    db.execute(
        "CREATE TABLE records (id TEXT PRIMARY KEY, header TEXT, digest BLOB, original TEXT) "
        "WITHOUT ROWID"
    )
    rna = False
    count = 0

    def normalized():
        nonlocal count, rna
        has_t = False
        for count, row in enumerate(read_fasta(path), 1):
            key = f"seq{count:09d}"
            seq = row.sequence.upper().replace(".", "-")
            if normalize_rna:
                rna |= "U" in seq
                has_t |= "T" in seq
                if rna and has_t:
                    raise ValueError("Input mixes DNA 'T' and RNA 'U' residues.")
                seq = seq.replace("U", "T")
            if not refine:
                seq = seq.replace("-", "")
            original = seq if allow_iupac_n_restore else None
            db.execute(
                "INSERT INTO records VALUES (?,?,?,?)",
                (key, row.header, residue_digest(seq), original),
            )
            yield Record(key, seq)

    write_fasta(work / "input.fasta", normalized())
    if refine:
        write_fasta(
            work / "raw.fasta",
            (Record(r.id, r.sequence.replace("-", "")) for r in read_fasta(work / "input.fasta")),
        )
    return count, rna


def _restore_iupac(seq: str, original: str) -> str:
    """Only an N at the corresponding ambiguous input residue may be repaired."""
    if len(seq) - seq.count("-") != len(original):
        raise ValueError(_RESIDUE_ERROR)
    restored = list(seq)
    index = 0
    for column, actual in enumerate(seq):
        if actual == "-":
            continue
        expected = original[index]
        index += 1
        if actual != expected:
            if actual != "N" or expected not in "RYSWKMBDHV":
                raise ValueError(_RESIDUE_ERROR)
            restored[column] = expected
    return "".join(restored)


def _verified(
    path: Path, db: sqlite3.Connection, rna: bool, *, allow_iupac_n_restore: bool = False
):
    width = None
    if not path.is_file() or not path.stat().st_size:
        raise ValueError("Aligner produced no FASTA output.")
    for row in read_fasta(path):
        found = db.execute(
            "SELECT header,digest,original FROM records WHERE id=?", (row.id,)
        ).fetchone()
        if not found:
            raise ValueError(_RESIDUE_ERROR)
        header, digest, original = found
        seq = row.sequence.upper().replace(".", "-")
        if residue_digest(seq) != digest:
            if not allow_iupac_n_restore or original is None:
                raise ValueError(_RESIDUE_ERROR)
            seq = _restore_iupac(seq, original)
            if residue_digest(seq) != digest:
                raise ValueError(_RESIDUE_ERROR)
        if width is None:
            width = len(row.sequence)
        if len(row.sequence) != width or not width:
            raise ValueError("Aligner output has empty or unequal-length rows.")
        db.execute("DELETE FROM records WHERE id=?", (row.id,))
        yield Record(header, seq.replace("T", "U") if rna else seq)
    if width is None or db.execute("SELECT 1 FROM records LIMIT 1").fetchone():
        raise ValueError("Aligner output is missing FASTA records.")


_HAS_WIN32JOB = False
if os.name == "nt":
    try:
        import win32api
        import win32con
        import win32job

        _HAS_WIN32JOB = True
    except ModuleNotFoundError:
        _HAS_WIN32JOB = False


def _wait(proc: subprocess.Popen, timeout: float) -> None:
    """Contain child writers spawned by virtualenv launchers or CLI wrappers."""
    job = None
    try:
        if os.name == "nt" and _HAS_WIN32JOB:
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
        elif os.name == "nt":
            subprocess.run(
                ["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
            )
            proc.kill()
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
    method = _local_method(method, tools)
    key = TOOL_KEY.get(method, method)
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
        allow_restore = not protein and (method in HALIGN_METHODS or method == "minipoa")
        n, rna = _prepare(
            input_path,
            work,
            db,
            refine=refine,
            normalize_rna=not protein,
            allow_iupac_n_restore=allow_restore,
        )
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
        # Conda wrappers such as realign_n launch companion executables by name.
        directories = [str(Path(tools[key]).parent)]
        if "mafft" in tools:
            directories.append(str(Path(tools["mafft"]).parent))
        env["PATH"] = os.pathsep.join([*dict.fromkeys(directories), env.get("PATH", "")])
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
            verified = _verified(
                work / "result.fasta", db, rna, allow_iupac_n_restore=allow_restore
            )
            write_fasta(temp, verified)
        return {
            "backend": "local",
            "method": method,
            "status": "completed",
            "alignment_path": str(target),
            "command": cmd,
            "stderr": tail,
            "threads": threads,
        }
