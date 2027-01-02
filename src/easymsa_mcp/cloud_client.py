"""EasyMSA HTTP v1. Never retry a submission or discard its accepted credentials."""

from __future__ import annotations

import gzip
import io
import json
import math
import os
import shutil
import time
import urllib.error
import urllib.request
from collections import Counter
from collections.abc import Callable, Iterator
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from datetime import datetime
from pathlib import Path
from typing import Any, get_args
from urllib.parse import quote, urlencode
from uuid import uuid4

from .bundle import JOB_FILE, alignment_dimensions, residue_digest, sha256, write_bundle
from .config import Settings, atomic_path, write_json
from .discovery import HALIGN_METHODS
from .fasta_prepare import check_protein_stops
from .fasta_stream import read_fasta, upload_stream
from .models import PATTERNS, CloudSubmission, JobCredentials, Pattern, Stage
from .output_paths import LOCAL_RESULTS, RUN_LOCK, SUBMIT_LOCK, _check_output, reserve_marker
from .qc_router import NT

# CLI calls can opt into polling updates without exposing callbacks to MCP clients.
poll_progress: ContextVar[Callable[[str, float], None] | None] = ContextVar(
    "poll_progress", default=None
)


class CloudError(Exception):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code


def job_urls(frontend: str, job_id: str, token: str, stage: Stage = "final") -> dict:
    if stage not in get_args(Stage):
        raise ValueError("Unknown result stage.")
    base = frontend.rstrip("/") + "/#/"
    suffix = f"{quote(job_id, safe='')}?token={quote(token, safe='')}"
    result = f"{base}results/{suffix}&stage={stage}"
    return {
        "status_page_url": base + "job/" + suffix,
        "result_page_url": result,
        "viewer_url": result + "&tab=alignment",
    }


def validate_protein_cloud_input(input_path: str | Path) -> None:
    """Validate protein FASTA before uploading to EasyMSA SuperMUSCLE."""
    allowed = set("ACDEFGHIKLMNPQRSTVWYBXZJUO-.")
    count = 0
    for count, row in enumerate(read_fasta(input_path), 1):
        check_protein_stops(row, input_path)
        seq = row.sequence.upper()
        bad = set(seq) - allowed
        if bad:
            raise ValueError(
                f"Unsupported amino acid characters in record '{row.id}': {''.join(sorted(bad))}."
            )
        if not seq.replace("-", "").replace(".", ""):
            raise ValueError(f"Empty or all-gap protein record: '{row.id}'.")
    if count < 2:
        raise ValueError("SuperMUSCLE requires at least two protein sequences.")


def validate_realign_input(input_path: str | Path, *, trial_limits: bool = True) -> None:
    """Validate a rectangular ReAlign-N alignment before opening a network request."""
    allowed = set("ACGTU-") if trial_limits else NT | {"-"}
    ids = set()
    width = None
    alphabet = set()
    for n, row in enumerate(read_fasta(input_path), 1):
        if row.id in ids:
            raise ValueError("ReAlign-N requires unique IDs.")
        ids.add(row.id)
        seq = row.sequence.upper()
        if not seq.strip("-"):
            raise ValueError("ReAlign-N rejects empty or all-gap rows.")
        alphabet.update(seq)
        if alphabet - allowed or {"T", "U"} <= alphabet:
            symbols = "ACGTU-" if trial_limits else "IUPAC nucleotides and '-'"
            raise ValueError(f"ReAlign-N requires {symbols} only, with no mixed T and U.")
        if width is None:
            width = len(seq)
        if width != len(seq):
            raise ValueError(
                f"ReAlign-N requires equal column counts. Record {n} ('{row.id}') has "
                f"length {len(seq)}, first row length {width}. "
                "Run 'easymsa-mcp align' first if the sequences are unaligned."
            )
        if trial_limits and (n > 2000 or width > 30000 or n * width > 1000000):
            raise ValueError(
                "ReAlign-N trial limits are 2000 rows, 30000 columns and 1000000 cells."
            )
    if len(ids) < 2:
        raise ValueError("ReAlign-N requires at least two sequences.")


def _compact(value, depth=0):
    """Bound verbose server diagnostics and suppress embedded residues."""
    if depth > 4:
        return "[omitted]"
    if isinstance(value, dict):
        compact = {
            str(k)[:100]: _compact(v, depth + 1)
            for k, v in list(value.items())[:24]
            if k.lower() not in {"sequence", "sequences", "alignment", "fasta", "token"}
        }
        alignment = value.get("alignment")
        if isinstance(alignment, dict):
            dimensions = {
                k: alignment[k]
                for k in ("sequenceCount", "alignmentLength", "gapPercentage")
                if type(alignment.get(k)) in (int, float)
            }
            if dimensions:
                compact["alignment"] = dimensions
        return compact
    if isinstance(value, list):
        return [_compact(v, depth + 1) for v in value[:8]]
    if isinstance(value, str):
        return value[:500]
    return value


def _summary(value: dict) -> dict:
    compact = _compact(value)
    if len(json.dumps(compact)) > 10000:
        return {"truncated": True, "fields": list(compact)[:24]}
    return compact


def _alignment_summary(value: dict) -> dict:
    """Keep dimensions available for verification even if diagnostics are truncated."""
    compact = _summary(value)
    rows, width, _ = alignment_dimensions(value)
    if (rows, width) != alignment_dimensions(compact)[:2]:
        if rows is not None:
            compact["sequence_count"] = rows
        if width is not None:
            compact["alignment_length"] = width
    return compact


def _completed_runtime(state: dict, saved: dict, directory: Path) -> float:
    """Prefer the server clock, then the first observation of completion."""
    start, end = state.get("startedAt"), state.get("completedAt")
    if isinstance(start, str) and isinstance(end, str):
        try:
            started = datetime.fromisoformat(start.replace("Z", "+00:00"))
            completed = datetime.fromisoformat(end.replace("Z", "+00:00"))
            if completed >= started:
                return round((completed - started).total_seconds(), 4)
        except (ValueError, TypeError):
            pass  # Malformed timestamps or incompatible time zones.
    elapsed = saved.get("completed_runtime_seconds")
    if elapsed is None:
        try:
            previous = json.loads((directory / "alignment_report.json").read_text(encoding="utf-8"))
            if isinstance(previous, dict):
                elapsed = previous.get("runtime_seconds")
        except (OSError, ValueError):
            pass
    if isinstance(elapsed, (int, float)) and math.isfinite(elapsed) and elapsed >= 0:
        return float(elapsed)
    now = time.time()
    return round(max(0.0, now - (saved.get("provenance") or {}).get("started_at", now)), 4)


def _matches_input(input_items: list[tuple[str, bytes]], observed: dict[str, bytes]) -> bool:
    """Allow reordered rows, keeping every digest bound to its original identifier."""
    if len(input_items) != len(observed):
        return False
    raw_ids = {identifier for identifier, _ in input_items}
    if len(raw_ids) == len(input_items):
        return dict(input_items) == observed

    # As in prepare_fasta, reserve even raw IDs that appear later in the file.
    expected = {}
    suffixes = Counter()
    for identifier, digest in input_items:
        suffixes[identifier] += 1
        name = identifier
        if suffixes[identifier] > 1:
            name = f"{identifier}.{suffixes[identifier]}"
            while name in raw_ids:
                suffixes[identifier] += 1
                name = f"{identifier}.{suffixes[identifier]}"
        expected[name] = digest
    if observed == expected:
        return True

    # A server can skip different suffixes on collision. Only collapse numeric
    # suffixes of repeated IDs, never a name present in the original input.
    if observed.keys() == expected.keys() or not raw_ids.issubset(observed):
        return False
    pairs = Counter()
    for name, digest in observed.items():
        if name not in raw_ids:
            base, _, suffix = name.rpartition(".")
            if (
                suffixes[base] < 2
                or not suffix.isdecimal()
                or suffix.startswith("0")
                or suffix == "1"
            ):
                return False
            name = base
        pairs[name, digest] += 1
    return pairs == Counter(input_items)


def _verify_download(saved: dict, downloaded: Path, summary: dict | None = None) -> str:
    """Validate the entire staged FASTA before deciding whether input comparison is possible."""
    observed_pairs: dict[str, bytes] = {}
    seen_ids = observed_pairs.keys()  # Live view avoids a second index for large downloads.
    width: int | None = None
    row_count = 0
    try:
        for row_count, row in enumerate(read_fasta(downloaded), 1):
            identifier = row.id
            if not row.sequence.strip("-."):
                raise CloudError(
                    "INTEGRITY_MISMATCH", "Downloaded alignment has an empty or all-gap row."
                )
            if identifier in seen_ids:
                raise CloudError(
                    "INTEGRITY_MISMATCH", "Downloaded alignment has duplicate sequence IDs."
                )
            if width is None:
                width = len(row.sequence)
            elif len(row.sequence) != width:
                raise CloudError(
                    "INTEGRITY_MISMATCH", "Downloaded alignment has unequal row lengths."
                )
            observed_pairs[identifier] = residue_digest(row.sequence)
    except ValueError as exc:
        raise CloudError("INTEGRITY_MISMATCH", "Downloaded alignment is not valid FASTA.") from exc
    if not row_count:
        raise CloudError("INTEGRITY_MISMATCH", "Downloaded alignment is empty.")
    expected_rows, expected_width, _ = alignment_dimensions(summary or {})
    if expected_rows is not None and row_count != expected_rows:
        raise CloudError(
            "INTEGRITY_MISMATCH",
            f"Downloaded row count ({row_count}) does not match server summary ({expected_rows}).",
        )
    if expected_width is not None and width != expected_width:
        raise CloudError(
            "INTEGRITY_MISMATCH",
            f"Downloaded alignment width ({width}) does not match server summary ({expected_width}).",
        )

    provenance = saved.get("provenance") or {}
    mode = saved.get("preprocess_mode")
    if mode == "filter" or (mode is None and "filter" in provenance.get("cli_arguments", [])):
        return "skipped_filter_mode"
    if not provenance.get("input_path"):
        return "no_local_input"
    source = Path(provenance["input_path"])
    expected = provenance.get("input_sha256")
    try:
        if not source.is_file() or (expected and sha256(source) != expected):
            return "no_local_input"
        input_items = [(row.id, residue_digest(row.sequence)) for row in read_fasta(source)]
    except OSError:
        return "no_local_input"
    if not _matches_input(input_items, observed_pairs):
        raise CloudError(
            "INTEGRITY_MISMATCH",
            "Downloaded cloud alignment sequence IDs or ungapped residues do not match the original input.",
        )
    return "verified"


_USE_HTTPX = False
if os.environ.get("EASYMSA_DISABLE_HTTPX") != "1":
    try:
        import httpx as _httpx

        _USE_HTTPX = True
    except ModuleNotFoundError:
        _httpx = None
else:
    _httpx = None


if _USE_HTTPX:
    HTTPError = _httpx.HTTPError
    TimeoutException = _httpx.TimeoutException
else:

    class HTTPError(Exception):
        """Standard-library HTTP transport error compatible with workflows and resume."""

    class TimeoutException(HTTPError):
        """Standard-library HTTP timeout error."""


class _NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


class _UrllibResponse:
    def __init__(self, status_code: int, raw: bytes | None = None, stream: Any = None) -> None:
        self.status_code = status_code
        self._raw = raw
        self._stream = stream

    @property
    def is_success(self) -> bool:
        return 200 <= self.status_code < 300

    def read(self) -> bytes:
        if self._raw is None:
            self._raw = self._stream.read() if self._stream is not None else b""
        return self._raw

    def json(self) -> Any:
        return json.loads(self.read().decode("utf-8"))

    def iter_bytes(self, chunk_size: int = 65536) -> Iterator[bytes]:
        if self._raw is not None:
            if self._raw:
                yield self._raw
            return
        while self._stream is not None:
            chunk = self._stream.read(chunk_size)
            if not chunk:
                break
            yield chunk

    def close(self) -> None:
        if self._stream is not None:
            self._stream.close()
            self._stream = None


class _UrllibClient:
    """Zero-dependency HTTP client matching the subset of httpx.Client used by EasyMSAClient."""

    def __init__(self, base_url: str, timeout: float) -> None:
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout
        self._opener = urllib.request.build_opener(_NoRedirectHandler())

    def close(self) -> None:
        return None

    def _url(self, path: str, params: dict[str, Any] | None = None) -> str:
        url = self.base_url + ("/" + path.lstrip("/") if not path.startswith("http") else "")
        if path.startswith("http"):
            url = path
        if params:
            query = urlencode({k: v for k, v in params.items() if v is not None})
            if query:
                url = f"{url}{'&' if '?' in url else '?'}{query}"
        return url

    def _open(
        self,
        req: urllib.request.Request,
        *,
        timeout: float | None = None,
        streaming: bool = False,
    ) -> _UrllibResponse:
        effective = self.timeout if timeout is None else timeout
        try:
            resp = self._opener.open(req, timeout=effective)
            status = getattr(resp, "status", resp.getcode())
            if streaming:
                return _UrllibResponse(status, stream=resp)
            try:
                return _UrllibResponse(status, raw=resp.read())
            finally:
                resp.close()
        except urllib.error.HTTPError as exc:
            try:
                body = exc.read()
            finally:
                exc.close()
            return _UrllibResponse(exc.code, raw=body)
        except TimeoutError as exc:
            raise TimeoutException(str(exc)) from exc
        except urllib.error.URLError as exc:
            if isinstance(exc.reason, TimeoutError):
                raise TimeoutException(str(exc)) from exc
            raise HTTPError(str(exc)) from exc
        except OSError as exc:
            raise HTTPError(str(exc)) from exc

    def get(
        self,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        timeout: float | None = None,
    ) -> _UrllibResponse:
        req = urllib.request.Request(
            self._url(path, params),
            headers={"Accept": "application/json", "User-Agent": "easymsa-portable/0.1"},
            method="GET",
        )
        return self._open(req, timeout=timeout, streaming=False)

    @contextmanager
    def stream(
        self,
        method: str,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        timeout: float | None = None,
    ) -> Iterator[_UrllibResponse]:
        req = urllib.request.Request(
            self._url(path, params),
            headers={"User-Agent": "easymsa-portable/0.1"},
            method=method.upper(),
        )
        resp = self._open(req, timeout=timeout, streaming=True)
        try:
            yield resp
        finally:
            resp.close()

    def post(
        self,
        path: str,
        *,
        data: dict[str, Any] | None = None,
        files: dict[str, tuple[str, Any, str]] | None = None,
        timeout: float | None = None,
    ) -> _UrllibResponse:
        boundary = f"----EasyMSABoundary{uuid4().hex}"
        buf = io.BytesIO()
        for key, value in (data or {}).items():
            buf.write(f"--{boundary}\r\n".encode("ascii"))
            buf.write(f'Content-Disposition: form-data; name="{key}"\r\n\r\n'.encode())
            buf.write(str(value).encode())
            buf.write(b"\r\n")
        for field_name, (filename, fileobj, content_type) in (files or {}).items():
            buf.write(f"--{boundary}\r\n".encode("ascii"))
            buf.write(
                f'Content-Disposition: form-data; name="{field_name}"; filename="{filename}"\r\n'.encode()
            )
            buf.write(f"Content-Type: {content_type}\r\n\r\n".encode("ascii"))
            shutil.copyfileobj(fileobj, buf, 1024 * 1024)
            buf.write(b"\r\n")
        buf.write(f"--{boundary}--\r\n".encode("ascii"))
        payload = buf.getvalue()
        req = urllib.request.Request(
            self._url(path),
            data=payload,
            headers={
                "Content-Type": f"multipart/form-data; boundary={boundary}",
                "Content-Length": str(len(payload)),
                "Accept": "application/json",
                "User-Agent": "easymsa-portable/0.1",
            },
            method="POST",
        )
        return self._open(req, timeout=timeout, streaming=False)


def _check(response: Any) -> None:
    if response.status_code == 410:
        raise CloudError(
            "JOB_EXPIRED", "Job expired or was deleted. EasyMSA retains results for seven days."
        )
    if not response.is_success:
        response.read()
        try:
            data = response.json()
            error = data.get("error", data)
            raise CloudError(
                error.get("code", f"HTTP_{response.status_code}"),
                str(error.get("message", "EasyMSA request failed."))[:500],
            )
        except (ValueError, AttributeError):
            raise CloudError(f"HTTP_{response.status_code}", "EasyMSA request failed.") from None


def _json(response: Any) -> dict:
    _check(response)
    body = response.json()
    if not isinstance(body, dict):
        raise CloudError("INVALID_RESPONSE", "Expected a JSON object from EasyMSA.")
    return body


@contextmanager
def _reserve_submission(directory: Path, *, import_job_id: str | None = None):
    """Serialize competing POSTs and check directory writability before transfer."""
    conflict = "Another submission has reserved this directory. Check its job status."
    with reserve_marker(directory / SUBMIT_LOCK, conflict):
        running = (directory / RUN_LOCK).exists()
        if import_job_id is not None and (
            running or any((directory / name).exists() for name in LOCAL_RESULTS)
        ):
            raise ValueError(
                f"Output directory '{directory}' already contains local alignment results. "
                f"Choose a new directory to import cloud job '{import_job_id}'."
            )
        if running:
            raise ValueError(
                f"Another alignment or refinement is currently running in '{directory}'. "
                "Choose a separate output directory."
            )
        if (directory / JOB_FILE).exists():
            raise ValueError(
                "This job already exists. Resume it with status or choose a new directory."
            )
        yield


class EasyMSAClient:
    def __init__(self, settings: Settings | None = None, *, transport: Any | None = None):
        self.settings = settings or Settings()
        if _USE_HTTPX:
            self.http = _httpx.Client(
                base_url=self.settings.api_base_url,
                timeout=self.settings.http_timeout,
                transport=transport,
                follow_redirects=False,
            )
        else:
            if transport is not None:
                raise RuntimeError("Custom httpx transport requires httpx to be installed.")
            self.http = _UrllibClient(
                base_url=self.settings.api_base_url,
                timeout=self.settings.http_timeout,
            )

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.http.close()

    def health(self) -> dict:
        return _json(self.http.get("/api/health"))

    def queue(self) -> dict:
        return _json(self.http.get("/api/health/queue"))

    def tools(self) -> dict:
        return _json(self.http.get("/api/health/tools"))

    def submit_job(
        self,
        input_path: str | Path,
        output_dir: str | Path,
        *,
        job_name: str | None = None,
        algorithm: str = "auto",
        algorithm_params: dict | None = None,
        preprocess_mode: str = "audit",
        preprocess_strictness: str = "normal",
        realign_enabled: bool = False,
        realign_pattern: Pattern = "local_then_global",
        metadata: dict | None = None,
    ) -> dict:
        normalized_algo = (
            "halign3"
            if algorithm in HALIGN_METHODS
            else "muscle5"
            if algorithm == "supermuscle"
            else algorithm
        )
        if normalized_algo == "muscle5":
            validate_protein_cloud_input(input_path)
        request = CloudSubmission(
            job_name=(job_name or f"msa-{uuid4().hex[:16]}").strip(),
            algorithm=normalized_algo,
            algorithm_params=algorithm_params or {},
            preprocess_mode=preprocess_mode,
            preprocess_strictness=preprocess_strictness,
            realign_enabled=realign_enabled,
            realign_pattern=realign_pattern,
        )
        fields = request.model_dump()
        fields["realign_pattern"] = PATTERNS[realign_pattern]
        fields["realign_enabled"] = str(realign_enabled).lower()
        fields["algorithm_params"] = json.dumps(request.algorithm_params, allow_nan=False)
        if request.algorithm == "muscle5":
            fields.pop("preprocess_strictness", None)
        return self._submit("/api/jobs", input_path, output_dir, fields, metadata)

    def submit_realign(
        self,
        input_path: str | Path,
        output_dir: str | Path,
        *,
        job_name: str | None = None,
        realign_pattern: Pattern = "local_then_global",
        metadata: dict | None = None,
    ) -> dict:
        validate_realign_input(input_path)
        request = CloudSubmission(
            job_name=(job_name or f"refine-{uuid4().hex[:16]}").strip(),
            realign_pattern=realign_pattern,
        )
        fields = {
            "job_name": request.job_name,
            "realign_pattern": PATTERNS[request.realign_pattern],
        }
        return self._submit("/api/realign/jobs", input_path, output_dir, fields, metadata)

    def _submit(self, endpoint, input_path, output_dir, fields, metadata):
        directory = Path(output_dir).expanduser().absolute()
        with _reserve_submission(directory):
            _check_output(Path(input_path).expanduser(), directory)
            with upload_stream(input_path, scratch_dir=directory) as upload:
                response = self.http.post(endpoint, data=fields, files={"input_file": upload})
            body = _json(response)
            if response.status_code != 202:
                raise CloudError("NOT_ACCEPTED", "Expected HTTP 202 from EasyMSA.")
            job = JobCredentials.model_validate(body)
            return self.save_job(
                directory,
                job,
                metadata or {},
                "supermuscle"
                if fields.get("algorithm") == "muscle5"
                else fields.get("algorithm", "realign_n"),
                preprocess_mode=fields.get("preprocess_mode", "audit"),
            )

    def save_job(
        self,
        directory: Path,
        job: JobCredentials,
        metadata: dict,
        method: str,
        *,
        preprocess_mode: str = "audit",
    ) -> dict:
        urls = job_urls(self.settings.frontend_base_url, job.jobId, job.token)
        saved = {
            **job.model_dump(),
            "statusUrl": urls["status_page_url"],
            "resultUrl": urls["result_page_url"],
            "viewerUrl": urls["viewer_url"],
            "api_base_url": self.settings.api_base_url,
            "method": method,
            "preprocess_mode": preprocess_mode,
            "provenance": metadata,
        }
        write_json(directory / JOB_FILE, saved)
        return {
            "status": "queued",
            "backend": "easymsa_cloud",
            "job_id": job.jobId,
            "job_file": str(directory / JOB_FILE),
            "method": method,
            **urls,
        }

    @staticmethod
    def _endpoint(job_id: str) -> str:
        if job_id in (".", ".."):
            raise ValueError("Invalid job ID.")
        return "/api/jobs/" + quote(job_id, safe="")

    def get_job(self, job_id: str, token: str, timeout: float | None = None) -> dict:
        return _json(
            self.http.get(
                self._endpoint(job_id),
                params={"token": token},
                timeout=timeout or self.settings.http_timeout,
            )
        )

    def _diagnostics(self, job: JobCredentials) -> dict:
        details = {}
        for kind in ("result", "summary"):
            try:
                response = self.http.get(
                    self._endpoint(job.jobId) + "/preprocess/" + kind, params={"token": job.token}
                )
                details["preprocess_" + kind] = _summary(_json(response))
            except (CloudError, HTTPError, ValueError):
                details["preprocess_" + kind] = {"unavailable": True}
        return details

    def download_alignment(
        self,
        job: JobCredentials,
        directory: Path,
        stage: Stage,
        decompress: bool,
        *,
        saved: dict | None = None,
        summary: dict | None = None,
    ) -> dict:
        if stage not in get_args(Stage):
            raise ValueError("Unknown result stage.")
        compressed, plain = directory / "aligned.fasta.gz", directory / "aligned.fasta"
        stage_gz = directory / f"aligned.{stage}.fasta.gz"
        stage_plain = directory / f"aligned.{stage}.fasta"
        with ExitStack() as files:
            stage_file = files.enter_context(atomic_path(compressed))
            with self.http.stream(
                "GET",
                self._endpoint(job.jobId) + "/download/alignment/gz",
                params={"token": job.token, "stage": stage},
            ) as response:
                _check(response)
                with stage_file.open("wb") as out:
                    for chunk in response.iter_bytes():
                        out.write(chunk)
            selected = stage_file
            if decompress:
                selected = files.enter_context(atomic_path(plain))
                with gzip.open(stage_file, "rb") as src, selected.open("wb") as dst:
                    shutil.copyfileobj(src, dst, 1024 * 1024)
            verification = _verify_download(saved or {}, selected, summary)
            shutil.copy2(stage_file, files.enter_context(atomic_path(stage_gz)))
            if decompress:
                shutil.copy2(selected, files.enter_context(atomic_path(stage_plain)))
        if not decompress:
            plain.unlink(missing_ok=True)
        return {
            "compressed_path": str(compressed),
            "alignment_path": str(plain if decompress else compressed),
            "stage_alignment_path": str(stage_plain if decompress else stage_gz),
            "input_verification": verification,
        }

    def resume(
        self,
        output_dir: str | Path,
        *,
        job_id: str | None = None,
        token: str | None = None,
        stage: Stage = "final",
        decompress_fasta: bool = True,
        wait_seconds: float = 30,
    ) -> dict:
        """Poll once even at zero wait, preserving the handle across timeouts and failures."""
        directory = Path(output_dir).expanduser().absolute()
        handle = directory / JOB_FILE
        if (job_id is None) != (token is None) or wait_seconds < 0:
            raise ValueError("Supply both job_id and token or neither, and a nonnegative wait.")
        if job_id is not None:
            requested = JobCredentials(jobId=job_id, token=token)
            if not handle.exists():
                with _reserve_submission(directory, import_job_id=job_id):
                    self.save_job(directory, requested, {}, "auto")
        saved = json.loads(handle.read_text(encoding="utf-8"))
        job = JobCredentials.model_validate(saved)
        if job_id is not None and (job_id, token) != (job.jobId, job.token):
            raise ValueError(
                "Different credentials are saved here. Use a separate output directory."
            )
        if saved.get("api_base_url", self.settings.api_base_url) != self.settings.api_base_url:
            raise ValueError("Set EASYMSA_API_BASE_URL to the original job server before resuming.")
        urls = job_urls(self.settings.frontend_base_url, job.jobId, job.token, stage)
        result = {
            "backend": "easymsa_cloud",
            "job_id": job.jobId,
            "job_file": str(handle),
            "stage": stage,
            "method": saved.get("method", "auto"),
            **urls,
        }
        poll_start = time.monotonic()
        deadline = poll_start + wait_seconds
        next_update = poll_start
        progress = poll_progress.get()
        try:
            while True:
                timeout = (
                    min(self.settings.http_timeout, max(0.01, deadline - time.monotonic()))
                    if wait_seconds
                    else None
                )
                state = self.get_job(job.jobId, job.token, timeout)
                status = state.get("status")
                if not status:
                    raise CloudError("INVALID_RESPONSE", "No job status in the EasyMSA response.")
                result.update(remote_status=status, progress=state.get("progress"))
                expiry_changed = state.get("expiresAt") and state["expiresAt"] != saved.get(
                    "expiresAt"
                )
                if expiry_changed:
                    saved["expiresAt"] = state["expiresAt"]
                    if status != "completed":
                        write_json(handle, saved)
                if status in ("completed", "failed", "expired", "cancelled", "canceled"):
                    break
                now = time.monotonic()
                if progress and now - poll_start > 2 and now >= next_update:
                    progress(status, now - poll_start)
                    next_update = now + 6
                remaining = deadline - now
                if remaining <= 0:
                    return {**result, "status": "running"}
                time.sleep(min(remaining, self.settings.poll_interval))
                if time.monotonic() >= deadline:
                    return {**result, "status": "running"}
            preprocess = state.get("preprocess") or {}
            warnings = preprocess.get("warningCounts") or preprocess.get("warnings") or {}
            if isinstance(warnings, dict):
                warnings = any(warnings.values())
            if (
                status == "failed"
                or warnings
                or preprocess.get("status") in ("failed", "warning", "warnings")
            ):
                result.update(self._diagnostics(job))
            if preprocess:
                result["preprocess"] = _summary(preprocess)
            if state.get("realignment"):
                result["realignment"] = _summary(state["realignment"])
                version = result["realignment"].get("version")
                if isinstance(version, str) and job.token in version:
                    del result["realignment"]["version"]
            if status != "completed":
                return {**result, "status": status, "failure": _summary(state.get("failure") or {})}
            elapsed = _completed_runtime(state, saved, directory)
            result["runtime_seconds"] = elapsed
            algorithm = state.get("algorithm") or {}
            if isinstance(algorithm, dict):
                resolved = algorithm.get("resolvedName") or algorithm.get("name")
                if isinstance(resolved, str) and resolved and job.token not in resolved:
                    result["method"] = resolved
            summary = self.http.get(
                self._endpoint(job.jobId) + "/results/summary",
                params={"token": job.token, "stage": stage},
            )
            result["summary"] = _alignment_summary(_json(summary))
            result.update(
                self.download_alignment(
                    job,
                    directory,
                    stage,
                    decompress_fasta,
                    saved=saved,
                    summary=result.get("summary"),
                ),
                status="completed",
            )
            # Leave the previous handle intact when a completed download fails verification.
            if expiry_changed or saved.get("completed_runtime_seconds") != elapsed:
                saved["completed_runtime_seconds"] = elapsed
                write_json(handle, saved)
            return write_bundle(directory, saved.get("provenance") or {}, result)
        except CloudError as exc:
            return {
                **result,
                "status": "expired" if exc.code == "JOB_EXPIRED" else "error",
                "code": exc.code,
                "message": str(exc),
            }
        except HTTPError as exc:
            return {
                **result,
                "status": "running"
                if isinstance(exc, TimeoutException) and result.get("remote_status") != "completed"
                else "error",
                "message": "Network interruption. Resume this job with get_msa_job without resubmitting.",
            }
