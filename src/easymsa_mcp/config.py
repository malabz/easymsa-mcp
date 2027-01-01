"""Shared atomic storage and environment settings, including the portable CLI."""

from __future__ import annotations

import json
import math
import os
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal

Backend = Literal["easymsa_cloud", "local"]
BACKENDS = ("easymsa_cloud", "local")
DEFAULT_API_SITE = "https://api.easymsa.cn"
DEFAULT_FRONTEND_SITE = "https://easymsa.cn"
DEFAULT_SITE = DEFAULT_FRONTEND_SITE


@contextmanager
def atomic_path(destination: Path) -> Iterator[Path]:
    """Publish a complete file on the same filesystem, including on Windows."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    handle, name = tempfile.mkstemp(
        dir=destination.parent, prefix=".easymsa-", suffix=destination.suffix
    )
    os.close(handle)
    stage = Path(name)
    try:
        yield stage
        stage.replace(destination)
    finally:
        stage.unlink(missing_ok=True)


def write_json(path: Path, data: dict) -> None:
    with atomic_path(path) as stage, stage.open("w", encoding="utf-8", newline="\n") as out:
        json.dump(data, out, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())


def config_path() -> Path:
    return (
        Path(os.getenv("EASYMSA_CONFIG_PATH") or "~/.easymsa-mcp/config.json")
        .expanduser()
        .absolute()
    )


def configure_backend_preference(
    default_backend: Backend | None = None, reset: bool = False
) -> dict:
    """Read the default, save the user's explicit choice, or reset the saved file. Environment wins."""
    path = config_path()
    if reset and default_backend is not None:
        raise ValueError("Choose either reset or default_backend.")
    if reset:
        path.unlink(missing_ok=True)
    if default_backend is not None:
        if default_backend not in BACKENDS:
            raise ValueError("Choose easymsa_cloud or local.")
        timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
        saved = {"default_backend": default_backend, "configured_at": timestamp}
        write_json(path, saved)
        result = {"configured": True, "config_path": str(path), **saved}
        override = os.getenv("EASYMSA_DEFAULT_BACKEND")
        if override in BACKENDS:
            result.update(effective_backend=override, source="environment")
        return result

    selected = os.getenv("EASYMSA_DEFAULT_BACKEND")
    result = {
        "configured": False,
        "default_backend": None,
        "config_path": str(path),
        "configured_at": None,
    }
    if selected in BACKENDS:
        return {**result, "configured": True, "default_backend": selected, "source": "environment"}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return result
    except ValueError:
        data = None
    if not isinstance(data, dict) or data.get("default_backend") not in BACKENDS:
        return {**result, "warning": "Invalid preference file. Save a backend to repair it."}
    return {
        **result,
        "configured": True,
        "default_backend": data["default_backend"],
        "configured_at": data.get("configured_at"),
    }


def _timeout(name: str, default: float) -> float:
    value = float(os.getenv(name, default))
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive number.")
    return value


@dataclass(frozen=True)
class Settings:
    api_base_url: str = field(
        default_factory=lambda: os.getenv("EASYMSA_API_BASE_URL", DEFAULT_API_SITE).rstrip("/")
    )
    frontend_base_url: str = field(
        default_factory=lambda: os.getenv(
            "EASYMSA_FRONTEND_BASE_URL", DEFAULT_FRONTEND_SITE
        ).rstrip("/")
    )
    http_timeout: float = field(default_factory=lambda: _timeout("EASYMSA_HTTP_TIMEOUT", 60))
    local_timeout: float = field(default_factory=lambda: _timeout("EASYMSA_LOCAL_TIMEOUT", 1800))
    poll_interval: float = field(default_factory=lambda: _timeout("EASYMSA_POLL_INTERVAL", 2))
