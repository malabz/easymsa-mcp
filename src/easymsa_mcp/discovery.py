"""Find local aligners without launching them."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

BINARIES = {
    "supermuscle": ("supermuscle",),
    "mafft": ("mafft",),
    "muscle": ("muscle", "muscle5"),
    "clustalo": ("clustalo",),
    "halign": ("halign", "halign4", "halign5"),
    "fmalign2": ("fmalign2", "FMAlign2"),
    "minipoa": ("minipoa",),
    "realign_n": ("realign_n", "ReAlign-N", "realign-n"),
}
PROTEIN_TOOLS = ("supermuscle", "mafft", "muscle", "clustalo")


def discover_tools() -> dict[str, str]:
    """Environment overrides are executable paths, never shell snippets."""
    tools = {}
    for key, aliases in BINARIES.items():
        override = os.getenv(f"EASYMSA_{key.upper()}_BIN")
        if override:
            aliases = (os.path.expanduser(override),)
        for alias in aliases:
            path = shutil.which(alias)
            if override and Path(alias).is_file() and Path(alias).suffix.lower() in {".py", ".jar"}:
                path = alias
            if path:
                tools[key] = str(Path(path).absolute())
                break
    return tools
