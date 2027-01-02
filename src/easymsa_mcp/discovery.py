"""Find local aligners and share local routing and installation guidance with QC."""

from __future__ import annotations

import os
import platform
import re
import shutil
import sys
from collections.abc import Collection
from functools import cache
from pathlib import Path

BINARIES = {
    "supermuscle": ("supermuscle",),
    "mafft": ("mafft",),
    "muscle": ("muscle", "muscle5"),
    "clustalo": ("clustalo",),
    "halign": ("halign5", "halign4", "halign"),
    "fmalign2": ("fmalign2", "FMAlign2"),
    "minipoa": ("minipoa",),
    "realign_n": ("realign_n", "ReAlign-N", "realign-n"),
}
INHOUSE_TOOLS = ("supermuscle", "halign", "fmalign2", "minipoa", "realign_n")
LEGACY_TOOLS = ("mafft", "muscle", "clustalo")
PROTEIN_TOOLS = ("supermuscle", *LEGACY_TOOLS)
HALIGN_METHODS = {"halign", "halign3", "halign4", "halign5"}
INHOUSE_METHODS = {"supermuscle", "muscle5", *HALIGN_METHODS, "fmalign2_mafft", "minipoa"}
LEGACY_METHODS = frozenset(LEGACY_TOOLS)
TOOL_KEY = {
    **dict.fromkeys(HALIGN_METHODS, "halign"),
    "fmalign2_mafft": "fmalign2",
    "muscle5": "supermuscle",
}
DISPLAY_NAMES = {
    "supermuscle": "SuperMUSCLE",
    "halign": "HAlign-5",
    "fmalign2": "FMAlign2",
    "minipoa": "minipoa",
    "realign_n": "ReAlign-N",
}
SOURCE_REPOS = {
    "supermuscle": "https://github.com/pinglu-zhang/SuperMUSCLE",
    "halign": "https://github.com/pinglu-zhang/HAlign-5",
    "fmalign2": "https://github.com/malabz/FMAlign2",
    "minipoa": "https://github.com/NCl3-lhd/minipoa",
    "realign_n": "https://github.com/malabz/ReAlign-N",
}
SOURCE_BUILDS = {
    "supermuscle": (
        "git clone https://github.com/pinglu-zhang/SuperMUSCLE.git && cd SuperMUSCLE && "
        "make -j CPU_ONLY=1 PORTABLE=1  # binary: bin/supermuscle -> set EASYMSA_SUPERMUSCLE_BIN"
    ),
    "halign": (
        "git clone https://github.com/pinglu-zhang/HAlign-5.git && cd HAlign-5 && "
        "cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN5_NATIVE_ARCH=OFF && "
        "cmake --build build --target halign5 -j 4  # binary: build/halign5 -> set EASYMSA_HALIGN_BIN"
    ),
    "fmalign2": (
        "git clone https://github.com/malabz/FMAlign2.git && cd FMAlign2 && "
        'make -j && make install PREFIX="$HOME/.local"  '
        "# binary: $HOME/.local/bin/fmalign2 -> set EASYMSA_FMALIGN2_BIN"
    ),
    "minipoa": (
        "git clone https://github.com/NCl3-lhd/minipoa.git && cd minipoa && "
        "cmake -S . -B build && cmake --build build -j 4  "
        "# binary: build/bin/minipoa -> set EASYMSA_MINIPOA_BIN"
    ),
    "realign_n": (
        "git clone https://github.com/malabz/ReAlign-N.git && cd ReAlign-N && "
        "make && make -C src/global_realignment  "
        "# place realign_n and src/global_realignment/bin/Release/global_realignment together "
        "-> set EASYMSA_REALIGN_N_BIN"
    ),
}


def source_build_hint(method: str) -> str:
    """Return official GitHub source build command and env override for an in-house engine."""
    key = TOOL_KEY.get(method, method)
    if key not in SOURCE_BUILDS:
        return f"Build {key} from source and set EASYMSA_{key.upper()}_BIN."
    return f"Build from source ({SOURCE_REPOS[key]}): `{SOURCE_BUILDS[key]}`."


def halign_method_for_binary(binary: str | Path, requested: str = "halign5") -> str:
    """Report the actual HAlign generation discovered on disk instead of legacy halign3."""
    path = Path(binary)
    stem = path.stem.lower()
    if path.suffix.lower() == ".jar" or stem in {"halign", "halign3"} or "halign3" in stem:
        return "halign3"
    if "halign5" in stem:
        return "halign5"
    if "halign4" in stem:
        return "halign4"
    return requested if requested in {"halign3", "halign4", "halign5"} else "halign5"


def local_priority_order(recommended: str | None, protein: bool) -> tuple[str, ...]:
    """Rank compatible initial aligners. ReAlign-N is only used for refinement."""
    if protein:
        return PROTEIN_TOOLS
    if recommended in HALIGN_METHODS:
        return ("halign5", "minipoa", "fmalign2_mafft", "supermuscle", *LEGACY_TOOLS)
    if recommended == "fmalign2_mafft":
        return ("fmalign2_mafft", "halign5", "minipoa", "supermuscle", *LEGACY_TOOLS)
    default = ("minipoa", "supermuscle", "halign5", "fmalign2_mafft")
    if recommended == "mafft":
        # Honor an explicit CART mafft_auto leaf before trying in-house replacements.
        return ("mafft", *default, "muscle", "clustalo")
    return (*default, *LEGACY_TOOLS)


def resolve_auto_method(
    recommended: str | None, protein: bool, available_local_tools: Collection[str]
) -> str | None:
    for method in local_priority_order(recommended, protein):
        key = TOOL_KEY.get(method, method)
        if key in available_local_tools:
            if key == "halign" and isinstance(available_local_tools, dict):
                return halign_method_for_binary(available_local_tools[key])
            return method
    return None


def install_hint(method: str, *, platform: str | None = None) -> str:
    """Give a native Conda command or alternatives for Linux-only packages."""
    key = TOOL_KEY.get(method, method)
    override = f"EASYMSA_{key.upper()}_BIN"
    channels = "conda install -c malab -c conda-forge"
    cross_platform = "our cross-platform aligner SuperMUSCLE"
    supermuscle = f"'{channels} supermuscle'"
    if key == "supermuscle":
        hint = (
            f"Install {cross_platform} with {supermuscle} "
            f"or build from source ({SOURCE_REPOS['supermuscle']}: `make -j CPU_ONLY=1 PORTABLE=1`)"
        )
    elif key in LEGACY_METHODS:
        hint = (
            f"Install {key} with 'conda install -c bioconda {key}' "
            f"(or install EasyMSA's faster cross-platform SuperMUSCLE via {supermuscle})"
        )
    elif key in INHOUSE_TOOLS:
        name = DISPLAY_NAMES[key]
        repo = SOURCE_REPOS[key]
        package = "halign5" if key == "halign" else key
        if key != "minipoa":
            channels += " -c bioconda"
        command = f"'{channels} {package}'"
        if not (platform or sys.platform).startswith("linux"):
            packages = "HAlign-5/HAlign-4" if key == "halign" else name
            linux_only = f"{packages} Conda packages currently support Linux only."
            cloud = "backend='easymsa_cloud' (https://easymsa.cn)"
            wsl = f"run in WSL2/Linux via {command} or build from source ({repo})"
            if key == "realign_n":
                return (
                    f"{linux_only} Use {cloud} for online ReAlign-N refinement, "
                    f"or {wsl} (or set {override})."
                )
            extra = " with zero install" if key == "halign" else ""
            return (
                f"{linux_only} Recommended options: (1) use {cloud} to run {name} online{extra}, "
                f"(2) {wsl}, or (3) install {cross_platform} locally with {supermuscle} "
                f"(or set {override})."
            )
        description = {
            "halign": "high-throughput aligner",
            "fmalign2": "ultra-long sequence aligner",
            "minipoa": "partial-order aligner",
            "realign_n": "nucleotide refinement engine",
        }[key]
        hint = (
            f"Install our {description} {name} on Linux with {command} "
            f"(or build from source: {repo})"
        )
        if key == "halign":
            hint += " (or halign4)"
    else:
        hint = f"Install {key} on PATH"
    return f"{hint}, or set {override} to its executable path."


@cache
def _host_glibc() -> tuple[int, ...] | None:
    if not sys.platform.startswith("linux"):
        return None
    lib, version = platform.libc_ver()
    if lib != "glibc" or not version:
        return None
    parts = [int(p) for p in version.split(".") if p.isdigit()]
    return tuple(parts) if len(parts) >= 2 else None


def _elf_glibc_compatible(path: Path) -> bool:
    """Skip Linux ELF binaries built against a newer glibc than the host without launching them."""
    host = _host_glibc()
    if host is None or not path.is_file():
        return True
    try:
        with path.open("rb") as handle:
            if handle.read(4) != b"\x7fELF":
                return True
            data = handle.read(16 * 1024 * 1024)
    except OSError:
        return True
    required = [
        tuple(int(x) for x in match.split(b"."))
        for match in re.findall(rb"GLIBC_(\d+\.\d+(?:\.\d+)?)\x00", data)
    ]
    return not required or max(required) <= host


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
                resolved = Path(path).absolute()
                if not override and not _elf_glibc_compatible(resolved):
                    continue
                tools[key] = str(resolved)
                break
    return tools
