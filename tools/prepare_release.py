"""Synchronize package version across all manifests, skill files, and release bundles."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SEMVER_RE = re.compile(r"^\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?$")


def _replace_once(path: Path, pattern: str, replacement: str) -> None:
    text = path.read_text(encoding="utf-8")
    updated, count = re.subn(pattern, replacement, text, count=1, flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"Expected exactly 1 version match in {path}, found {count}")
    path.write_text(updated, encoding="utf-8", newline="\n")


def _update_json_version(path: Path, version: str) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    data["version"] = version
    if path.name == "server.json":
        for pkg in data.get("packages", []):
            pkg["version"] = version
    path.write_text(
        json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n"
    )


def collect_versions() -> dict[str, str]:
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    m_py = re.search(r'^version\s*=\s*"([^"]+)"', pyproject, flags=re.MULTILINE)

    init_py = (ROOT / "src" / "easymsa_mcp" / "__init__.py").read_text(encoding="utf-8")
    m_init = re.search(r'^__version__\s*=\s*"([^"]+)"', init_py, flags=re.MULTILINE)

    skill_md = (ROOT / "skills" / "multiple-sequence-alignment" / "SKILL.md").read_text(
        encoding="utf-8"
    )
    m_skill = re.search(r'^\s*version:\s*"([^"]+)"', skill_md, flags=re.MULTILINE)

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    m_readme = re.search(r"EasyMSA MCP, version ([0-9A-Za-z.-]+)\.", readme)
    m_mcp_name = re.search(r"<!--\s*mcp-name:\s*([^\s>]+)\s*-->", readme)
    usage = (ROOT / "skills" / "multiple-sequence-alignment" / "usage-guide.md").read_text(
        encoding="utf-8"
    )
    m_usage = re.search(r"EasyMSA MCP, version ([0-9A-Za-z.-]+)\.", usage)

    server = json.loads((ROOT / "server.json").read_text(encoding="utf-8"))
    plugin = json.loads((ROOT / "plugin.json").read_text(encoding="utf-8"))
    claude_plugin = json.loads(
        (ROOT / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8")
    )

    versions = {
        "pyproject.toml": m_py.group(1) if m_py else "",
        "src/easymsa_mcp/__init__.py": m_init.group(1) if m_init else "",
        "skills/multiple-sequence-alignment/SKILL.md": m_skill.group(1) if m_skill else "",
        "skills/multiple-sequence-alignment/usage-guide.md": m_usage.group(1) if m_usage else "",
        "README.md": m_readme.group(1) if m_readme else "",
        "server.json": str(server.get("version", "")),
        "plugin.json": str(plugin.get("version", "")),
        ".claude-plugin/plugin.json": str(claude_plugin.get("version", "")),
    }
    for idx, pkg in enumerate(server.get("packages", [])):
        versions[f"server.json#packages[{idx}]"] = str(pkg.get("version", ""))

    mcp_marker = m_mcp_name.group(1) if m_mcp_name else ""
    if mcp_marker != server.get("name"):
        raise ValueError(
            f"README.md mcp-name ({mcp_marker!r}) does not match server.json name ({server.get('name')!r})"
        )
    return versions


def check_consistency(expected_tag: str | None = None) -> str:
    versions = collect_versions()
    distinct = sorted(set(versions.values()))
    if len(distinct) != 1 or not SEMVER_RE.fullmatch(distinct[0]):
        raise ValueError(f"Version mismatch across repository manifests: {versions}")
    version = distinct[0]
    ref_name = expected_tag or os.environ.get("GITHUB_REF_NAME", "")
    if ref_name.startswith("v") and SEMVER_RE.fullmatch(ref_name[1:]) and ref_name[1:] != version:
        raise ValueError(f"Git tag {ref_name!r} does not match manifest version {version!r}")
    return version


def set_version(version: str, build_bundles: bool = True) -> dict[str, object]:
    if not SEMVER_RE.fullmatch(version):
        raise ValueError(f"Invalid semantic version: {version!r}")

    _replace_once(ROOT / "pyproject.toml", r'^version\s*=\s*"[^"]+"', f'version = "{version}"')
    _replace_once(
        ROOT / "src" / "easymsa_mcp" / "__init__.py",
        r'^__version__\s*=\s*"[^"]+"',
        f'__version__ = "{version}"',
    )
    _replace_once(
        ROOT / "skills" / "multiple-sequence-alignment" / "SKILL.md",
        r'^(\s*version:\s*)"[^"]+"',
        rf'\1"{version}"',
    )
    _replace_once(
        ROOT / "README.md",
        r"(EasyMSA MCP, version )[0-9A-Za-z.-]+(\.)",
        rf"\g<1>{version}\2",
    )
    _replace_once(
        ROOT / "skills" / "multiple-sequence-alignment" / "usage-guide.md",
        r"(EasyMSA MCP, version )[0-9A-Za-z.-]+(\.)",
        rf"\g<1>{version}\2",
    )
    for manifest in (
        ROOT / "server.json",
        ROOT / "plugin.json",
        ROOT / ".claude-plugin" / "plugin.json",
    ):
        _update_json_version(manifest, version)

    subprocess.run([sys.executable, str(ROOT / "tools" / "sync_skill.py")], cwd=ROOT, check=True)
    verified = check_consistency()
    bundle_info: dict[str, object] = {}
    if build_bundles:
        proc = subprocess.run(
            [sys.executable, str(ROOT / "tools" / "build_workbuddy_bundle.py")],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        bundle_info = json.loads(proc.stdout)
    return {"version": verified, "workbuddy_bundle": bundle_info}


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Bump or verify EasyMSA MCP release version across all manifests and bundles"
    )
    parser.add_argument("version", nargs="?", help="New semantic version (e.g. 0.1.5)")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify all manifests and README markers are consistent without modifying files",
    )
    parser.add_argument(
        "--no-bundle",
        action="store_true",
        help="Skip building dist/multiple-sequence-alignment-workbuddy.zip",
    )
    args = parser.parse_args()
    if args.check:
        version = check_consistency()
        print(json.dumps({"status": "ok", "version": version}))
        return 0
    if not args.version:
        parser.error("Provide a target version (e.g. 0.1.5) or pass --check")
    result = set_version(args.version.lstrip("v"), build_bundles=not args.no_bundle)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
