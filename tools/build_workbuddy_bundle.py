"""Build Tencent WorkBuddy skill ZIP bundle and 512x512 PNG icon from canonical skill files."""

from __future__ import annotations

import argparse
import json
import struct
import zipfile
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKILL_DIR = ROOT / "skills" / "multiple-sequence-alignment"
ICON_ASSET = ROOT / "assets" / "logo-512.png"

BUNDLE_FILES = (
    "usage-guide.md",
    "scripts/fasta_qc.py",
    "references/algorithm-selection.md",
    "references/easymsa-cloud-protocol.md",
    "references/troubleshooting.md",
    "assets/demo_viral_nt.fasta",
)


def _read_version() -> str:
    data = json.loads((ROOT / "server.json").read_text(encoding="utf-8"))
    return str(data["version"])


def _yaml_quote(value: str) -> str:
    escaped = value.replace("\\", "\\\\").replace('"', '\\"')
    return f'"{escaped}"'


def build_workbuddy_skill_markdown(canonical_text: str, version: str) -> str:
    """Inject WorkBuddy marketplace metadata while keeping canonical Markdown body identical."""
    parts = canonical_text.split("---", 2)
    if len(parts) != 3:
        raise ValueError("SKILL.md is missing YAML frontmatter delimiters")
    body = parts[2].lstrip("\r\n")
    description = (
        "Use when aligning homologous DNA, RNA or protein FASTA (.fa/.fasta/.faa/.aln) sequences, "
        "running SuperMUSCLE, MAFFT, MUSCLE, HAlign, FMAlign2, minipoa or ReAlign-N, working with "
        "viral, organellar or rRNA cohorts, or performing alignment QC and coordinate slicing. "
        "用于多序列比对（MSA）、核酸或蛋白质序列比对、比对精修、质量检查与区间切片。"
    )
    description_zh = (
        "基于 EasyMSA 云端与本地双引擎的大规模 DNA、RNA 与蛋白质多序列比对（MSA）技能，"
        "内置 12 层 CART 决策树自动推荐算法（SuperMUSCLE / HAlign-5 / FMAlign2 / minipoa / ReAlign-N），"
        "支持质量统计、区间切片与十亿格矩阵在线交互可视化。"
    )
    description_en = (
        "Large-scale DNA, RNA, and protein multiple sequence alignment (MSA) skill with an "
        "embedded 12-level CART algorithm selector, ReAlign-N refinement, QC statistics, "
        "subalignment slicing, and billion-cell interactive viewer links."
    )
    examples_zh = [
        "检查我的 FASTA 序列文件并自动推荐最合适的多序列比对算法",
        "使用 EasyMSA 对这批病毒基因组或蛋白质序列进行多序列比对并返回在线可视化链接",
        "统计比对后 FASTA 文件的保守性、缺失率（Gap）和异常序列，并截取指定参考坐标区间",
    ]
    examples_en = [
        "Inspect my FASTA file and recommend the best multiple sequence alignment method",
        "Align this nucleotide or protein FASTA via EasyMSA and return the interactive viewer link",
        "Summarize conservation, gap fraction, and outlier rows of my aligned FASTA",
    ]
    frontmatter = [
        "---",
        "name: multiple-sequence-alignment",
        f"display_name: {_yaml_quote('EasyMSA 多序列比对与质量控制')}",
        f"display_name_en: {_yaml_quote('EasyMSA Multiple Sequence Alignment')}",
        f"description: {_yaml_quote(description)}",
        f"description_zh: {_yaml_quote(description_zh)}",
        f"description_en: {_yaml_quote(description_en)}",
        f"version: {_yaml_quote(version)}",
        f"author: {_yaml_quote('EasyMSA Team')}",
        "license: MIT",
        f"homepage: {_yaml_quote('https://easymsa.cn/')}",
        "examples_zh:",
        *(f"  - {_yaml_quote(item)}" for item in examples_zh),
        "examples_en:",
        *(f"  - {_yaml_quote(item)}" for item in examples_en),
        "metadata:",
        f"  version: {_yaml_quote(version)}",
        f"  author: {_yaml_quote('EasyMSA Team')}",
        f"  homepage: {_yaml_quote('https://easymsa.cn/')}",
        '  edam-topic: "topic_0182"',
        '  edam-operation: "operation_0492"',
        '  edam-input-format: "format_1929"',
        '  edam-output-format: "format_1929"',
        "---",
        "",
    ]
    return "\n".join(frontmatter) + body.replace("\r\n", "\n")


def _png_chunk(tag: bytes, payload: bytes) -> bytes:
    crc = zlib.crc32(tag + payload) & 0xFFFFFFFF
    return struct.pack(">I", len(payload)) + tag + payload + struct.pack(">I", crc)


def _rounded_rect_sdf(
    px: float, py: float, x: float, y: float, w: float, h: float, r: float
) -> float:
    cx = x + w * 0.5
    cy = y + h * 0.5
    qx = abs(px - cx) - (w * 0.5 - r)
    qy = abs(py - cy) - (h * 0.5 - r)
    ox = max(qx, 0.0)
    oy = max(qy, 0.0)
    outside = (ox * ox + oy * oy) ** 0.5
    inside = min(max(qx, qy), 0.0)
    return outside + inside - r


def _segment_sdf(px: float, py: float, x1: float, y: float, x2: float, half_w: float) -> float:
    clamped_x = min(max(px, x1), x2)
    dx = px - clamped_x
    dy = py - y
    return (dx * dx + dy * dy) ** 0.5 - half_w


def _sample_logo_svg(ux: float, uy: float) -> tuple[int, int, int, int]:
    """Evaluate exact vector geometry of assets/logo.svg in 128x128 user coordinates."""
    bg_dist = _rounded_rect_sdf(ux, uy, 14.0, 14.0, 100.0, 100.0, 22.0)
    if bg_dist > 2.0:
        return (0, 0, 0, 0)

    # Blocks: (x, y, w, h, r, rgb)
    blocks = (
        (28.0, 32.0, 20.0, 12.0, 4.0, (0x38, 0xBD, 0xF8)),
        (54.0, 32.0, 14.0, 12.0, 4.0, (0x34, 0xD3, 0x99)),
        (74.0, 32.0, 26.0, 12.0, 4.0, (0x81, 0x8C, 0xF8)),
        (28.0, 52.0, 20.0, 12.0, 4.0, (0x38, 0xBD, 0xF8)),
        (74.0, 52.0, 26.0, 12.0, 4.0, (0x81, 0x8C, 0xF8)),
        (28.0, 72.0, 20.0, 12.0, 4.0, (0x38, 0xBD, 0xF8)),
        (54.0, 72.0, 14.0, 12.0, 4.0, (0x34, 0xD3, 0x99)),
        (74.0, 72.0, 26.0, 12.0, 4.0, (0xF5, 0x9E, 0x0B)),
    )
    for bx, by, bw, bh, br, color in blocks:
        if _rounded_rect_sdf(ux, uy, bx, by, bw, bh, br) <= 0.0:
            return (*color, 255)

    # Gap connector line x1=54 y1=58 x2=68 y2=58 stroke=#94A3B8 width=4 round cap
    if _segment_sdf(ux, uy, 54.0, 58.0, 68.0, 2.0) <= 0.0:
        return (0x94, 0xA3, 0xB8, 255)

    # Dashed track M28 96 H100, dasharray="8 6", round cap, width=4, stroke=#38BDF8
    if 93.5 <= uy <= 98.5 and 25.5 <= ux <= 102.5:
        start = 28.0
        while start < 100.0:
            end = min(start + 8.0, 100.0)
            if _segment_sdf(ux, uy, start, 96.0, end, 2.0) <= 0.0:
                return (0x38, 0xBD, 0xF8, 255)
            start += 14.0

    # Outer border stroke-width=4 centered on bg_dist == 0 -> [-2.0, +2.0]
    if abs(bg_dist) <= 2.0:
        return (0x38, 0xBD, 0xF8, 255)

    return (0x0F, 0x17, 0x2A, 255)


def render_logo_png(size: int = 512) -> bytes:
    """Render assets/logo.svg as an anti-aliased RGBA PNG without external image libraries."""
    scale = 128.0 / size
    offsets = (0.25, 0.75)
    rows = bytearray()
    for py in range(size):
        rows.append(0)  # PNG filter type 0 (None)
        for px in range(size):
            r_acc = g_acc = b_acc = a_acc = 0
            for oy in offsets:
                uy = (py + oy) * scale
                for ox in offsets:
                    ux = (px + ox) * scale
                    r, g, b, a = _sample_logo_svg(ux, uy)
                    r_acc += r * a
                    g_acc += g * a
                    b_acc += b * a
                    a_acc += a
            if a_acc == 0:
                rows.extend((0, 0, 0, 0))
            else:
                alpha = (a_acc + 2) // 4
                rows.extend(
                    (
                        min(255, (r_acc + a_acc // 2) // a_acc),
                        min(255, (g_acc + a_acc // 2) // a_acc),
                        min(255, (b_acc + a_acc // 2) // a_acc),
                        alpha,
                    )
                )

    ihdr = struct.pack(">IIBBBBB", size, size, 8, 6, 0, 0, 0)
    compressed = zlib.compress(bytes(rows), level=9)
    return (
        b"\x89PNG\r\n\x1a\n"
        + _png_chunk(b"IHDR", ihdr)
        + _png_chunk(b"IDAT", compressed)
        + _png_chunk(b"IEND", b"")
    )


def _write_entry(
    zf: zipfile.ZipFile, arcname: str, payload: bytes, executable: bool = False
) -> None:
    info = zipfile.ZipInfo(filename=arcname, date_time=(2026, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_DEFLATED
    mode = 0o100755 if executable else 0o100644
    info.external_attr = mode << 16
    zf.writestr(info, payload)


def build_bundle(out_dir: Path, refresh_repo_icon: bool = True) -> dict[str, str]:
    version = _read_version()
    out_dir.mkdir(parents=True, exist_ok=True)
    png_bytes = render_logo_png(512)
    if refresh_repo_icon:
        ICON_ASSET.parent.mkdir(parents=True, exist_ok=True)
        ICON_ASSET.write_bytes(png_bytes)

    icon_out = out_dir / "easymsa-icon-512.png"
    icon_out.write_bytes(png_bytes)

    canonical_skill = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    workbuddy_skill = build_workbuddy_skill_markdown(canonical_skill, version).encode("utf-8")

    latest_zip = out_dir / "multiple-sequence-alignment-workbuddy.zip"
    versioned_zip = out_dir / f"multiple-sequence-alignment-workbuddy-v{version}.zip"

    for target in (latest_zip, versioned_zip):
        with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            _write_entry(zf, "multiple-sequence-alignment/SKILL.md", workbuddy_skill)
            for rel in BUNDLE_FILES:
                src = SKILL_DIR / rel
                raw = src.read_text(encoding="utf-8").replace("\r\n", "\n").encode("utf-8")
                _write_entry(
                    zf,
                    f"multiple-sequence-alignment/{rel}",
                    raw,
                    executable=rel.endswith(".py"),
                )

    return {
        "version": version,
        "zip_path": str(latest_zip),
        "versioned_zip_path": str(versioned_zip),
        "icon_path": str(icon_out),
        "repo_icon_path": str(ICON_ASSET),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build Tencent WorkBuddy skill ZIP bundle and 512x512 icon"
    )
    parser.add_argument(
        "-o",
        "--out-dir",
        type=Path,
        default=ROOT / "dist",
        help="Directory to write WorkBuddy ZIP bundles and 512x512 PNG icon (default: dist/)",
    )
    parser.add_argument(
        "--no-repo-icon",
        action="store_true",
        help="Do not overwrite assets/logo-512.png in the repository",
    )
    args = parser.parse_args()
    result = build_bundle(args.out_dir, refresh_repo_icon=not args.no_repo_icon)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
