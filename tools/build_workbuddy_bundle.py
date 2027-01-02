"""Build Tencent WorkBuddy skill ZIP bundle and 512x512 PNG icon from canonical skill files."""

from __future__ import annotations

import argparse
import json
import struct
import xml.etree.ElementTree as ET
import zipfile
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKILL_DIR = ROOT / "skills" / "multiple-sequence-alignment"
SVG_ASSET = ROOT / "assets" / "logo.svg"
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


def _parse_hex_rgb(value: str) -> tuple[int, int, int]:
    cleaned = value.strip().lstrip("#")
    if len(cleaned) == 3:
        cleaned = "".join(ch * 2 for ch in cleaned)
    return (int(cleaned[0:2], 16), int(cleaned[2:4], 16), int(cleaned[4:6], 16))


def _load_svg_rects(
    svg_path: Path,
) -> tuple[float, float, list[tuple[float, float, float, float, float, tuple[int, int, int]]]]:
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    vb_parts = [float(part) for part in root.attrib.get("viewBox", "0 0 200 200").split()]
    vb_w, vb_h = vb_parts[2], vb_parts[3]
    default_fill = _parse_hex_rgb(root.attrib.get("fill", "#0f766e"))
    rects: list[tuple[float, float, float, float, float, tuple[int, int, int]]] = []
    for elem in root.iter():
        if elem.tag.endswith("rect"):
            fill_attr = elem.attrib.get("fill")
            rgb = _parse_hex_rgb(fill_attr) if fill_attr else default_fill
            rects.append(
                (
                    float(elem.attrib["x"]),
                    float(elem.attrib["y"]),
                    float(elem.attrib["width"]),
                    float(elem.attrib["height"]),
                    float(elem.attrib.get("rx", "0")),
                    rgb,
                )
            )
    return vb_w, vb_h, rects


def _rounded_rect_contains(
    px: float, py: float, x: float, y: float, w: float, h: float, r: float
) -> bool:
    if px < x or px > x + w or py < y or py > y + h:
        return False
    if r <= 0.0:
        return True
    cx = x + w * 0.5
    cy = y + h * 0.5
    qx = abs(px - cx) - (w * 0.5 - r)
    qy = abs(py - cy) - (h * 0.5 - r)
    if qx <= 0.0 or qy <= 0.0:
        return True
    return qx * qx + qy * qy <= r * r


def render_logo_png(size: int = 512, svg_path: Path = SVG_ASSET) -> bytes:
    """Render assets/logo.svg (official EasyMSA website icon) as an anti-aliased RGBA PNG."""
    vb_w, vb_h, rects = _load_svg_rects(svg_path)
    sx = vb_w / size
    sy = vb_h / size
    offsets = (0.125, 0.375, 0.625, 0.875)
    n_samples = len(offsets) * len(offsets)
    rows = bytearray()
    for py in range(size):
        rows.append(0)  # PNG filter type 0 (None)
        uy_min = py * sy
        uy_max = (py + 1) * sy
        active_y = [rect for rect in rects if rect[1] <= uy_max and rect[1] + rect[3] >= uy_min]
        if not active_y:
            rows.extend(b"\x00" * (size * 4))
            continue
        for px in range(size):
            ux_min = px * sx
            ux_max = (px + 1) * sx
            active = [
                rect for rect in active_y if rect[0] <= ux_max and rect[0] + rect[2] >= ux_min
            ]
            if not active:
                rows.extend((0, 0, 0, 0))
                continue
            r_acc = g_acc = b_acc = hits = 0
            for oy in offsets:
                uy = (py + oy) * sy
                for ox in offsets:
                    ux = (px + ox) * sx
                    for bx, by, bw, bh, br, rgb in reversed(active):
                        if _rounded_rect_contains(ux, uy, bx, by, bw, bh, br):
                            r_acc += rgb[0]
                            g_acc += rgb[1]
                            b_acc += rgb[2]
                            hits += 1
                            break
            if hits == 0:
                rows.extend((0, 0, 0, 0))
            else:
                alpha = (hits * 255 + n_samples // 2) // n_samples
                rows.extend(
                    (
                        (r_acc + hits // 2) // hits,
                        (g_acc + hits // 2) // hits,
                        (b_acc + hits // 2) // hits,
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


def _write_skill_tree(zf: zipfile.ZipFile, prefix: str, workbuddy_skill: bytes) -> None:
    _write_entry(zf, f"{prefix}/SKILL.md", workbuddy_skill)
    for rel in BUNDLE_FILES:
        src = SKILL_DIR / rel
        raw = src.read_text(encoding="utf-8").replace("\r\n", "\n").encode("utf-8")
        _write_entry(zf, f"{prefix}/{rel}", raw, executable=rel.endswith(".py"))


def _build_connector_meta(version: str, *, mode: str) -> dict[str, object]:
    if mode == "cloud":
        return {
            "name": "EasyMSA",
            "name_zh": "EasyMSA 多序列比对",
            "name_en": "EasyMSA",
            "description": (
                "Scalable DNA, RNA, and protein MSA with CART routing, "
                "ReAlign-N refinement, and viewer links."
            ),
            "description_zh": (
                "支持大规模核酸与蛋白质多序列比对（MSA）、CART 决策树自动选型、"
                "ReAlign-N 精修与十亿格矩阵在线交互可视化。"
            ),
            "description_en": (
                "Scalable DNA, RNA, and protein MSA with CART routing, "
                "ReAlign-N refinement, and viewer links."
            ),
            "source": "easymsa",
            "type": "mcp",
            "version": version,
            "minWorkbuddyVersion": "4.24.0",
            "examples_zh": [
                "使用 EasyMSA 对这些病毒基因组 DNA 序列自动选型比对，并返回在线交互视图链接",
                "使用 SuperMUSCLE 对这组蛋白质 FASTA 序列进行多序列比对",
                "使用 ReAlign-N 对已有比对结果进行精修，并预览指定区间",
            ],
            "examples_en": [
                "Align these viral DNA FASTA sequences with EasyMSA auto-routing and return the viewer link",
                "Align these protein FASTA sequences using SuperMUSCLE via EasyMSA",
                "Refine this aligned FASTA with ReAlign-N and preview a target coordinate window",
            ],
        }
    return {
        "name": "EasyMSA Local",
        "name_zh": "EasyMSA 科研本地版",
        "name_en": "EasyMSA Local",
        "description": (
            "Hybrid local and cloud MSA for large local FASTA files, "
            "in-house aligners, QC, and slicing."
        ),
        "description_zh": (
            "面向科研工作区的本地+云端多序列比对 MCP：直读本地大 FASTA、"
            "调用自研高速引擎，兼顾数据隐私与海量计算。"
        ),
        "description_en": (
            "Hybrid local and cloud MSA for large local FASTA files, "
            "in-house aligners, QC, and slicing."
        ),
        "source": "easymsa-local",
        "type": "mcp",
        "version": version,
        "minWorkbuddyVersion": "4.24.0",
        "examples_zh": [
            "检查本地 FASTA 序列文件并用 CART 决策树自动推荐最合适的多序列比对算法",
            "将本地大规模病毒基因组序列自动压缩提交到 EasyMSA 云端，并下载结果与可视化链接",
            "使用本地隐私模式运行 SuperMUSCLE 或 HAlign-5，输出保守性统计与参考坐标切片",
        ],
        "examples_en": [
            "Inspect my local FASTA file and recommend the best aligner with the CART decision tree",
            "Submit a large local viral FASTA cohort to EasyMSA cloud and download aligned results",
            "Run SuperMUSCLE or HAlign-5 locally in private mode with conservation QC and slicing",
        ],
    }


def _build_connector_mcp(mode: str) -> dict[str, object]:
    if mode == "cloud":
        return {
            "mcpServers": {
                "easymsa": {
                    "type": "streamableHttp",
                    "url": "https://api.easymsa.cn/mcp",
                    "timeout": 30000,
                }
            }
        }
    return {
        "mcpServers": {
            "easymsa-local": {
                "type": "stdio",
                "command": "uvx",
                "args": ["easymsa-mcp"],
            }
        }
    }


def _write_connector_zip(
    target: Path,
    meta: dict[str, object],
    mcp_config: dict[str, object],
    icon_svg: bytes,
    workbuddy_skill: bytes,
) -> None:
    meta_bytes = (json.dumps(meta, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    mcp_bytes = (json.dumps(mcp_config, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        _write_entry(zf, "connector-meta.json", meta_bytes)
        _write_entry(zf, "mcp.json", mcp_bytes)
        _write_entry(zf, "icon.svg", icon_svg)
        _write_skill_tree(zf, "skills/multiple-sequence-alignment", workbuddy_skill)


def build_bundle(out_dir: Path, refresh_repo_icon: bool = True) -> dict[str, str]:
    version = _read_version()
    out_dir.mkdir(parents=True, exist_ok=True)
    png_bytes = render_logo_png(512)
    if refresh_repo_icon:
        ICON_ASSET.parent.mkdir(parents=True, exist_ok=True)
        ICON_ASSET.write_bytes(png_bytes)

    icon_out = out_dir / "easymsa-icon-512.png"
    icon_out.write_bytes(png_bytes)
    icon_svg = SVG_ASSET.read_text(encoding="utf-8").replace("\r\n", "\n").encode("utf-8")

    canonical_skill = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    workbuddy_skill = build_workbuddy_skill_markdown(canonical_skill, version).encode("utf-8")

    latest_zip = out_dir / "multiple-sequence-alignment-workbuddy.zip"
    versioned_zip = out_dir / f"multiple-sequence-alignment-workbuddy-v{version}.zip"
    for target in (latest_zip, versioned_zip):
        with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            _write_skill_tree(zf, "multiple-sequence-alignment", workbuddy_skill)

    cloud_zip = out_dir / "easymsa-workbuddy-connector-cloud.zip"
    cloud_versioned_zip = out_dir / f"easymsa-workbuddy-connector-cloud-v{version}.zip"
    cloud_meta = _build_connector_meta(version, mode="cloud")
    cloud_mcp = _build_connector_mcp("cloud")
    for target in (cloud_zip, cloud_versioned_zip):
        _write_connector_zip(target, cloud_meta, cloud_mcp, icon_svg, workbuddy_skill)

    local_zip = out_dir / "easymsa-workbuddy-connector-local.zip"
    local_versioned_zip = out_dir / f"easymsa-workbuddy-connector-local-v{version}.zip"
    local_meta = _build_connector_meta(version, mode="local")
    local_mcp = _build_connector_mcp("local")
    for target in (local_zip, local_versioned_zip):
        _write_connector_zip(target, local_meta, local_mcp, icon_svg, workbuddy_skill)

    return {
        "version": version,
        "zip_path": str(latest_zip),
        "versioned_zip_path": str(versioned_zip),
        "connector_cloud_zip_path": str(cloud_zip),
        "connector_cloud_versioned_zip_path": str(cloud_versioned_zip),
        "connector_local_zip_path": str(local_zip),
        "connector_local_versioned_zip_path": str(local_versioned_zip),
        "icon_path": str(icon_out),
        "repo_icon_path": str(ICON_ASSET),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build Tencent WorkBuddy/Arscal Skill & Connector ZIP bundles and 512x512 icon"
    )
    parser.add_argument(
        "-o",
        "--out-dir",
        type=Path,
        default=ROOT / "dist",
        help="Directory to write WorkBuddy/Arscal ZIP bundles and 512x512 PNG icon (default: dist/)",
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
