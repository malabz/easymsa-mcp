import base64
import hashlib
import json
import os
import re
import runpy
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

import anyio
import httpx
import pytest
import yaml
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

from easymsa_mcp import __version__, cli, qc_router, server
from easymsa_mcp.config import configure_backend_preference
from easymsa_mcp.fasta_stream import read_fasta

ROOT = Path(__file__).resolve().parents[1]
SKILL = ROOT / "skills" / "multiple-sequence-alignment"
SCRIPT = SKILL / "scripts" / "fasta_qc.py"
EXPECTED = {
    "configure_backend_preference",
    "inspect_fasta",
    "prepare_fasta",
    "run_msa",
    "get_msa_job",
    "refine_alignment",
    "summarize_alignment",
    "extract_subalignment",
}


async def test_registered_schemas():
    listed = await server.mcp.list_tools()
    assert {tool.name for tool in listed} == EXPECTED
    for tool in listed:
        inputs = getattr(tool, "input_schema", None) or tool.inputSchema
        outputs = getattr(tool, "output_schema", None) or tool.outputSchema
        assert inputs["type"] == outputs["type"] == "object" and tool.description
        if tool.name == "prepare_fasta":
            assert set(inputs["required"]) == {"input_path", "output_path"}
            assert inputs["properties"]["strip_terminal_stops"]["default"] is True
            assert inputs["properties"]["strip_gaps"]["default"] is False
        if tool.name == "run_msa":
            assert "algorithm_params" in inputs["properties"]
            assert {"halign4", "halign5"} <= set(inputs["properties"]["method"]["enum"])
            assert not {"gpu", "gpu_device"} & inputs["properties"].keys()
        if tool.name in {"run_msa", "refine_alignment"}:
            assert inputs["properties"]["backend"]["enum"] == ["auto", "easymsa_cloud", "local"]
            assert not inputs["properties"]["save_preference_and_run"]["default"]
            assert set(inputs["required"]) == {"input_path", "output_dir"}


async def test_real_stdio_handshake(tmp_path, fasta):
    params = StdioServerParameters(
        command=sys.executable, args=["-m", "easymsa_mcp.cli"], env=dict(os.environ)
    )
    with anyio.fail_after(35):
        async with stdio_client(params) as streams, ClientSession(*streams) as session:
            await session.initialize()
            assert {t.name for t in (await session.list_tools()).tools} == EXPECTED
            response = await session.call_tool(
                "prepare_fasta",
                {"input_path": fasta("MFE*"), "output_path": str(tmp_path / "clean.faa")},
            )
            prepared = getattr(response, "structured_content", None) or response.structuredContent
            assert prepared["terminal_stops_stripped"] == 1
            assert next(read_fasta(prepared["output_path"])).sequence == "MFE"
            response = await session.call_tool(
                "run_msa", {"input_path": "absent", "output_dir": str(tmp_path)}
            )
            data = getattr(response, "structured_content", None) or response.structuredContent
            assert data["status"] == "preference_required"
            response = await session.call_tool(
                "configure_backend_preference", {"default_backend": "local"}
            )
            assert json.loads(response.content[0].text)["configured"]
    assert configure_backend_preference()["default_backend"] == "local"


@pytest.mark.parametrize(
    "argv",
    [
        [],
        ["serve"],
        ["--transport", "stdio"],
        ["serve", "--transport", "streamable-http", "--host", "127.0.0.1", "--port", "8765"],
        ["--transport", "streamable-http", "--port", "8765"],
    ],
)
def test_serve_transports(monkeypatch, argv):
    calls = []

    def run(self, transport, **kwargs):
        if transport == "streamable-http":
            settings = getattr(self, "settings", None)
            if not server.SDK_V2:
                assert not kwargs
                assert settings.port == 8765
            assert kwargs.get("port", getattr(settings, "port", None)) == 8765
            assert kwargs.get("host", getattr(settings, "host", None)) == "127.0.0.1"
        calls.append(transport)

    monkeypatch.setattr(server.MCPServer, "run", run)
    assert cli.main(argv) == 0
    assert calls == ["streamable-http" if "streamable-http" in argv else "stdio"]


async def test_streamable_http_initialize():
    app = server.create_server().streamable_http_app()
    async with (
        app.router.lifespan_context(app),
        httpx.AsyncClient(
            transport=httpx.ASGITransport(app=app),
            base_url="http://127.0.0.1:8000",
        ) as client,
    ):
        response = await client.post(
            "/mcp",
            headers={"accept": "application/json, text/event-stream"},
            json={
                "jsonrpc": "2.0",
                "method": "initialize",
                "id": 1,
                "params": {
                    "protocolVersion": "2025-06-18",
                    "capabilities": {},
                    "clientInfo": {"name": "test", "version": "1"},
                },
            },
        )
        assert response.status_code == 200, response.text
        assert "serverInfo" in response.text and "easymsa" in response.text


def test_cli_all_commands(capsys, tmp_path, fasta, binary):
    def run(*args, code=0):
        assert cli.main([*args, "--json"]) == code
        return json.loads(capsys.readouterr().out)

    path = fasta("ACGT", "ACG-")
    binary("supermuscle")
    binary("realign_n")
    assert run("inspect", "--demo")["n"] == 12
    assert run("inspect", path)["has_gaps"]
    prepared = run("prepare", path, "-o", str(tmp_path / "clean.fa"), "--strip-gaps")
    assert prepared["status"] == "completed" and prepared["gaps_stripped"] == 1
    assert run("align", path, "-o", str(tmp_path), code=2)["status"] == "preference_required"
    assert run("config", "--default-backend", "local")["configured"]
    assert run("align", "--input", path, "-o", str(tmp_path / "run"))["status"] == "completed"
    assert run("refine", path, "-o", str(tmp_path / "refine"))["status"] == "completed"
    assert run("status", "-o", str(tmp_path), "--wait-seconds", "0", code=1)["status"] == "error"
    assert run("summarize", path)["alignment_length"] == 4
    assert (
        run("slice", path, "--output", str(tmp_path / "out.fa"), "--start-col", "2")[
            "alignment_length"
        ]
        == 3
    )
    assert not run("config", "--reset")["configured"]


@pytest.mark.parametrize(
    "flags",
    [
        ["--auto-reverse-complement"],
        ["--reverse-complement-ids", "auto"],
        ["--reverse-complement-ids", "row2", "row3"],
    ],
)
def test_prepare_cli_strands(capsys, tmp_path, fasta, flags):
    forward = "ACGTTACGTGCCATGACTCCTTAGTCTGATT"
    reverse = "AATCAGACTAAGGAGTCATGGCACGTAACGT"
    target = tmp_path / "clean.fa"
    source = fasta(forward, reverse, reverse)
    assert cli.main(["prepare", source, "-o", str(target), *flags, "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["reverse_complemented_ids"] == ["row2", "row3"]
    assert [r.sequence for r in read_fasta(target)] == [forward] * 3


def test_prepare_cli_overrides(capsys, tmp_path):
    source, target = tmp_path / "test.faa", tmp_path / "copy.faa"
    source.write_text(">x\nM*E*\n>x\n--\n")
    mapping = tmp_path / "map.json"
    args = ["prepare", str(source), "-o", str(target), "--json"]
    assert cli.main(args) == 1
    assert "Internal stop" in json.loads(capsys.readouterr().out)["message"]
    assert (
        cli.main(
            [
                *args,
                "--no-strip-terminal-stops",
                "--allow-internal-stops",
                "--no-deduplicate-ids",
                "--no-drop-empty",
                "--id-map-path",
                str(mapping),
            ]
        )
        == 0
    )
    assert json.loads(capsys.readouterr().out)["id_map_path"] == str(mapping)
    assert list(read_fasta(target)) == list(read_fasta(source))


def test_align_cli_gpu_merge(tmp_path, binary, fasta, capsys):
    configure_backend_preference("local")
    binary("supermuscle")
    args = [
        "align",
        fasta("MFE", "MFG"),
        "-o",
        str(tmp_path / "gpu"),
        "--method",
        "supermuscle",
        "--gpu",
        "--gpu-device",
        "0",
        "--algorithm-params",
        '{"mode":"super5","thread":2}',
        "--json",
    ]
    assert cli.main(args) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["threads"] == 2 and data["command"][2] == "-super5"
    assert data["command"][-3:] == ["-gpu", "-gpu-device", "0"]


def test_cli_prompts_only_once(tmp_path, monkeypatch, binary, fasta):
    binary("supermuscle")
    answers = iter(["local"])
    monkeypatch.setattr(sys.stdin, "isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda question: next(answers))
    path = fasta("ACG", "ACA")
    for folder in ("first", "next"):
        assert cli.main(["align", path, "-o", str(tmp_path / folder)]) == 0
    assert configure_backend_preference()["default_backend"] == "local"


def test_portable_no_site_packages_and_shared_preference(fasta):
    def run(*args):
        proc = subprocess.run(
            [sys.executable, "-I", "-S", str(SCRIPT), *args, "--json"],
            capture_output=True,
            check=True,
            text=True,
            timeout=20,
        )
        return json.loads(proc.stdout)

    demo = run("--demo")
    assert demo["n"] == 12 and demo["alphabet"] == "dna" and not demo["is_aligned_length_uniform"]
    assert demo["selector_decision"]["selection_route"] == "out_of_domain_fallback"
    assert demo["recommended_method"] == "minipoa"
    strands = run(
        "--input", fasta("ACGTTACGTGCCATGACTCCTTAGTCTGATT", "AATCAGACTAAGGAGTCATGGCACGTAACGT")
    )
    assert strands["reverse_complement_ids"] == ["row2"] and strands["kmer_similarity"] == 1
    assert not run("--show-preference")["configured"]
    assert run("--set-default-backend", "local") == configure_backend_preference()
    assert run("--input", fasta("MEFK", "MEFR"))["alphabet"] == "protein"
    configure_backend_preference("easymsa_cloud")
    assert run("--show-preference")["default_backend"] == "easymsa_cloud"
    subprocess.run([sys.executable, "tools/sync_skill.py", "--check"], cwd=ROOT, check=True)


def test_portable_embedded_tree_without_assets(tmp_path, fasta):
    raw = (ROOT / "src/easymsa_mcp/assets/decision_tree.json").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "4ca3abb7d3e7146fc5ca8acc2a57f56ca577dc0fbc5ac6dba18a9136f9d5d5aa"
    )
    assert json.loads(raw)["max_depth"] == 12 and raw.count(b'"leaf_id"') == 115
    copied = tmp_path / "standalone" / SCRIPT.name
    copied.parent.mkdir()
    shutil.copyfile(SCRIPT, copied)
    portable = runpy.run_path(str(copied))
    for encoded in (qc_router._DECISION_TREE_Z85, portable["_DECISION_TREE_Z85"]):
        assert zlib.decompress(base64.b85decode(encoded)) == raw
    assert portable["_decision_tree"]() == qc_router._decision_tree() == json.loads(raw)
    source = fasta(*("ACGU" * 40 + "C" * i for i in range(20)))
    output = subprocess.check_output(
        [sys.executable, "-I", "-S", str(copied), "--input", source, "--json"],
        cwd=copied.parent,
        timeout=20,
    )
    result = json.loads(output)
    assert result["selector_decision"]["selection_route"] == "decision_tree"
    assert result == qc_router.inspect_fasta(source)
    assert list(copied.parent.iterdir()) == [copied]


def test_installed_cli_demo():
    proc = subprocess.run(
        [sys.executable, "-m", "easymsa_mcp.cli", "inspect", "--demo", "--json"],
        capture_output=True,
        check=True,
        text=True,
        timeout=20,
    )
    assert json.loads(proc.stdout)["sequence_count"] == 12


def test_skill_frontmatter_and_links():
    skill = (SKILL / "SKILL.md").read_text(encoding="utf-8")
    assert 155 < len(skill.splitlines()) < 190
    assert all(name in skill for name in EXPECTED)
    _, header, body = skill.split("---", 2)
    info = yaml.safe_load(header)
    assert info["name"] == SKILL.name and info["license"] == "MIT"
    assert info["description"].startswith("Use when") and re.search(
        r"[\u4e00-\u9fff]", info["description"]
    )
    meta = info["metadata"]
    assert meta["edam-topic"] == "topic_0182" and meta["edam-operation"] == "operation_0492"
    assert meta["edam-input-format"] == meta["edam-output-format"] == "format_1929"
    assert meta["homepage"] and meta["version"] == __version__ and meta["author"]
    links = set(re.findall(r"\]\((\./[^)]+)\)", body))
    assert {
        "./scripts/fasta_qc.py",
        "./references/algorithm-selection.md",
        "./references/easymsa-cloud-protocol.md",
        "./references/troubleshooting.md",
    } <= links
    for link in links:
        assert (SKILL / link.split("#")[0]).is_file()
    assert (SKILL / "usage-guide.md").is_file()


@pytest.mark.parametrize(
    "manifest", ["plugin.json", ".claude-plugin/plugin.json", "mcp_config.json", "server.json"]
)
def test_manifests(manifest):
    data = json.loads((ROOT / manifest).read_text(encoding="utf-8"))
    if "mcpServers" in data:
        assert data["mcpServers"]["easymsa"]["command"] == "uvx"
    if manifest != "mcp_config.json":
        assert data["name"] and data["version"] == __version__
        assert re.fullmatch(r"\d+\.\d+\.\d+", __version__)
    if manifest == "server.json":
        assert data["name"] == "io.github.malabz/easymsa-mcp"
        assert all(package["version"] == __version__ for package in data["packages"])
        assert any(
            remote["type"] == "streamable-http" and remote["url"] == "https://api.easymsa.cn/mcp"
            for remote in data["remotes"]
        )
    if manifest == ".claude-plugin/plugin.json":
        assert {"supermuscle", "minipoa", "fmalign2", "realign-n"} <= set(data["keywords"])


def test_release_prep_and_workbuddy_bundle(tmp_path):
    check = subprocess.run(
        [sys.executable, "tools/prepare_release.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        check=True,
        text=True,
        timeout=20,
    )
    assert json.loads(check.stdout)["version"] == __version__

    out_dir = tmp_path / "wb"
    bundle = subprocess.run(
        [
            sys.executable,
            "tools/build_workbuddy_bundle.py",
            "--no-repo-icon",
            "--out-dir",
            str(out_dir),
        ],
        cwd=ROOT,
        capture_output=True,
        check=True,
        text=True,
        timeout=30,
    )
    info = json.loads(bundle.stdout)
    icon_bytes = Path(info["icon_path"]).read_bytes()
    assert icon_bytes[:8] == b"\x89PNG\r\n\x1a\n"
    assert int.from_bytes(icon_bytes[16:20], "big") == 512
    assert int.from_bytes(icon_bytes[20:24], "big") == 512

    import zipfile

    with zipfile.ZipFile(info["zip_path"]) as zf:
        names = zf.namelist()
        assert "multiple-sequence-alignment/SKILL.md" in names
        assert "multiple-sequence-alignment/scripts/fasta_qc.py" in names
        assert all(name.startswith("multiple-sequence-alignment/") for name in names)
        assert not any("__pycache__" in name or ".DS_Store" in name for name in names)
        wb_skill = zf.read("multiple-sequence-alignment/SKILL.md").decode("utf-8")
        _, header, _ = wb_skill.split("---", 2)
        meta = yaml.safe_load(header)
        assert meta["name"] == "multiple-sequence-alignment"
        assert meta["version"] == __version__
        assert meta["display_name"] == "EasyMSA" and meta["display_name_en"] == "EasyMSA"
        assert meta["description_zh"] and meta["examples_zh"]

    for key, expected_source, expected_type in (
        ("connector_cloud_zip_path", "easymsa", "streamableHttp"),
        ("connector_local_zip_path", "easymsa-local", "stdio"),
    ):
        with zipfile.ZipFile(info[key]) as zf:
            names = set(zf.namelist())
            assert {
                "connector-meta.json",
                "mcp.json",
                "icon.svg",
                "skills/multiple-sequence-alignment/SKILL.md",
                "skills/multiple-sequence-alignment/scripts/fasta_qc.py",
            } <= names
            c_meta = json.loads(zf.read("connector-meta.json").decode("utf-8"))
            c_mcp = json.loads(zf.read("mcp.json").decode("utf-8"))
            assert c_meta["source"] == expected_source
            assert c_meta["type"] == "mcp" and "auth_mode" not in c_meta
            assert c_meta["version"] == __version__
            assert 20 <= len(c_meta["description_zh"]) <= 100
            assert 20 <= len(c_meta["description_en"]) <= 100
            assert len(c_meta["examples_zh"]) == 3 and len(c_meta["examples_en"]) == 3
            servers = c_mcp["mcpServers"]
            assert list(servers.keys()) == [expected_source]
            assert servers[expected_source]["type"] == expected_type
