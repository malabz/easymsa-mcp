import hashlib
import json
import os
import random
import sys
from pathlib import Path

import pytest

from easymsa_mcp import cli, discovery
from easymsa_mcp.discovery import install_hint, local_priority_order, resolve_auto_method
from easymsa_mcp.fasta_stream import read_fasta
from easymsa_mcp.local_runner import build_command, run_local, select_method
from easymsa_mcp.qc_router import inspect_fasta
from easymsa_mcp.server import configure_backend_preference, refine_alignment, run_msa


@pytest.fixture(autouse=True)
def local():
    configure_backend_preference("local")


@pytest.mark.parametrize(
    "tool,method",
    [
        ("supermuscle", "supermuscle"),
        ("mafft", "mafft"),
        ("muscle", "muscle"),
        ("clustalo", "clustalo"),
        ("halign", "halign5"),
        ("halign", "halign3"),
        ("fmalign2", "fmalign2_mafft"),
        ("minipoa", "minipoa"),
    ],
)
def test_execution_and_bundle(tmp_path, binary, fasta, tool, method):
    exe = binary(tool)
    path = fasta("ACGT", "ACT", name="sp ace & $input.fa")
    result = run_msa(path, str(tmp_path / "out"), method=method, threads=3)
    assert result["status"] == "completed", result
    assert "promotion_notice" not in result
    assert result["backend"] == "local" and result["method"] == method
    assert result["command"][:2] == [sys.executable, str(exe)]
    assert result["stderr"] == "worker log"
    assert result["summary"]["sequence_count"] == 2
    output = Path(result["alignment_path"])
    rows = list(read_fasta(output))
    assert rows[0].header == "row1 description"
    assert rows[1].sequence == "ACT-"
    assert all(
        (output.parent / file).is_file()
        for file in ("alignment_report.json", "report.md", "reproduce.sh")
    )
    report = json.loads(Path(result["report_path"]).read_text(encoding="utf-8"))
    assert report["sha256"]["input"] == hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert report["sha256"]["alignment_path"] == hashlib.sha256(output.read_bytes()).hexdigest()
    assert report["provenance"]["qc"]["alphabet"] == "dna"
    assert report["runtime_seconds"] >= 0
    script = Path(result["reproduce_path"]).read_text()
    assert "easymsa-mcp align" in script and "--backend local" in script and "--threads 3" in script


@pytest.mark.parametrize("tool", ["mafft", "clustalo", "muscle"])
def test_protein_local_only_method_fallback(tmp_path, fasta, binary, tool):
    configure_backend_preference("easymsa_cloud")
    p = fasta("MKWVFE", "MKWVFF")
    missing = run_msa(p, str(tmp_path), method=tool)
    assert missing["code"] == "PROTEIN_LOCAL_REQUIRED" and "SuperMUSCLE" in missing["message"]
    binary(tool)
    assert (
        run_msa(p, str(tmp_path), method=tool, allow_protein_local_fallback=False)["code"]
        == "PROTEIN_LOCAL_REQUIRED"
    )
    result = run_msa(p, str(tmp_path), method=tool)
    assert result["backend"] == "local" and result["method"] == tool
    assert (
        "fallback_reason" in result
        and configure_backend_preference()["default_backend"] == "easymsa_cloud"
    )


def test_local_supermuscle_protein(tmp_path, fasta, binary):
    binary("supermuscle")
    p = fasta("MKWVFE", "MKWVF", name="prot.faa")
    result = run_msa(p, str(tmp_path / "out"), method="auto", threads=4)
    assert result["status"] == "completed" and result["method"] == "supermuscle"
    assert "promotion_notice" not in result
    assert "-align" in result["command"] and "-t" in result["command"] and "-o" in result["command"]


@pytest.mark.parametrize(
    "recommended,protein,priority",
    [
        ("mafft", True, ("supermuscle", "mafft", "muscle", "clustalo")),
        (
            "halign5",
            False,
            ("halign5", "minipoa", "fmalign2_mafft", "supermuscle", "mafft", "muscle", "clustalo"),
        ),
        (
            "fmalign2_mafft",
            False,
            ("fmalign2_mafft", "halign5", "minipoa", "supermuscle", "mafft", "muscle", "clustalo"),
        ),
        (
            "minipoa",
            False,
            ("minipoa", "supermuscle", "halign5", "fmalign2_mafft", "mafft", "muscle", "clustalo"),
        ),
        (
            "mafft",
            False,
            ("mafft", "minipoa", "supermuscle", "halign5", "fmalign2_mafft", "muscle", "clustalo"),
        ),
    ],
)
def test_priority_order_and_missing_executables(recommended, protein, priority):
    assert local_priority_order(recommended, protein) == priority
    tools = dict.fromkeys(discovery.BINARIES, "executable")
    for expected in priority:
        assert resolve_auto_method(recommended, protein, tools) == expected
        assert select_method("auto", recommended, protein, tools) == expected
        tools.pop(discovery.TOOL_KEY.get(expected, expected))
    assert resolve_auto_method(recommended, protein, tools) is None
    with pytest.raises(ValueError, match="conda install -c malab|conda install -c bioconda"):
        select_method("auto", recommended, protein, tools)
    assert local_priority_order(None, False) == local_priority_order("minipoa", False)


@pytest.mark.parametrize(
    "method,key,package",
    [
        ("supermuscle", "supermuscle", "supermuscle"),
        ("halign3", "halign", "-c bioconda halign5"),
        ("halign4", "halign", "-c bioconda halign5"),
        ("halign5", "halign", "-c bioconda halign5"),
        ("fmalign2_mafft", "fmalign2", "-c bioconda fmalign2"),
        ("minipoa", "minipoa", "minipoa"),
        ("realign_n", "realign_n", "-c bioconda realign_n"),
    ],
)
@pytest.mark.parametrize("platform", ["linux", "darwin", "win32"])
def test_install_hint_platform_matrix(method, key, package, platform):
    hint = install_hint(method, platform=platform)
    assert f"'conda install -c malab -c conda-forge {package}'" in hint
    assert f"EASYMSA_{key.upper()}_BIN" in hint
    if key == "supermuscle":
        assert "cross-platform" in hint and "https://github.com/pinglu-zhang/SuperMUSCLE" in hint
    if key == "supermuscle" or platform == "linux":
        assert "Linux only" not in hint and "easymsa_cloud" not in hint
    else:
        assert "Linux only" in hint and "WSL2/Linux" in hint
        assert "backend='easymsa_cloud' (https://easymsa.cn)" in hint
        assert ("conda install -c malab -c conda-forge supermuscle" in hint) == (key != "realign_n")


@pytest.mark.parametrize(
    "sequences,tool,recommended,display",
    [
        (("MFE", "MFK"), "mafft", "supermuscle", "SuperMUSCLE"),
        (("MFE", "MFK"), "muscle", "supermuscle", "SuperMUSCLE"),
        (("MFE", "MFK"), "clustalo", "supermuscle", "SuperMUSCLE"),
        (("ACGU", "ACU"), "mafft", "minipoa", "minipoa"),
    ],
)
def test_local_auto_legacy_notice(tmp_path, binary, fasta, sequences, tool, recommended, display):
    binary(tool)
    source = fasta(*sequences)
    info = inspect_fasta(source)
    assert info["resolved_local_method"] == tool
    assert info["recommended_method"] == recommended
    assert not info["inhouse_tool_available"] and not info["recommended_tool_available"]
    assert "github.com" in info["recommended_source_hint"]
    blocked = run_msa(source, str(tmp_path / "job"))
    assert blocked["status"] == "inhouse_local_unavailable"
    assert blocked["recommended_backend"] == "easymsa_cloud"
    assert blocked["recommended_method"] == recommended
    assert blocked["available_legacy_fallbacks"] == [tool]
    assert "conda install -c malab" in blocked["conda_install_hint"]
    assert "github.com" in blocked["source_build_hint"]
    assert not (tmp_path / "job").exists()
    result = run_msa(source, str(tmp_path / "job"), allow_legacy_local_fallback=True)
    assert result["method"] == tool and result["legacy_fallback_used"] is True
    assert result["inhouse_recommended_method"] == recommended
    notice = result["promotion_notice"]
    assert f"legacy aligner '{tool}'" in notice and f"'{display}'" in notice
    assert "conda install -c malab" in notice and info["recommended_install_hint"] in notice
    saved = json.loads(Path(result["report_path"]).read_text(encoding="utf-8"))
    assert saved["promotion_notice"] == notice and saved["legacy_fallback_used"] is True
    overview, methods = (
        Path(result["markdown_path"]).read_text(encoding="utf-8").split("## Methods summary")
    )
    assert f"- Recommendation — {notice}" in overview
    assert "conda" not in methods and notice not in methods


def test_human_cli_shows_recommendation(tmp_path, binary, fasta, capsys, cloud, monkeypatch):
    binary("mafft")
    prot = fasta("MFE", "MFK")
    assert cli.main(["align", prot, "-o", str(tmp_path / "blocked")]) == 2
    blocked_out = capsys.readouterr().out
    assert "inhouse_local_unavailable" in blocked_out and "--backend easymsa_cloud" in blocked_out
    assert "--allow-legacy-local-fallback" in blocked_out and "github.com" in blocked_out
    assert (
        cli.main(["align", prot, "-o", str(tmp_path / "job"), "--allow-legacy-local-fallback"]) == 0
    )
    output = capsys.readouterr().out
    assert "Promotion notice" in output and "legacy aligner 'mafft'" in output
    assert "conda install -c malab -c conda-forge supermuscle" in output

    # Interactive TTY re-ask: user picks 1 (easymsa_cloud) when local lacks malab tools
    import httpx

    cloud(lambda req: httpx.Response(202, json={"jobId": "cloud-1", "token": "tok-1"}))
    monkeypatch.setattr(sys.stdin, "isatty", lambda: True)
    answers = iter(["1"])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    assert cli.main(["align", prot, "-o", str(tmp_path / "cloud_run"), "--no-wait"]) == 0
    capsys.readouterr()
    assert (tmp_path / "cloud_run" / "easymsa_job.json").is_file()
    assert configure_backend_preference()["default_backend"] == "local"

    # refine_alignment without local realign_n also pauses to offer easymsa_cloud / source build
    ref_gate = refine_alignment(fasta("ACGT", "ACG-"), str(tmp_path / "ref_gate"))
    assert ref_gate["status"] == "inhouse_local_unavailable"
    assert ref_gate["recommended_method"] == "realign_n"
    assert "https://github.com/malabz/ReAlign-N" in ref_gate["source_build_hint"]


@pytest.mark.parametrize("tool", ["supermuscle", "minipoa"])
@pytest.mark.parametrize("size", [2, 10000])
def test_inhouse_precedes_mafft_for_nucleotides(tmp_path, binary, fasta, size, tool):
    binary("mafft")
    binary(tool)
    source = fasta(*(["ACGT"] * size))
    result = run_msa(source, str(tmp_path / "job"))
    assert result["method"] == tool
    qc = json.loads(Path(result["report_path"]).read_text(encoding="utf-8"))["provenance"]["qc"]
    assert qc["inhouse_tool_available"] and qc["resolved_local_method"] == tool
    expected = "halign5" if size == 10000 else "minipoa"
    assert qc["recommended_method"] == expected
    assert qc["recommended_tool_available"] is (tool == expected)
    if tool == "supermuscle":
        assert result["legacy_fallback_used"] is False
        assert result["inhouse_recommended_method"] == expected
        assert "cross-platform SuperMUSCLE" in result["promotion_notice"]
        assert install_hint(expected) in result["promotion_notice"]
    else:
        assert "promotion_notice" not in result


def test_cart_mafft_auto_uses_auto_and_has_no_notice(tmp_path, binary, fasta):
    binary("mafft")
    binary("minipoa")
    rng = random.Random(8)
    source = fasta(*("".join(rng.choices("ACGT", k=rng.randint(180, 260))) for _ in range(20)))
    info = inspect_fasta(source)
    assert info["selector_decision"]["selected_plan"] == "mafft_auto"
    result = run_msa(source, str(tmp_path / "job"))
    assert result["method"] == "mafft" and "--auto" in result["command"]
    assert "promotion_notice" not in result and "legacy_fallback_used" not in result
    assert '"mode": "auto"' in Path(result["reproduce_path"]).read_text(encoding="utf-8")
    override = run_msa(source, str(tmp_path / "override"), algorithm_params={"mode": "globalpair"})
    assert "--globalpair" in override["command"]


@pytest.mark.parametrize("method", ["supermuscle", "muscle5", "auto"])
def test_supermuscle_gpu_and_modes(tmp_path, binary, fasta, method):
    binary("supermuscle")
    params = {"mode": "super5", "thread": 4, "gpu": True, "gpu_device": 1}
    result = run_msa(
        fasta("MFE", "MFK"), str(tmp_path / "out"), method=method, algorithm_params=params
    )
    assert result["status"] == "completed" and result["method"] == "supermuscle"
    assert result["threads"] == 4
    assert result["command"][2:] == [
        "-super5",
        "input.fasta",
        "-amino",
        "-t",
        "4",
        "-o",
        "result.fasta",
        "-gpu",
        "-gpu-device",
        "1",
    ]
    report = json.loads(Path(result["report_path"]).read_text(encoding="utf-8"))
    cli_args = report["provenance"]["cli_arguments"]
    assert json.loads(cli_args[cli_args.index("--algorithm-params") + 1]) == params


@pytest.mark.parametrize(
    "params,extra",
    [
        ({"gpu_device": 0}, ["-gpu", "-gpu-device", "0"]),
        ({"gpu": True}, ["-gpu"]),
        ({"gpu": False}, []),
    ],
)
def test_supermuscle_explicit_align_and_device(params, extra):
    cmd, _ = build_command(
        "supermuscle",
        "supermuscle",
        501,
        2,
        "local_then_global",
        algorithm_params={"mode": "align", **params},
    )
    assert cmd[1:] == ["-align", "input.fasta", "-t", "2", "-o", "result.fasta", *extra]


def test_mafft_params_and_thread_precedence(tmp_path, binary, fasta):
    binary()
    result = run_msa(
        fasta("ACGT", "ACG"),
        str(tmp_path / "out"),
        method="mafft",
        threads=3,
        algorithm_params={"mode": "globalpair", "maxiterate": 500, "reorder": True, "thread": 2},
    )
    assert result["status"] == "completed" and result["threads"] == 3
    assert result["command"][2:] == [
        "--nuc",
        "--globalpair",
        "--maxiterate",
        "500",
        "--reorder",
        "--thread",
        "3",
        "input.fasta",
    ]


@pytest.mark.parametrize(
    "n,params,options",
    [
        (100, {"mode": "auto"}, ["--auto"]),
        (100, {"mode": "fast"}, ["--retree", "2", "--maxiterate", "0"]),
        (100, {"mode": "fast", "maxiterate": 8}, ["--retree", "2", "--maxiterate", "8"]),
        (199, {"maxiterate": 0}, ["--localpair", "--maxiterate", "0"]),
        (200, {"maxiterate": 500}, ["--retree", "2", "--maxiterate", "500"]),
        (200, {"mode": "localpair"}, ["--localpair", "--maxiterate", "1000"]),
        (200, {"mode": "globalpair"}, ["--globalpair", "--maxiterate", "1000"]),
    ],
)
def test_mafft_modes(n, params, options):
    cmd, stdout = build_command(
        "mafft", "mafft", n, 3, "local_then_global", algorithm_params=params
    )
    assert stdout and cmd == ["mafft", "--amino", *options, "--thread", "3", "input.fasta"]


@pytest.mark.parametrize(
    "method,params,error",
    [
        ("supermuscle", {"gpu": "yes"}, "gpu must be a boolean"),
        ("supermuscle", {"gpu": 1}, "gpu must be a boolean"),
        ("supermuscle", {"gpu_device": True}, "gpu_device"),
        ("muscle5", {"gpu_device": -1}, "gpu_device"),
        ("supermuscle", {"gpu_device": "1"}, "gpu_device"),
        (
            "supermuscle",
            {"gpu": False, "gpu_device": 0},
            "gpu_device cannot be set when gpu is False.",
        ),
        ("supermuscle", {"mode": "localpair"}, "mode"),
        ("supermuscle", {"maxiterate": 0}, "maxiterate"),
        ("mafft", {"mode": ["auto"]}, "mode"),
        ("mafft", {"mode": "align"}, "mode"),
        ("mafft", {"maxiterate": False}, "maxiterate"),
        ("mafft", {"maxiterate": -1}, "maxiterate"),
        ("mafft", {"maxiterate": 1001}, "maxiterate"),
        ("mafft", {"reorder": "no"}, "reorder"),
        ("mafft", {"thread": True}, "thread"),
        ("mafft", {"thread": 0}, "thread"),
        ("muscle", {"gpu": True}, "gpu"),
        ("muscle", {"mode": "fast"}, "mode"),
        ("clustalo", {"mode": "auto"}, "mode"),
        ("halign3", {"gpu_device": 1}, "gpu_device"),
        ("halign5", {"msa_tool": "muscle; rm -rf /"}, "msa_tool"),
        ("halign5", {"insertion_merge": "invalid"}, "insertion_merge"),
        ("halign5", {"enable_wfa": "yes"}, "enable_wfa"),
        ("fmalign2_mafft", {"maxiterate": 10}, "maxiterate"),
        ("minipoa", {"unknown": "flag"}, "unknown"),
    ],
)
def test_local_parameter_validation(tmp_path, binary, fasta, method, params, error):
    binary(
        {
            "muscle5": "supermuscle",
            "halign3": "halign",
            "halign5": "halign",
            "fmalign2_mafft": "fmalign2",
        }.get(method, method)
    )
    out = tmp_path / "new"
    result = run_msa(fasta("ACG", "ACA"), str(out), method=method, algorithm_params=params)
    assert result["status"] == "error" and error in result["message"]
    assert not out.exists()


@pytest.mark.parametrize(
    "params", [{"preprocess_mode": "filter"}, {"preprocess_strictness": "strict"}]
)
def test_local_preprocessing_rejected(tmp_path, binary, fasta, params):
    binary()
    result = run_msa(fasta("ACG", "ACT"), str(tmp_path / "out"), **params)
    assert result["status"] == "error" and "preprocess" in result["message"]


@pytest.mark.parametrize(
    "mode,n,expected",
    [("align", 1001, "-align"), ("super5", 10, "-super5"), ("auto", 1001, "-super5")],
)
def test_muscle_mode(mode, n, expected):
    cmd, _ = build_command(
        "muscle", "muscle", n, 4, "local_then_global", algorithm_params={"mode": mode}
    )
    assert cmd == ["muscle", expected, "input.fasta", "-output", "result.fasta", "-threads", "4"]


def test_local_realign(tmp_path, fasta, binary):
    binary("realign_n")
    result = refine_alignment(
        fasta("ACU-", "ACUU"), str(tmp_path), realign_pattern="global_then_local"
    )
    assert result["status"] == "completed" and result["command"][-2:] == ["-p", "2"]
    assert "promotion_notice" not in result
    assert next(iter(read_fasta(result["alignment_path"]))).sequence == "ACU-"
    binary()
    combined = run_msa(
        fasta("ACG", "ACGT"),
        str(tmp_path / "combined"),
        method="mafft",
        realign_enabled=True,
        algorithm_params={"mode": "fast", "thread": 2},
    )
    assert combined["realignment"]["status"] == "completed"
    assert combined["threads"] == 2 and "--retree" in combined["initial_command"]
    assert "--retree" not in combined["command"]
    assert Path(combined["initial_path"]).exists()


@pytest.mark.parametrize(
    "available,expected_gen",
    [
        (("halign5", "halign4", "halign"), "halign5"),
        (("halign4", "halign"), "halign4"),
        (("halign",), "halign3"),
    ],
)
def test_halign_discovery_and_method_aliases(tmp_path, monkeypatch, available, expected_gen):
    monkeypatch.delenv("EASYMSA_HALIGN_BIN")
    monkeypatch.setattr(
        discovery.shutil, "which", lambda name: str(tmp_path / name) if name in available else None
    )
    tools = discovery.discover_tools()
    assert tools == {"halign": str(tmp_path / available[0])}
    assert resolve_auto_method("halign5", False, tools) == expected_gen
    for alias in ("halign", "halign3", "halign4", "halign5"):
        assert local_priority_order(alias, False) == local_priority_order("halign5", False)
        assert select_method(alias, "minipoa", False, tools) == expected_gen
        with pytest.raises(ValueError, match="protein"):
            select_method(alias, None, True, tools)


@pytest.mark.parametrize(
    "binary", ["halign5", "HAlign5.exe", "halign4", "halign", "halign.py", "halign5.jar"]
)
def test_halign_reference_flag_and_jar(binary):
    exe = f"/opt/conda/bin/{binary}"
    cmd, stdout = build_command(exe, "halign5", 5, 2, "local_then_global")
    assert not stdout
    if binary.endswith(".jar"):
        assert cmd == ["java", "-jar", exe, "-t", "2", "-o", "result.fasta", "input.fasta"]
    elif "halign5" in binary.lower():
        prefix = [sys.executable, exe] if binary.endswith(".py") else [exe]
        assert cmd == [
            *prefix,
            "--no-reference-output",
            "-w",
            "halign5_work",
            "-i",
            "input.fasta",
            "-o",
            "result.fasta",
            "-t",
            "2",
        ]
    elif "halign4" in binary.lower():
        prefix = [sys.executable, exe] if binary.endswith(".py") else [exe]
        assert cmd == [*prefix, "-i", "input.fasta", "-o", "result.fasta", "-t", "2"]
    else:
        prefix = [sys.executable, exe] if binary.endswith(".py") else [exe]
        assert cmd == [*prefix, "-t", "2", "-o", "result.fasta", "input.fasta"]


def test_halign5_local_algorithm_params():
    cmd, stdout = build_command(
        "/opt/conda/bin/halign5",
        "halign5",
        10,
        4,
        "local_then_global",
        protein=False,
        algorithm_params={
            "msa_tool": "minipoa",
            "insertion_merge": "msa",
            "enable_wfa": True,
        },
    )
    assert not stdout
    assert cmd == [
        "/opt/conda/bin/halign5",
        "--no-reference-output",
        "-w",
        "halign5_work",
        "-i",
        "input.fasta",
        "-o",
        "result.fasta",
        "-t",
        "4",
        "--msa-tool",
        "minipoa",
        "--insertion-merge",
        "msa",
        "--enable-wfa",
    ]
    for older in ("/opt/conda/bin/halign4", "/opt/conda/bin/halign", "/opt/conda/bin/HAlign3.jar"):
        with pytest.raises(ValueError, match="require an halign5 executable"):
            build_command(
                older,
                "halign5",
                10,
                2,
                "local_then_global",
                protein=False,
                algorithm_params={"msa_tool": "minipoa"},
            )


def test_discovery_skips_newer_glibc_elf_binary(tmp_path, monkeypatch):
    from easymsa_mcp import discovery as disc

    monkeypatch.delenv("EASYMSA_HALIGN_BIN")
    h5 = tmp_path / "halign5"
    h3 = tmp_path / "halign"
    h5.write_bytes(b"\x7fELF\x02\x01\x01\x00GLIBC_2.38\x00GLIBC_2.17\x00")
    h3.write_text("#!/bin/sh\necho ok\n", encoding="utf-8")
    monkeypatch.setattr(disc, "_host_glibc", lambda: (2, 35))
    monkeypatch.setattr(
        disc.shutil,
        "which",
        lambda name: str(tmp_path / name) if (tmp_path / name).exists() else None,
    )
    assert disc.discover_tools() == {"halign": str(h3.absolute())}
    monkeypatch.setattr(disc, "_host_glibc", lambda: (2, 39))
    assert disc.discover_tools() == {"halign": str(h5.absolute())}


@pytest.mark.parametrize("method", ["minipoa", "halign3", "halign4", "halign5"])
@pytest.mark.parametrize("base", ["T", "U"])
def test_restore_iupac_by_position_after_alignment(tmp_path, binary, fasta, method, base):
    tool = "minipoa" if method == "minipoa" else "halign"
    binary(
        tool,
        """
import sys
from pathlib import Path
text = Path("input.fasta").read_text()
assert "U" not in text and "T" in text
lines = text.splitlines()
for i in (1, 3):
    seq = lines[i].translate(str.maketrans("RYSWKMBDHV", "N" * 10))
    lines[i] = seq[:i] + "." + seq[i:6] + "-" + seq[6:]
out = "\\n".join(lines[2:] + lines[:2]) + "\\n"
if "-o" in sys.argv:
    Path("result.fasta").write_text(out)
else:
    print(out)
""",
    )
    a, b = f"AR{base}YSWKMBDHVN", f"VN{base}HSYRMKBDWA"
    source = fasta(a.lower(), b[:4] + ".-" + b[4:])
    result = run_msa(source, str(tmp_path / "job"), method=method)
    assert result["status"] == "completed", result
    assert result["method"] == (
        "minipoa" if method == "minipoa" else ("halign5" if method == "halign" else method)
    )
    rows = list(read_fasta(result["alignment_path"]))
    assert [r.id for r in rows] == ["row2", "row1"]
    assert [r.sequence for r in rows] == [
        b[:3] + "-" + b[3:6] + "-" + b[6:],
        a[:1] + "-" + a[1:6] + "-" + a[6:],
    ]


@pytest.mark.parametrize("method,tool", [("minipoa", "minipoa"), ("halign3", "halign")])
@pytest.mark.parametrize("mutated", ["TNGTN", "ANNTN", "ANGTA", "ANGT", "AYGTN", "ANGTNN"])
def test_iupac_repair_rejects_other_changes(tmp_path, binary, fasta, method, tool, mutated):
    binary(
        tool,
        f"""
from pathlib import Path
text = ">seq000000001\\n{mutated}\\n>seq000000002\\nACGTN\\n"
print(text)
Path("result.fasta").write_text(text)
""",
    )
    source = Path(fasta("ARGUN", "ACGUN"))
    with pytest.raises(ValueError, match=r"^Aligner changed IDs or ungapped residues\.$"):
        run_local(source, tmp_path, method)
    assert not (tmp_path / "aligned.fasta").exists()


def test_fmalign2_normalizes_rna_but_keeps_strict_residue_checks(tmp_path, binary, fasta):
    source = Path(fasta("AGRU", "ACNU"))
    driver = """
from pathlib import Path
text = Path("input.fasta").read_text()
assert "U" not in text and "AGRT" in text
Path("result.fasta").write_text(text)
"""
    binary("fmalign2", driver)
    result = run_local(source, tmp_path, "fmalign2_mafft")
    assert list(read_fasta(result["alignment_path"])) == list(read_fasta(source))
    binary("fmalign2", driver.replace("write_text(text)", "write_text(text.replace('R','N'))"))
    with pytest.raises(ValueError, match="changed IDs or ungapped residues"):
        run_local(source, tmp_path, "fmalign2_mafft")


def test_supermuscle_protein_preserves_u_and_t(tmp_path, binary, fasta):
    binary("supermuscle")
    source = fasta("MEUT", "MKTU", name="protein.faa")
    result = run_msa(source, str(tmp_path))
    assert list(read_fasta(result["alignment_path"])) == list(read_fasta(source))


def test_realign_n_finds_sibling_outside_path(tmp_path, monkeypatch, fasta, binary):
    mafft = binary()
    folder = tmp_path / "custom bin"
    folder.mkdir()
    assert str(folder) not in os.environ["PATH"].split(os.pathsep)
    helper = folder / ("global_realignment.cmd" if os.name == "nt" else "global_realignment")
    helper.write_text("@echo found\n" if os.name == "nt" else "#!/bin/sh\necho found\n")
    helper.chmod(0o755)
    driver = folder / "realign_n.py"
    driver.write_text("""
import os, shutil, subprocess
from pathlib import Path
helper = shutil.which("global_realignment")
assert helper and Path(helper).parent == Path(__file__).parent
assert subprocess.check_output([helper]).strip() == b"found"
assert os.environ["PATH"].split(os.pathsep)[1] == str(Path(os.environ["EASYMSA_MAFFT_BIN"]).parent)
text = Path("input.fasta").read_text()
assert "U" not in text and "ACRT" in text
Path("result.fasta").write_text(text)
""")
    monkeypatch.setenv("EASYMSA_REALIGN_N_BIN", str(driver))
    source = Path(fasta("ACRU", "A-UU"))
    result = run_local(source, tmp_path, "realign_n")
    assert list(read_fasta(result["alignment_path"])) == list(read_fasta(source))
    assert str(folder) not in os.environ["PATH"].split(os.pathsep)
    assert mafft.is_file()


@pytest.mark.parametrize(
    "code,expected",
    [
        ("import sys; sys.exit('oops')", "oops"),
        ("print('')", "missing"),
        ("pass", "no FASTA"),
        ("print('>other\\nACGT')", "changed IDs"),
        ("print('>seq000000001\\nACTA')", "residues"),
        ("import time; time.sleep(4)", "timed out"),
    ],
)
def test_failed_process_never_replaces_alignment(fasta, binary, tmp_path, code, expected):
    binary(content=code)
    existing = tmp_path / "aligned.fasta"
    existing.write_bytes(b"old")
    source = fasta("ACG", "ACT")
    timeout = 0.3 if "sleep" in code else 8
    result = run_msa(source, str(tmp_path), timeout_seconds=timeout)
    assert result["status"] == "error" and "already contains alignment results" in result["message"]
    # Exercise failed subprocesses below the workflow's existing-output guard.
    with pytest.raises(ValueError, match=expected):
        run_local(Path(source), tmp_path, "mafft", timeout_seconds=timeout)
    assert existing.read_bytes() == b"old"


def test_strategy_flags():
    for n, method, flag in [
        (500, "supermuscle", "-align"),
        (501, "supermuscle", "-super5"),
        (199, "mafft", "--localpair"),
        (200, "mafft", "--auto"),
        (1000, "muscle", "-align"),
        (1001, "muscle", "-super5"),
    ]:
        cmd, stdout = build_command(method, method, n, 2, "local_then_global", protein=True)
        assert flag in cmd and stdout == (method == "mafft")
    cmd_nt, _ = build_command(
        "supermuscle", "supermuscle", 600, 4, "local_then_global", protein=False
    )
    assert "-super5" in cmd_nt and "-nt" in cmd_nt
    cmd, _ = build_command("with spaces.jar", "halign3", 4, 1, "local_then_global")
    assert cmd[:3] == ["java", "-jar", "with spaces.jar"]
