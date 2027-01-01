import hashlib
import json
import sys
from pathlib import Path

import pytest

from easymsa_mcp.fasta_stream import read_fasta
from easymsa_mcp.local_runner import build_command, run_local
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
    assert "-align" in result["command"] and "-t" in result["command"] and "-o" in result["command"]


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
        ("fmalign2_mafft", {"maxiterate": 10}, "maxiterate"),
        ("minipoa", {"unknown": "flag"}, "unknown"),
    ],
)
def test_local_parameter_validation(tmp_path, binary, fasta, method, params, error):
    binary(
        {"muscle5": "supermuscle", "halign3": "halign", "fmalign2_mafft": "fmalign2"}.get(
            method, method
        )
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
    assert next(iter(read_fasta(result["alignment_path"]))).sequence == "ACU-"
    binary()
    combined = run_msa(
        fasta("ACG", "ACGT"),
        str(tmp_path / "combined"),
        realign_enabled=True,
        algorithm_params={"mode": "fast", "thread": 2},
    )
    assert combined["realignment"]["status"] == "completed"
    assert combined["threads"] == 2 and "--retree" in combined["initial_command"]
    assert "--retree" not in combined["command"]
    assert Path(combined["initial_path"]).exists()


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
