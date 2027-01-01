import hashlib
import json
import sys
from pathlib import Path

import pytest

from easymsa_mcp.fasta_stream import read_fasta
from easymsa_mcp.local_runner import build_command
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


def test_local_realign(tmp_path, fasta, binary):
    binary("realign_n")
    result = refine_alignment(
        fasta("ACU-", "ACUU"), str(tmp_path), realign_pattern="global_then_local"
    )
    assert result["status"] == "completed" and result["command"][-2:] == ["-p", "2"]
    assert next(iter(read_fasta(result["alignment_path"]))).sequence == "ACU-"
    binary()
    combined = run_msa(fasta("ACG", "ACGT"), str(tmp_path / "combined"), realign_enabled=True)
    assert combined["realignment"]["status"] == "completed"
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
    result = run_msa(
        fasta("ACG", "ACT"), str(tmp_path), timeout_seconds=0.3 if "sleep" in code else 8
    )
    assert result["status"] == "error" and expected in result["message"]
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
    cmd_nt, _ = build_command("supermuscle", "supermuscle", 600, 4, "local_then_global", protein=False)
    assert "-super5" in cmd_nt and "-nt" in cmd_nt
    cmd, _ = build_command("with spaces.jar", "halign3", 4, 1, "local_then_global")
    assert cmd[:3] == ["java", "-jar", "with spaces.jar"]
