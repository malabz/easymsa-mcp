"""Regression coverage for output safety, reproducibility and interactive CLI behavior."""

import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path
from threading import Event
from types import SimpleNamespace

import httpx
import pytest

from easymsa_mcp import (
    __version__,
    alignment_stats,
    cli,
    cloud_client,
    fasta_prepare,
    server,
    workflows,
)
from easymsa_mcp.alignment_stats import extract_subalignment
from easymsa_mcp.bundle import JOB_FILE, sha256
from easymsa_mcp.config import config_path, configure_backend_preference
from easymsa_mcp.fasta_prepare import prepare_fasta
from easymsa_mcp.qc_router import inspect_fasta
from easymsa_mcp.workflows import get_msa_job, refine_alignment, run_msa

INITIAL = b">third\nA.CT\n>first\nac-g\n>second\nACT-\n"
REFINED = b">first\nACG-\n>second\nA-CT\n>third\nact.\n"
# The distinct sequences are unchanged, but the multiplicity of each has changed.
MISMATCH = b">first\nACG-\n>second\nA-CG\n>third\nact.\n"
TOKEN = "private-job-credential"
METHODS = "## Methods summary (no private credentials)"
ROOT = Path(__file__).resolve().parents[1]


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def snapshot(directory):
    return {p.name: p.read_bytes() for p in directory.iterdir() if p.is_file()}


@pytest.fixture
def remote(cloud, tmp_path):
    job = SimpleNamespace(
        source=str(tmp_path / "in.fa"),
        state={
            "status": "completed",
            "algorithm": {"resolvedName": "MAFFT"},
            "preprocess": {"status": "completed", "details": "audit details"},
        },
        summary={
            "summary": {
                "alignment": {
                    "sequenceCount": 3,
                    "alignmentLength": 4,
                    "gapPercentage": 25,
                    "sequences": ["must stay out of summaries"],
                    "token": TOKEN,
                }
            }
        },
        files={"initial": INITIAL, "refined": REFINED, "final": REFINED},
        submissions=0,
    )
    Path(job.source).write_bytes(b">first\nacg\n>second\nA-CT\n>third\nACT\n")

    def respond(request):
        if request.method == "POST":
            job.submissions += 1
            return httpx.Response(202, json={"jobId": "id", "token": TOKEN})
        assert request.url.params["token"] == TOKEN
        if request.url.path.endswith("/results/summary"):
            return httpx.Response(200, json=job.summary)
        if request.url.path.endswith("/download/alignment/gz"):
            return httpx.Response(
                200, content=gzip.compress(job.files[request.url.params["stage"]])
            )
        assert request.url.path == "/api/jobs/id"
        return httpx.Response(200, json=job.state)

    cloud(respond)
    configure_backend_preference("easymsa_cloud")
    return job


def test_repeat_run_preserves_completed_bundle(tmp_path, binary, fasta, capsys, monkeypatch):
    binary("supermuscle")
    path = fasta("ACG", "ACGT")
    directory = tmp_path / "results"
    directory.mkdir()
    (directory / "unrelated.txt").write_bytes(b"keep")
    configure_backend_preference("local")
    first = run_msa(path, str(directory))
    assert first["status"] == "completed"
    artifacts = {p: p.read_bytes() for p in directory.iterdir()}
    report = Path(first["markdown_path"]).read_text(encoding="utf-8")
    assert "2 rows × 4 columns, 12.50% gaps" in report
    assert f"EasyMSA-MCP {__version__}" in report.split(METHODS)[1]
    monkeypatch.setattr(workflows, "run_local", lambda *a, **kw: pytest.fail("ran twice"))
    assert cli.main(["align", path, "-o", str(directory), "--json"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["status"] == "error"
    assert "already contains alignment results" in result["message"]
    assert str(directory / "report.md") in result["message"]
    assert {p: p.read_bytes() for p in directory.iterdir()} == artifacts


@pytest.mark.parametrize(
    "artifact",
    [
        "aligned.fasta",
        "aligned.fasta.gz",
        "aligned.initial.fasta",
        "aligned.refined.fasta.gz",
        "initial.fasta",
        "alignment_report.json",
        "report.md",
        "reproduce.sh",
    ],
)
def test_individual_artifacts_and_job_precedence(tmp_path, remote, artifact):
    directory = tmp_path / "job folder"
    directory.mkdir()
    (directory / artifact).write_bytes(b"existing")
    result = run_msa(remote.source, str(directory))
    assert "already contains alignment results" in result["message"]
    (directory / JOB_FILE).write_bytes(b"{}")
    result = run_msa(remote.source, str(directory))
    assert f"easymsa-mcp status -o {shlex.quote(str(directory))}" in result["message"]
    assert "get_msa_job" in result["message"]
    assert remote.submissions == 0


def test_prepare_protects_target_and_orphan_map(tmp_path, fasta):
    target = tmp_path / "clean.fa"
    source = fasta("ACG", "---")
    result = prepare_fasta(source, target)
    assert result["warnings"] == [
        "Only 1 sequence(s) remain after preparation; alignment requires at least 2 sequences."
    ]
    mapping = Path(result["id_map_path"])
    assert read_json(mapping)["summary"] == result
    contents = target.read_bytes(), mapping.read_bytes()
    with pytest.raises(ValueError, match="Output file .*--overwrite"):
        prepare_fasta(source, target)
    assert (target.read_bytes(), mapping.read_bytes()) == contents
    target.unlink()
    with pytest.raises(ValueError, match="Provenance map .*overwrite=True"):
        prepare_fasta(source, target)
    assert not target.exists() and mapping.read_bytes() == contents[1]
    result = prepare_fasta(fasta("ACT", "ATG"), target, overwrite=True)
    assert result["id_map_path"] is None and result["warnings"] == []
    assert target.is_file() and not mapping.exists()


def test_cli_overwrite_only_cleans_map_on_success(tmp_path, fasta, capsys):
    target = tmp_path / "clean.fa"
    source = fasta("--", "...")
    result = prepare_fasta(source, target)
    assert result["warnings"][0].startswith("Only 0 sequence(s)")
    mapping = Path(result["id_map_path"])
    original = target.read_bytes(), mapping.read_bytes()
    args = ["prepare", source, "-o", str(target), "--json"]
    fasta("MF*T", "MFG")
    assert cli.main(args) == 1
    assert "--overwrite" in json.loads(capsys.readouterr().out)["message"]
    assert cli.main([*args, "--overwrite"]) == 1
    assert "Internal stop" in json.loads(capsys.readouterr().out)["message"]
    assert (target.read_bytes(), mapping.read_bytes()) == original
    fasta("MFT", "MFG")
    assert cli.main([*args, "--overwrite"]) == 0
    assert json.loads(capsys.readouterr().out)["warnings"] == []
    assert target.stat().st_size > 0 and not mapping.exists()
    assert not list(tmp_path.glob(".easymsa-*"))


async def test_replay_option_is_cli_only():
    for tool in await server.mcp.list_tools():
        schema = getattr(tool, "input_schema", None) or tool.inputSchema
        assert "expected_input_sha256" not in schema["properties"]
        if tool.name in ("prepare_fasta", "extract_subalignment"):
            assert set(schema["required"]) == {"input_path", "output_path"}
            assert schema["properties"]["overwrite"]["default"] is False


@pytest.mark.parametrize("command", ["align", "refine"])
def test_replay_hash_checked_before_dispatch(command, tmp_path, fasta, binary, capsys, monkeypatch):
    binary("mafft" if command == "align" else "realign_n")
    source = Path(fasta("ACG", "ACT", name="space & quote ' input.fa"))
    run = tmp_path / "run"
    digest = sha256(source)
    assert (
        cli.main([command, str(source), "-o", str(run), "--privacy", "local_only", "--json"]) == 0
    )
    script = Path(json.loads(capsys.readouterr().out)["reproduce_path"]).read_text(encoding="utf-8")
    args = shlex.split(script.splitlines()[-1])
    assert args[:2] == ["easymsa-mcp", command]
    assert args[-4:] == ["--expected-input-sha256", digest, "--output-dir", "$out"]
    assert args[args.index("--input") + 1] == str(source)
    replay = tmp_path / "replay"
    args = [*args[1:-1], str(replay)]
    assert cli.main([*args, "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "completed"
    source.write_bytes(b">a\nGTT\n>b\nAAC\n")
    monkeypatch.setitem(cli.COMMANDS, command, lambda **kw: pytest.fail("dispatched changed input"))
    args[-1] = str(tmp_path / "changed")
    assert cli.main(args) == 1
    assert "Input file SHA-256 changed since the original run" in capsys.readouterr().out
    assert cli.main([*args, "--json"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert (result["status"], result["code"]) == ("error", "INPUT_CHANGED")
    assert not Path(args[-1]).exists()


def test_cloud_replay_never_uploads_changed_input(remote, tmp_path, capsys):
    result = run_msa(remote.source, str(tmp_path))
    script = Path(result["reproduce_path"]).read_text(encoding="utf-8")
    assert TOKEN not in script
    args = shlex.split(script.splitlines()[-1])[1:-1]
    Path(remote.source).write_bytes(b">1\nACC\n>2\nAAA\n")
    assert cli.main([*args, str(tmp_path / "new"), "--json"]) == 1
    assert json.loads(capsys.readouterr().out)["code"] == "INPUT_CHANGED"
    assert remote.submissions == 1


@pytest.mark.parametrize("backend", ["auto", "local"])
@pytest.mark.parametrize("tool", [run_msa, refine_alignment])
def test_private_run_without_saved_default(tmp_path, binary, fasta, tool, backend):
    binary("mafft" if tool is run_msa else "realign_n")
    result = tool(fasta("ACG", "ACT"), str(tmp_path), backend=backend, privacy="local_only")
    assert result["status"] == "completed" and result["backend"] == "local"
    assert configure_backend_preference()["configured"] is False
    assert not config_path().exists()


def test_private_run_rejects_contradiction_before_save(tmp_path):
    result = run_msa(
        "missing.fa",
        str(tmp_path),
        privacy="local_only",
        backend="easymsa_cloud",
        save_preference_and_run=True,
    )
    assert result["status"] == "error" and "cannot be combined" in result["message"]
    assert not config_path().exists()


@pytest.mark.parametrize(
    "sequence,flag",
    [("ACGT", "--nuc"), ("ACGUURYKMSWBDHVN", "--nuc"), ("MEFVK", "--amino")],
)
def test_mafft_explicit_alphabet(tmp_path, binary, sequence, flag):
    binary()
    source = tmp_path / "input.fa"
    source.write_text(f">r1\n{sequence}\n>r2\n{sequence}\n", encoding="utf-8")
    result = run_msa(str(source), str(tmp_path), method="mafft", privacy="local_only")
    assert result["status"] == "completed"
    assert result["command"][2:4] == [flag, "--localpair"]
    assert Path(result["alignment_path"]).read_text() == source.read_text()


@pytest.mark.parametrize("decompress", [False, True])
def test_cloud_verification_is_atomic(tmp_path, remote, decompress):
    remote.files["final"] = MISMATCH
    result = run_msa(remote.source, str(tmp_path), decompress_fasta=decompress)
    assert result["status"] == "error" and result["code"] == "INTEGRITY_MISMATCH"
    assert "sequence IDs or ungapped residues" in result["message"]
    assert not list(tmp_path.glob("aligned*"))
    assert not (tmp_path / "alignment_report.json").exists()
    assert not list(tmp_path.glob(".easymsa-*"))
    remote.files["final"] = REFINED
    result = get_msa_job(str(tmp_path), decompress_fasta=decompress)
    assert result["input_verification"] == "verified"
    if not decompress:
        assert not list(tmp_path.glob("*.fasta"))
        assert Path(result["stage_alignment_path"]).name == "aligned.final.fasta.gz"
    original = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}
    remote.files["final"] = MISMATCH
    failed = get_msa_job(str(tmp_path), decompress_fasta=decompress)
    assert failed["code"] == "INTEGRITY_MISMATCH"
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()} == original
    assert remote.submissions == 1


def test_stage_snapshots_and_shareable_cloud_report(tmp_path, remote):
    handle = tmp_path / JOB_FILE
    assert run_msa(remote.source, str(tmp_path), wait=False)["status"] == "queued"
    assert read_json(handle)["preprocess_mode"] == "audit"
    for stage, data in [("initial", INITIAL), ("refined", REFINED)]:
        result = get_msa_job(str(tmp_path), stage=stage)
        assert result["status"] == "completed" and result["input_verification"] == "verified"
        assert Path(result["stage_alignment_path"]) == tmp_path / f"aligned.{stage}.fasta"
        assert Path(result["alignment_path"]).read_bytes() == data
        assert gzip.decompress(Path(result["compressed_path"]).read_bytes()) == data
        assert result["summary"]["summary"]["alignment"] == {
            "sequenceCount": 3,
            "alignmentLength": 4,
            "gapPercentage": 25,
        }
        markdown = Path(result["markdown_path"]).read_text(encoding="utf-8")
        assert "Output — 3 rows × 4 columns, 25.00% gaps" in markdown
        private, methods = markdown.split(METHODS)
        assert TOKEN in private and TOKEN not in methods
        assert "token" not in methods.lower() and "https://" not in methods
        assert str(tmp_path) not in methods
        assert "3 input records" in methods and "3 rows and 4 columns" in methods
        for field in (
            f"EasyMSA-MCP {__version__}",
            "easymsa_cloud",
            "MAFFT",
            stage,
            sha256(Path(remote.source)),
            sha256(Path(result["alignment_path"])),
        ):
            assert field in methods
    for stage, data in [("initial", INITIAL), ("refined", REFINED)]:
        assert (tmp_path / f"aligned.{stage}.fasta").read_bytes() == data
        assert gzip.decompress((tmp_path / f"aligned.{stage}.fasta.gz").read_bytes()) == data
    assert remote.submissions == 1


@pytest.mark.parametrize(
    "label", [f"MAFFT ({TOKEN})", "Bearer private-key", "https://example.org/?token=confidential"]
)
def test_methods_exclude_credentials_in_remote_labels(tmp_path, remote, label):
    remote.state["algorithm"]["resolvedName"] = label
    result = run_msa(remote.source, str(tmp_path))
    methods = Path(result["markdown_path"]).read_text(encoding="utf-8").split(METHODS)[1]
    assert TOKEN not in methods and label not in methods
    assert "Bearer" not in methods and "https://" not in methods


def test_filter_and_legacy_handles_skip_verification(tmp_path, remote):
    remote.files["final"] = MISMATCH
    result = run_msa(remote.source, str(tmp_path), preprocess_mode="filter")
    assert result["input_verification"] == "skipped_filter_mode"
    handle = tmp_path / JOB_FILE
    saved = read_json(handle)
    assert saved.pop("preprocess_mode") == "filter"
    handle.write_text(json.dumps(saved), encoding="utf-8")
    assert get_msa_job(str(tmp_path))["input_verification"] == "skipped_filter_mode"


@pytest.mark.parametrize("change", ["modified", "missing", "imported"])
def test_unavailable_input_reported(tmp_path, remote, change):
    if change == "imported":
        result = get_msa_job(str(tmp_path), job_id="id", token=TOKEN)
    else:
        run_msa(remote.source, str(tmp_path), wait=False)
        if change == "modified":
            Path(remote.source).write_bytes(b">modified\nACT\n")
        else:
            Path(remote.source).unlink()
        result = get_msa_job(str(tmp_path))
    assert result["status"] == "completed" and result["input_verification"] == "no_local_input"
    assert read_json(result["report_path"])["input_verification"] == "no_local_input"


@pytest.mark.parametrize(
    "timestamps,expected",
    [
        ({}, 18.5),
        ({"startedAt": "bad", "completedAt": "invalid"}, 18.5),
        ({"startedAt": "2027-01-02T00:00:00Z", "completedAt": "2027-01-01T00:00:00Z"}, 18.5),
        (
            {
                "startedAt": "2027-01-01T08:00:00+08:00",
                "completedAt": "2027-01-01T00:00:02.345678Z",
            },
            2.3457,
        ),
        ({"startedAt": "2027-01-01T00:00:00Z", "completedAt": "2027-01-01T00:00:00Z"}, 0.0),
    ],
)
def test_runtime_stays_fixed(tmp_path, remote, capsys, monkeypatch, timestamps, expected):
    remote.state.update(timestamps)
    handle = tmp_path / JOB_FILE
    run_msa(remote.source, str(tmp_path), wait=False)
    now = read_json(handle)["provenance"]["started_at"] + 18.5
    monkeypatch.setattr(
        cloud_client, "time", SimpleNamespace(time=lambda: now, monotonic=lambda: now)
    )
    first = get_msa_job(str(tmp_path))
    assert first["runtime_seconds"] == read_json(handle)["completed_runtime_seconds"] == expected
    report = read_json(first["report_path"])
    assert first["report_generated_at"] == report["report_generated_at"]
    generated = datetime.fromisoformat(report["report_generated_at"].replace("Z", "+00:00"))
    assert generated.utcoffset() == timedelta(0)
    assert report["runtime_seconds"] == expected
    remote.state.pop("startedAt", None)
    now += 600
    assert cli.main(["status", "-o", str(tmp_path), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["runtime_seconds"] == expected
    now += 3600
    assert get_msa_job(str(tmp_path))["runtime_seconds"] == expected
    assert read_json(first["report_path"])["runtime_seconds"] == expected
    assert remote.submissions == 1


def test_legacy_runtime_recovered_then_server_times_win(tmp_path, remote):
    handle = tmp_path / JOB_FILE
    run_msa(remote.source, str(tmp_path), wait=False)
    report = tmp_path / "alignment_report.json"
    report.write_text('{"runtime_seconds": 9.87654}', encoding="utf-8")
    assert get_msa_job(str(tmp_path))["runtime_seconds"] == 9.87654
    assert read_json(handle)["completed_runtime_seconds"] == 9.87654
    remote.state.update(startedAt="2027-01-01T00:00:01Z", completedAt="2027-01-01T00:00:05Z")
    assert get_msa_job(str(tmp_path))["runtime_seconds"] == 4.0
    assert read_json(handle)["completed_runtime_seconds"] == 4.0


@pytest.mark.parametrize(
    "sequences,message",
    [
        ((), "0 sequences"),
        (("ACG",), "only 1 sequence"),
        (("ACT", "ACU"), "mixes DNA 'T' and RNA 'U'"),
        (("ACT", "A$C"), "review invalid_count and warnings"),
        (("ACG", "---"), "easymsa-mcp prepare <input> -o clean.fasta"),
        (("ACT", "MEF"), "mixed alphabets or unsupported residue symbols"),
    ],
)
def test_input_diagnostics_before_upload(tmp_path, fasta, remote, sequences, message):
    result = run_msa(fasta(*sequences), str(tmp_path))
    assert result["status"] == "error" and message in result["message"]
    assert remote.submissions == 0


def test_cloud_stop_and_gpu_guidance(tmp_path, remote, fasta, capsys):
    source = fasta("MEF*", "MEL", name="p.faa")
    error = run_msa(source, str(tmp_path))
    assert "stop markers (*)" in error["message"]
    assert f"easymsa-mcp prepare {shlex.quote(source)} -o clean.faa" in error["message"]
    assert ".map.json" in error["message"]
    for flags in (["--gpu"], ["--gpu-device", "0"]):
        assert cli.main(["align", source, "-o", str(tmp_path), *flags]) == 1
        out = capsys.readouterr().out
        assert len(out.splitlines()) == 1 and "'gpu' / 'gpu_device'" in out
        assert "backend='local', method='supermuscle'" in out and "ValidationError" not in out
    assert remote.submissions == 0


@pytest.mark.parametrize(
    "method,key,detail",
    [
        ("mafft", "mafft", "conda install -c bioconda mafft"),
        ("muscle", "muscle", "conda install -c bioconda muscle"),
        ("clustalo", "clustalo", "conda install -c bioconda clustalo"),
        ("supermuscle", "supermuscle", "conda install -c malab"),
        ("halign3", "halign", "HAlign"),
        ("fmalign2_mafft", "fmalign2", "FMAlign2"),
        ("minipoa", "minipoa", "minipoa"),
    ],
)
def test_install_hints_are_specific(tmp_path, fasta, method, key, detail):
    result = run_msa(fasta("ACT", "ACG"), str(tmp_path), privacy="local_only", method=method)
    assert result["status"] == "error"
    assert detail in result["message"] and f"EASYMSA_{key.upper()}_BIN" in result["message"]
    offers_cross_platform = key in {
        "supermuscle",
        "mafft",
        "muscle",
        "clustalo",
    } or not sys.platform.startswith("linux")
    assert (
        "conda install -c malab -c conda-forge supermuscle" in result["message"]
    ) == offers_cross_platform


def test_width_and_slice_path_diagnostics(tmp_path, fasta, capsys, remote):
    source = fasta("ACTG", "ACG")
    for result, phrase in (
        (server.summarize_alignment(source), "uniform length"),
        (refine_alignment(source, str(tmp_path)), "equal column counts"),
    ):
        assert result["status"] == "error" and phrase in result["message"]
        assert "Record 2 ('row2') has length 3, first row length 4" in result["message"]
        assert "easymsa-mcp align" in result["message"]
    assert remote.submissions == 0
    assert cli.main(["slice", source, "-o", str(tmp_path), "--json"]) == 1
    message = json.loads(capsys.readouterr().out)["message"]
    assert "is a directory" in message and str(tmp_path / "slice.fasta") in message
    assert ".easymsa-" not in message and not list(tmp_path.glob(".easymsa-*"))


@pytest.mark.parametrize(
    "command,metavar",
    [
        ("prepare", "FILE"),
        ("slice", "FILE"),
        ("align", "DIR"),
        ("refine", "DIR"),
        ("status", "DIR"),
    ],
)
def test_output_metavar(command, metavar, capsys):
    with pytest.raises(SystemExit) as exit_info:
        cli.main([command, "--help"])
    assert exit_info.value.code == 0
    out = capsys.readouterr().out
    assert f"-o {metavar}" in out and "--verbose" in out


def test_noninteractive_guide_and_inspect(tmp_path, fasta, monkeypatch, capsys):
    monkeypatch.setattr(sys.stdin, "isatty", lambda: False)
    path = fasta("ACG", "TCA")
    assert cli.main(["align", path, "-o", str(tmp_path)]) == 2
    out = capsys.readouterr().out
    assert "preference_required (no alignment started; no data uploaded)" in out
    for backend in ("local", "easymsa_cloud"):
        assert f"easymsa-mcp config --default-backend {backend}" in out
    assert cli.main(["inspect", path]) == 0
    out = capsys.readouterr().out
    assert "Sequence count    2" in out and "\nN    " not in out
    assert not config_path().exists()


def test_tty_local_selection_runs_once_and_json_never_prompts(
    tmp_path, binary, fasta, capsys, monkeypatch
):
    binary("supermuscle")
    monkeypatch.setattr(sys.stdin, "isatty", lambda: True)
    answers = iter(["2"])
    monkeypatch.setattr("builtins.input", lambda prompt: next(answers))
    args = ["align", fasta("ACG", "ACT"), "-o", str(tmp_path)]
    assert cli.main([*args, "--json"]) == 2
    capture = capsys.readouterr()
    assert json.loads(capture.out)["status"] == "preference_required" and not capture.err
    assert cli.main(args) == 0
    capture = capsys.readouterr()
    assert "Saved default backend: local" in capture.err and "Status    completed" in capture.out
    assert configure_backend_preference()["default_backend"] == "local"


@pytest.mark.parametrize(
    "choice,backend", [("2", "local"), ("1", "easymsa_cloud"), ("easymsa_cloud", "easymsa_cloud")]
)
def test_tty_saves_choice_before_followup_failure(
    tmp_path, fasta, capsys, monkeypatch, choice, backend
):
    monkeypatch.setattr(sys.stdin, "isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda prompt: choice)
    path = fasta("ACT", "ACG") if choice == "2" else fasta("ACT")
    assert cli.main(["align", path, "-o", str(tmp_path)]) == 1
    capture = capsys.readouterr()
    assert "1) easymsa_cloud" in capture.err and "2) local" in capture.err
    assert f"Saved default backend: {backend}" in capture.err
    assert "Saved default" not in capture.out
    assert configure_backend_preference()["default_backend"] == backend


def test_cloud_human_output_and_verbose_mode(tmp_path, remote, capsys):
    assert cli.main(["align", remote.source, "-o", str(tmp_path)]) == 0
    output = capsys.readouterr().out
    keys = [
        "Status",
        "Backend",
        "Method",
        "Stage",
        "Runtime seconds",
        "Alignment path",
        "Report path",
        "Viewer url",
    ]
    assert [line.split("    ")[0] for line in output.splitlines()[:8]] == keys
    assert "3 rows × 4 columns, 25.00% gaps" in output
    assert "audit details" not in output and "Preprocess" not in output
    assert cli.main(["status", "-o", str(tmp_path), "-v"]) == 0
    assert "audit details" in capsys.readouterr().out


@pytest.mark.parametrize("machine,tty", [(True, True), (False, False), (False, True)])
def test_wait_progress_only_on_human_tty(tmp_path, remote, capsys, monkeypatch, machine, tty):
    run_msa(remote.source, str(tmp_path), wait=False)
    remote.state["status"] = "aligning"
    clock = 0.0

    def advance(seconds):
        nonlocal clock
        clock += seconds

    monkeypatch.setattr(
        cloud_client, "time", SimpleNamespace(monotonic=lambda: clock, sleep=advance)
    )
    monkeypatch.setenv("EASYMSA_POLL_INTERVAL", "1")
    monkeypatch.setattr(sys.stderr, "isatty", lambda: tty)
    args = ["status", "-o", str(tmp_path), "--wait-seconds", "14"]
    assert cli.main([*args, "--json"] if machine else args) == 0
    capture = capsys.readouterr()
    assert "[easymsa]" not in capture.out
    if machine:
        assert json.loads(capture.out)["status"] == "running"
    if tty and not machine:
        lines = capture.err.splitlines()
        assert len(lines) == 2
        assert "remote_status=aligning (3s elapsed)" in lines[0]
        assert "remote_status=aligning (9s elapsed)" in lines[1]
    else:
        assert capture.err == ""
    assert cloud_client.poll_progress.get() is None


@pytest.mark.parametrize("winner", ["dna", "protein"])
def test_concurrent_local_runs_publish_one_consistent_bundle(
    tmp_path, fasta, binary, monkeypatch, winner
):
    binary("supermuscle")
    binary("realign_n")
    sources = {
        "dna": fasta("ACGT", "TCGT", name="dna.fa"),
        "protein": fasta("MEF", "MEL", name="protein.faa"),
    }
    directory = tmp_path / "same"
    marker = directory / ".easymsa-run.lock"
    entered, release = Event(), Event()
    run_local, write_bundle = workflows.run_local, workflows.write_bundle
    stages = []

    def pause_before_launch(*args, **kwargs):
        assert marker.is_file()
        stages.append(args[2])
        entered.set()
        assert release.wait(10)
        return run_local(*args, **kwargs)

    def publish(*args, **kwargs):
        assert marker.is_file()
        return write_bundle(*args, **kwargs)

    monkeypatch.setattr(workflows, "run_local", pause_before_launch)
    monkeypatch.setattr(workflows, "write_bundle", publish)
    configure_backend_preference("local")
    other = "protein" if winner == "dna" else "dna"
    with ThreadPoolExecutor(max_workers=1) as pool:
        running = pool.submit(
            run_msa, sources[winner], str(directory), realign_enabled=winner == "dna"
        )
        try:
            assert entered.wait(10)
            rejected = run_msa(sources[other], str(directory))
            assert rejected["status"] == "error" and "currently running" in rejected["message"]
            assert marker.is_file() and not (directory / "aligned.fasta").exists()
        finally:
            release.set()
        result = running.result(timeout=20)
    assert result["status"] == "completed" and not marker.exists()
    assert stages == (["supermuscle", "realign_n"] if winner == "dna" else ["supermuscle"])
    report = read_json(directory / "alignment_report.json")
    source = Path(sources[winner])
    output = directory / "aligned.fasta"
    assert output.read_text() == source.read_text()
    assert report["provenance"]["input_path"] == str(source)
    assert report["provenance"]["qc"]["alphabet"] == winner
    assert report["sha256"]["input"] == sha256(source)
    assert report["sha256"]["alignment_path"] == sha256(output)
    assert report["summary"] == alignment_stats.summarize_alignment(str(output))
    assert result["report_generated_at"] == report["report_generated_at"]
    if winner == "dna":
        assert (directory / "initial.fasta").read_text() == source.read_text()
    else:
        assert not (directory / "initial.fasta").exists()


def test_local_and_cloud_reservations_exclude_each_other(tmp_path, remote, binary):
    binary()
    directory = tmp_path / "same"
    with workflows._reserve_run_dir(Path(remote.source), directory):
        cloud = run_msa(remote.source, str(directory), wait=False)
        assert cloud["status"] == "error" and "currently running" in cloud["message"]
        imported = get_msa_job(str(directory), job_id="id", token=TOKEN)
        assert "already contains local alignment results" in imported["message"]
        assert set(snapshot(directory)) == {".easymsa-run.lock"}
    with cloud_client._reserve_submission(directory):
        local = run_msa(remote.source, str(directory), backend="local")
        assert local["status"] == "error" and "reserved" in local["message"]
        assert set(snapshot(directory)) == {".easymsa-submit.lock"}
    assert remote.submissions == 0 and not list(directory.iterdir())


def test_late_cloud_submission_rechecks_output_in_reservation(tmp_path, remote, monkeypatch):
    directory = tmp_path / "late"
    prepare = workflows.provenance

    def finish_local_run(*args):
        directory.mkdir()
        (directory / "alignment_report.json").write_bytes(b"completed")
        return prepare(*args)

    monkeypatch.setattr(workflows, "provenance", finish_local_run)
    result = run_msa(remote.source, str(directory))
    assert "already contains alignment results" in result["message"]
    assert not remote.submissions and snapshot(directory) == {"alignment_report.json": b"completed"}


@pytest.mark.parametrize("writer", [prepare_fasta, extract_subalignment])
@pytest.mark.parametrize("competitor", [prepare_fasta, extract_subalignment])
def test_concurrent_fasta_writers_share_the_target_lock(
    tmp_path, fasta, monkeypatch, writer, competitor
):
    source = fasta("ACGT", "TCGA")
    other = fasta("MEF", "MEL", name="other.faa")
    target = tmp_path / "sub" / "same.fa"
    marker = target.with_name(".same.fa.easymsa.lock")
    module = fasta_prepare if writer is prepare_fasta else alignment_stats
    write = module.write_fasta
    entered, release = Event(), Event()

    def hold_write(*args):
        entered.set()
        assert release.wait(10)
        write(*args)

    monkeypatch.setattr(module, "write_fasta", hold_write)
    with ThreadPoolExecutor(max_workers=1) as pool:
        running = pool.submit(writer, source, str(target))
        try:
            assert entered.wait(10) and marker.is_file()
            with pytest.raises(ValueError, match="Another operation is currently writing"):
                competitor(other, str(target), overwrite=True)
            assert marker.is_file() and not target.exists()
        finally:
            release.set()
        assert running.result(timeout=10)["output_path"] == str(target)
    assert target.read_text() == Path(source).read_text()
    assert list(target.parent.iterdir()) == [target]


def test_slice_overwrite_is_explicit_and_never_replaces_a_run(tmp_path, binary, fasta, capsys):
    binary()
    source = fasta("ACGT", "ACGA")
    directory = tmp_path / "run1"
    run = run_msa(source, str(directory), privacy="local_only")
    before = snapshot(directory)
    assert run["status"] == "completed"
    target = directory / "aligned.fasta"
    for overwrite in (False, True):
        with pytest.raises(ValueError, match="managed run artifact .*slice.fasta"):
            extract_subalignment(source, str(target), end_col=2, overwrite=overwrite)
    assert snapshot(directory) == before
    ordinary = directory / "slice.fasta"
    ordinary.write_bytes(b"keep")
    args = ["slice", str(target), "-o", str(ordinary), "--end-col", "2", "--json"]
    assert cli.main(args) == 1
    assert "--overwrite (overwrite=True)" in json.loads(capsys.readouterr().out)["message"]
    assert ordinary.read_bytes() == b"keep"
    assert cli.main([*args, "--overwrite"]) == 0
    assert json.loads(capsys.readouterr().out)["alignment_length"] == 2
    assert ordinary.read_text() == ">row1 description\nAC\n>row2 description\nAC\n"
    assert not list(directory.glob(".*.easymsa.lock"))


@pytest.mark.parametrize(
    "name",
    [
        "aligned.fasta",
        "aligned.fasta.gz",
        "initial.fasta",
        "alignment_report.json",
        "report.md",
        "reproduce.sh",
        JOB_FILE,
        "aligned.initial.fasta",
        "aligned.refined.fasta.gz",
        "aligned.final.fasta.xz",
    ],
)
def test_slice_respects_cloud_artifacts_even_if_absent(tmp_path, fasta, name):
    source = fasta("ACGT", "ACGA")
    (tmp_path / JOB_FILE).write_bytes(b"saved")
    before = snapshot(tmp_path)
    with pytest.raises(ValueError, match="Refusing to overwrite managed run artifact"):
        extract_subalignment(source, str(tmp_path / name), overwrite=True)
    assert snapshot(tmp_path) == before


def test_import_into_completed_local_run_refused_before_network(
    tmp_path, binary, fasta, capsys, cloud
):
    cloud(lambda request: pytest.fail("Import must fail before polling"))
    binary()
    directory = tmp_path / "run"
    local = run_msa(fasta("ACG", "TCA"), str(directory), privacy="local_only")
    assert local["status"] == "completed"
    before = snapshot(directory)
    assert "alignment_report.json" in before and JOB_FILE not in before
    result = get_msa_job(str(directory), job_id="id", token=TOKEN)
    assert (
        result["status"] == "error"
        and "already contains local alignment results" in result["message"]
    )
    assert "import cloud job 'id'" in result["message"] and TOKEN not in result["message"]
    args = ["status", "-o", str(directory), "--job-id", "id", "--token", TOKEN, "--json"]
    assert cli.main(args) == 1
    assert json.loads(capsys.readouterr().out) == result
    assert snapshot(directory) == before


@pytest.mark.parametrize(
    "artifact", ["report.md", "alignment_report.json", "reproduce.sh", "initial.fasta"]
)
def test_import_protects_each_local_marker(tmp_path, artifact, cloud):
    cloud(lambda request: pytest.fail("Import must fail before polling"))
    (tmp_path / artifact).write_bytes(b"preserve")
    result = get_msa_job(str(tmp_path), job_id="id", token=TOKEN)
    assert result["status"] == "error" and "local alignment results" in result["message"]
    assert snapshot(tmp_path) == {artifact: b"preserve"}


@pytest.mark.parametrize("decompress", [True, False])
@pytest.mark.parametrize("damage", ["swap", "duplicateid", "ragged", "resize"])
def test_download_rejects_corruption_before_replacing_any_artifact(
    tmp_path, remote, damage, decompress
):
    first, second = "ACGT" * 17, "G" * 67
    Path(remote.source).write_text(f">dna1\n{first}\n>dna2\n{second}\n")
    remote.summary = {"summary": {"alignment": {"sequenceCount": 2, "alignmentLength": 68}}}
    remote.files["final"] = f">dna1\n{first}\n>dna2\n{second}-\n".encode()
    directory = tmp_path / "previous"
    completed = run_msa(remote.source, str(directory))
    assert completed["input_verification"] == "verified"
    previous = snapshot(directory)
    remote.files["final"] = {
        "swap": f">dna2\n{first}\n>dna1\n{second}-\n",
        "duplicateid": f">dna1\n{first}\n>dna1\n{second}-\n",
        "ragged": f">dna1\n{first}\n>dna2\n{second}\n",
        "resize": f">dna1\n{first}-\n>dna2\n{second}--\n",
    }[damage].encode()
    remote.state.update(expiresAt="2027-01-10", startedAt="2027-01-01", completedAt="2027-01-02")
    failure = get_msa_job(str(directory), decompress_fasta=decompress)
    assert failure["status"] == "error" and failure["code"] == "INTEGRITY_MISMATCH"
    assert {
        "swap": "sequence IDs or ungapped residues",
        "duplicateid": "duplicate",
        "ragged": "unequal",
        "resize": "alignment width (69) does not match server summary (68)",
    }[damage] in failure["message"]
    assert snapshot(directory) == previous and remote.submissions == 1


@pytest.mark.parametrize("mode", ["filter", "imported"])
@pytest.mark.parametrize(
    "body,reason",
    [
        (b"", "empty"),
        (b"not FASTA\n", "valid FASTA"),
        (b">x\n>y\nAA\n", "empty or all-gap"),
        (b">x\n-.\n>y\nAA\n", "empty or all-gap"),
        (b">x one\nAT\n>x two\nAC\n", "duplicate"),
        (b">x\nAT\n>y\nA\n", "unequal"),
        (b">x\nAT\n", "row count (1) does not match server summary (2)"),
        (b">x\nAT-\n>y\n-AU\n", "alignment width (3) does not match server summary (2)"),
    ],
)
def test_download_structure_is_checked_without_input_matching(tmp_path, remote, mode, body, reason):
    directory = tmp_path / "result"
    remote.files["final"] = body
    remote.summary = {"sequenceCount": 2, "alignmentLength": 2}
    if mode == "imported":
        result = get_msa_job(str(directory), job_id="id", token=TOKEN, decompress_fasta=False)
    else:
        result = run_msa(remote.source, str(directory), preprocess_mode="filter")
    assert result["status"] == "error" and result["code"] == "INTEGRITY_MISMATCH"
    assert reason in result["message"]
    assert set(snapshot(directory)) == {JOB_FILE}


@pytest.mark.parametrize(
    "raw,downloaded",
    [
        (
            b">prot1\nMEF\n>prot2\nMEL\n>prot3\nMP\n",
            b">prot1\nMEF\n>prot3\nm-p\n>prot2\nMEL\n",
        ),
        (
            b">seq1 first\nACG\n>seq1 second\nACT\n>seq1 third\nAG\n",
            b">seq1.3\nA.G\n>seq1\nACG\n>seq1.2\nACT\n",
        ),
        (
            b">a\nACG\n>a\nACT\n>a.2\nAG\n",
            b">a\nACG\n>a.2\nA-G\n>a.3\nACT\n",
        ),
        (
            b">a\nACG\n>a\nACT\n>a.2\nAG\n",
            b">a.4\nACT\n>a\nACG\n>a.2\nA-G\n",
        ),
    ],
)
def test_download_matches_reordered_ids_and_disambiguated_duplicates(
    tmp_path, remote, raw, downloaded
):
    Path(remote.source).write_bytes(raw)
    remote.summary = {"summary": {"sequenceCount": 3, "alignmentLength": 3}}
    remote.files["final"] = downloaded
    result = run_msa(remote.source, str(tmp_path))
    assert result["status"] == "completed" and result["input_verification"] == "verified"
    assert Path(result["alignment_path"]).read_bytes() == downloaded


@pytest.mark.parametrize(
    "downloaded",
    [
        b">a\nACG\n>a.2\nACT\n>b\nA-G\n",
        b">a\nACG\n>a.2\nACT\n>b.2\nAG-\n",
        b">a\nACG\n>a.4\nACT\n>b\nAG-\n",
        b">a\nACG\n>b\nAG-\n",
        b">a\nACG\n>unrelated\nACT\n>b\nAG-\n",
    ],
)
def test_duplicate_suffix_handling_keeps_distinct_ids_bound_to_residues(
    tmp_path, remote, downloaded
):
    Path(remote.source).write_bytes(b">a\nACG\n>a\nAG\n>b\nACT\n")
    remote.summary = {}
    remote.files["final"] = downloaded
    result = run_msa(remote.source, str(tmp_path))
    assert result["code"] == "INTEGRITY_MISMATCH"
    assert not list(tmp_path.glob("aligned*"))


def test_summary_truncation_cannot_hide_dimension_mismatch(tmp_path, remote):
    remote.summary = {f"detail{i}": "x" * 500 for i in range(25)}
    remote.summary["summary"] = {"alignment": {"sequenceCount": 3, "alignmentLength": 5}}
    result = run_msa(remote.source, str(tmp_path))
    assert result["code"] == "INTEGRITY_MISMATCH"
    assert "alignment width (4) does not match server summary (5)" in result["message"]
    assert not list(tmp_path.glob("aligned*"))


def test_stage_change_to_gzip_only_removes_plain_alias_after_verification(tmp_path, remote):
    run_msa(remote.source, str(tmp_path), wait=False)
    first = get_msa_job(str(tmp_path), stage="initial")
    assert Path(first["alignment_path"]).read_bytes() == INITIAL
    previous = snapshot(tmp_path)
    remote.files["refined"] = MISMATCH
    failure = get_msa_job(str(tmp_path), stage="refined", decompress_fasta=False)
    assert failure["code"] == "INTEGRITY_MISMATCH"
    assert snapshot(tmp_path) == previous
    remote.files["refined"] = REFINED
    result = get_msa_job(str(tmp_path), stage="refined", decompress_fasta=False)
    assert result["status"] == "completed"
    assert not (tmp_path / "aligned.fasta").exists()
    assert (tmp_path / "aligned.initial.fasta").read_bytes() == INITIAL
    for name in ("aligned.fasta.gz", "aligned.refined.fasta.gz"):
        assert gzip.decompress((tmp_path / name).read_bytes()) == REFINED


@pytest.mark.parametrize("version", ["v2.1+build-4", None, "bad version!", TOKEN])
def test_combined_cloud_methods_follow_requested_policy_and_stage(tmp_path, remote, version):
    remote.state["realignment"] = {"status": "completed", "version": version}
    result = run_msa(remote.source, str(tmp_path), realign_enabled=True)
    report = read_json(result["report_path"])
    assert result["report_generated_at"] == report["report_generated_at"]
    assert report["provenance"]["requested_method"] == "auto"
    assert "--privacy" not in report["provenance"]["cli_arguments"]
    methods = Path(result["markdown_path"]).read_text(encoding="utf-8").split(METHODS)[1]
    assert "used MAFFT (requested: auto) on the easymsa_cloud backend" in methods
    if version == "v2.1+build-4":
        assert "followed by ReAlign-N (v2.1+build-4) refinement" in methods
    else:
        assert "followed by ReAlign-N refinement" in methods
    assert TOKEN not in methods
    initial = get_msa_job(str(tmp_path), stage="initial")
    methods = Path(initial["markdown_path"]).read_text(encoding="utf-8").split(METHODS)[1]
    assert "ReAlign-N" not in methods and "(requested: auto)" in methods


def test_prepare_custom_map_only_retires_default_after_success(tmp_path, fasta, capsys):
    source = fasta("MEF*", "MEL", name="input.faa")
    target = tmp_path / "clean.faa"
    custom = tmp_path / "new.json"
    args = ["prepare", source, "-o", str(target), "--json"]
    assert cli.main(args) == 0
    default = Path(json.loads(capsys.readouterr().out)["id_map_path"])
    contents = default.read_bytes()
    target.unlink()
    args.extend(["--id-map-path", str(custom)])
    assert cli.main(args) == 1
    message = json.loads(capsys.readouterr().out)["message"]
    assert str(default) in message and "--overwrite" in message
    assert default.read_bytes() == contents and not target.exists() and not custom.exists()
    args.append("--overwrite")
    fasta("ME*F", "MEF", name="input.faa")
    assert cli.main(args) == 1
    assert "Internal stop" in json.loads(capsys.readouterr().out)["message"]
    assert default.read_bytes() == contents and not custom.exists()
    fasta("MEF*", "MEL", name="input.faa")
    prepare_fasta(source, target, overwrite=True)
    assert target.is_file() and default.is_file()
    assert cli.main(args) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["id_map_path"] == str(custom) and read_json(custom)["summary"] == result
    assert read_json(custom)["records"][0]["actions"] == ["strip_terminal_stops"]
    assert not default.exists() and target.is_file()
    assert not list(tmp_path.glob(".*.easymsa.lock"))


def test_prepare_cannot_delete_source_when_retiring_map(tmp_path, fasta):
    target = tmp_path / "output.fa"
    source = Path(fasta("ACG", "ACT", name="output.fa.map.json"))
    original = source.read_bytes()
    with pytest.raises(ValueError, match="id_map_path"):
        prepare_fasta(source, target, id_map_path=str(tmp_path / "new.json"), overwrite=True)
    assert source.read_bytes() == original and not target.exists()


@pytest.mark.parametrize("backend", ["local", "easymsa_cloud"])
@pytest.mark.parametrize("sequence", ["M-.EL*F**-.", "M-.EL**-."])
def test_protein_stops_are_diagnosed_before_any_backend(
    tmp_path, fasta, remote, monkeypatch, backend, sequence
):
    monkeypatch.setattr(workflows, "run_local", lambda *a, **kw: pytest.fail("aligner launched"))
    source = fasta("MEFR", sequence, name="sample ' with spaces.faa")
    result = run_msa(source, str(tmp_path / "run"), backend=backend)
    assert result["status"] == "error" and remote.submissions == 0
    message = result["message"]
    with pytest.raises(ValueError) as caught:
        cloud_client.validate_protein_cloud_input(source)
    assert str(caught.value) == message
    assert "record 'row2'" in message
    if "*F" in sequence:
        assert "Internal stop markers (*)" in message and "at residue 4" in message
        assert "frameshift" in message and "pseudogene" in message and "prepare" not in message
    else:
        assert "trailing stop markers (*)" in message
        assert f"easymsa-mcp prepare {shlex.quote(source)} -o clean.faa" in message
        assert "clean.faa.map.json" in message


@pytest.mark.parametrize("tool", [run_msa, refine_alignment])
def test_configured_local_script_replays_without_any_config(
    tmp_path, fasta, binary, monkeypatch, tool
):
    binary("supermuscle" if tool is run_msa else "realign_n")
    configure_backend_preference("local")
    source = fasta("ACG", "ATG", name="original ' sample.fa")
    result = tool(source, str(tmp_path / "configured run"))
    assert result["status"] == "completed"
    script = Path(result["reproduce_path"])
    command = shlex.split(script.read_text(encoding="utf-8").splitlines()[-1])
    assert command[command.index("--privacy") + 1] == "local_only"
    methods = Path(result["markdown_path"]).read_text(encoding="utf-8").split(METHODS)[1]
    assert ("(requested: auto)" in methods) == (tool is run_msa)
    monkeypatch.setenv("EASYMSA_CONFIG_PATH", str(tmp_path / "unconfigured" / "config.json"))
    assert not configure_backend_preference()["configured"]
    replay = tmp_path / "offline replay"
    shell = shutil.which("sh")
    if not shell and os.name == "nt" and (git := shutil.which("git")):
        git_shell = Path(git).parents[1] / "bin" / "sh.exe"
        if git_shell.is_file():
            shell = str(git_shell)
    monkeypatch.setenv("PATH", str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"])
    if shell and shutil.which("easymsa-mcp"):
        subprocess.run([shell, script.name, str(replay)], cwd=script.parent, check=True, timeout=30)
    else:
        # Exercise the generated command on hosts without a POSIX shell or launcher.
        assert cli.main([*command[1:-1], str(replay), "--json"]) == 0
    assert not config_path().exists()
    assert read_json(replay / "alignment_report.json")["backend"] == "local"
    assert (replay / "aligned.fasta").read_bytes() == Path(result["alignment_path"]).read_bytes()


def test_readme_pypi_entrypoints_links_and_citation():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    quick = readme.split("## Quick start\n", 1)[1].split("\n## ", 1)[0]
    assert (
        quick.index("uvx easymsa-mcp inspect --demo --json")
        < quick.index("python -m pip install easymsa-mcp")
        < quick.index("uvx --from git+https://github.com/malabz/easymsa-mcp")
    )
    development = readme.split("## Development and citation", 1)[1]
    assert 'pip install -e ".[dev]"' in development and "pip install -e " not in quick
    assert f"version {__version__}" in development
    for link in re.findall(r"\]\(([^)]+)\)", readme):
        assert link.startswith(("https://", "#"))
        if match := re.match(r"https://github.com/malabz/easymsa-mcp/(blob|tree)/main/(.*)", link):
            target = ROOT / match[2].split("#")[0]
            assert target.is_dir() if match[1] == "tree" else target.is_file()


def test_portable_demo_without_skill_assets(tmp_path):
    isolated = tmp_path / "copied"
    isolated.mkdir()
    script = isolated / "fasta_qc.py"
    shutil.copyfile(
        ROOT / "skills" / "multiple-sequence-alignment" / "scripts" / script.name, script
    )
    proc = subprocess.run(
        [sys.executable, "-I", "-S", script.name, "--demo", "--json"],
        cwd=isolated,
        capture_output=True,
        text=True,
        check=True,
        timeout=20,
    )
    demo = json.loads(proc.stdout)
    assert demo["n"] == 12 and demo["alphabet"] == "dna"
    assert (demo["lengths"]["min"], demo["lengths"]["max"]) == (317, 325)
    assert demo["input_path"] == "demo_viral_nt.fasta"
    assert list(isolated.iterdir()) == [script]


def test_faa_hint_warning_requires_nucleotide_subset(fasta):
    warning = (
        "All residues also belong to the nucleotide alphabet; "
        "protein classification relied on the .faa extension."
    )
    info = inspect_fasta(fasta("ACGTU", "ACGTU", name="subset.faa"))
    assert info["alphabet"] == "protein" and warning in info["warnings"]
    for source in (fasta("MEF", "ACGT", name="other.faa"), fasta("ACGT", "ACGA")):
        assert warning not in inspect_fasta(source)["warnings"]
