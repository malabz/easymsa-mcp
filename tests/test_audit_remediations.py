"""Regression coverage for output safety, reproducibility and interactive CLI behavior."""

import gzip
import json
import shlex
import sys
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import httpx
import pytest

from easymsa_mcp import cli, cloud_client, server, workflows
from easymsa_mcp.bundle import JOB_FILE, sha256
from easymsa_mcp.config import config_path, configure_backend_preference
from easymsa_mcp.fasta_prepare import prepare_fasta
from easymsa_mcp.workflows import get_msa_job, refine_alignment, run_msa

INITIAL = b">third\nA.CT\n>first\nac-g\n>second\nACT-\n"
REFINED = b">first\nACG-\n>second\nA-CT\n>third\nact.\n"
# The distinct sequences are unchanged, but the multiplicity of each has changed.
MISMATCH = b">first\nACG-\n>second\nA-CG\n>third\nact.\n"
TOKEN = "private-job-credential"
METHODS = "## Methods summary (no private credentials)"


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


@pytest.fixture
def remote(cloud, fasta):
    job = SimpleNamespace(
        source=fasta("acg", "A-CT", "ACT"),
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
    binary()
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
    assert "EasyMSA-MCP 0.1.0" in report.split(METHODS)[1]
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
        if tool.name == "prepare_fasta":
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
    assert "ungapped input sequences" in result["message"]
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
            "EasyMSA-MCP 0.1.0",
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
    assert "easymsa-mcp prepare <input> -o clean.faa" in error["message"]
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
    assert ("SuperMUSCLE" in result["message"]) == (key == "supermuscle")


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
    binary()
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
