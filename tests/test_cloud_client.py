import gzip
import json
from email.parser import BytesParser
from email.policy import default
from pathlib import Path
from urllib.parse import quote

import httpx
import pytest

from easymsa_mcp import cloud_client
from easymsa_mcp.cloud_client import EasyMSAClient, validate_realign_input
from easymsa_mcp.server import get_msa_job, refine_alignment, run_msa

ACCEPTED = {
    "jobId": "job / A+测",
    "token": "t ?#&+/",
    "status": "queued",
    "createdAt": "2027-01-01T00:00:00Z",
}
JOB = quote(ACCEPTED["jobId"], safe="")
TOKEN = quote(ACCEPTED["token"], safe="")
ALIGNED = b">a\nACGT\n>b\nACG-\n"


@pytest.fixture(autouse=True)
def cloud_default(monkeypatch):
    monkeypatch.setenv("EASYMSA_DEFAULT_BACKEND", "easymsa_cloud")


def multipart(request):
    data = (
        b"Content-Type: " + request.headers["content-type"].encode() + b"\r\n\r\n" + request.read()
    )
    parts = BytesParser(policy=default).parsebytes(data).iter_parts()
    return {
        part.get_param("name", header="content-disposition"): (
            part.get_filename(),
            part.get_payload(decode=True),
        )
        for part in parts
    }


def test_health():
    calls = []

    def handle(request):
        assert str(request.url).startswith("https://api.easymsa.cn/api/")
        calls.append(request.url.path)
        return httpx.Response(200, json={"ok": True})

    with EasyMSAClient(transport=httpx.MockTransport(handle)) as client:
        assert client.health() == client.queue() == client.tools() == {"ok": True}
    assert calls == ["/api/health", "/api/health/queue", "/api/health/tools"]


def test_cloud_protein_supermuscle_lifecycle(tmp_path, fasta, cloud):
    seen = {}
    prot_aligned = b">row1 description\nMELTKNNG\n>row2 description\nMELTK-NG\n"

    def handle(request):
        if request.method == "POST":
            form = multipart(request)
            seen["algorithm"] = form["algorithm"][1].decode()
            seen["params"] = json.loads(form["algorithm_params"][1].decode())
            return httpx.Response(202, json=ACCEPTED)
        if request.url.path.endswith("/results/summary"):
            return httpx.Response(200, json={"summary": {"sequenceCount": 2, "alignmentLength": 8}})
        if request.url.path.endswith("/download/alignment/gz"):
            return httpx.Response(200, content=gzip.compress(prot_aligned))
        return httpx.Response(
            200,
            json={
                "status": "completed",
                "progress": 100,
                "algorithm": {"name": "muscle5", "resolvedName": "SuperMUSCLE -align"},
            },
        )

    cloud(handle)
    res = run_msa(
        fasta("MELTKNNG", "MELTKNG", name="prot.faa"),
        str(tmp_path / "prot-run"),
        method="auto",
        algorithm_params={"mode": "align"},
        threads=4,
    )
    assert res["status"] == "completed", res
    assert seen["algorithm"] == "muscle5" and seen["params"] == {"mode": "align", "thread": 4}
    assert res["method"] == "SuperMUSCLE -align"
    assert res["viewer_url"].startswith("https://easymsa.cn/#/results/")
    assert Path(res["alignment_path"]).read_bytes() == prot_aligned

    # Stop marker rejected locally before network upload
    cloud(lambda request: pytest.fail("Protein with stop marker must not upload"))
    bad = run_msa(fasta("MELT*NNG", "MELTKNNG", name="stop.faa"), str(tmp_path / "bad-stop"))
    assert bad["status"] == "error" and "stop markers" in bad["message"].lower()


@pytest.mark.parametrize("params", [{"gpu": True}, {"gpu_device": 0}])
def test_cloud_protein_rejects_local_gpu_options(tmp_path, fasta, cloud, params):
    cloud(lambda request: pytest.fail("GPU parameters must not reach the cloud"))
    result = run_msa(fasta("MEL", "MFK"), str(tmp_path), algorithm_params=params)
    assert result["status"] == "error" and "gpu" in result["message"]


@pytest.mark.parametrize(
    "algorithm,params",
    [
        ("auto", {"mode": "fast"}),
        ("mafft", {"mode": "unknown"}),
        ("mafft", {"reorder": "false"}),
        ("mafft", {"maxiterate": 1001}),
        ("minipoa", {"thread": False}),
        ("halign3", {"thread": -1}),
        ("halign5", {"msa_tool": "minipoa"}),
    ],
)
def test_invalid_form_never_uploaded(tmp_path, fasta, cloud, algorithm, params):
    cloud(lambda request: pytest.fail("Invalid multipart request was sent"))
    result = run_msa(fasta("ACT", "AGT"), str(tmp_path), method=algorithm, algorithm_params=params)
    assert result["status"] == "error"
    assert not (tmp_path / "easymsa_job.json").exists()


def test_reservation_prevents_duplicate_post(tmp_path, fasta, cloud):
    source = fasta("ACT", "AGT")

    def handler(request):
        assert (tmp_path / ".easymsa-submit.lock").exists()
        duplicate = run_msa(source, str(tmp_path), wait=False)
        assert duplicate["status"] == "error" and "reserved" in duplicate["message"]
        return httpx.Response(202, json=ACCEPTED)

    cloud(handler)
    assert run_msa(source, str(tmp_path), wait=False)["status"] == "queued"
    assert not (tmp_path / ".easymsa-submit.lock").exists()
    assert (tmp_path / "easymsa_job.json").exists()


def test_rejection_preserves_retry_option(tmp_path, fasta, cloud):
    cloud(
        lambda request: httpx.Response(
            422, json={"error": {"code": "BAD_INPUT", "message": "Invalid record."}}
        )
    )
    result = run_msa(fasta("ACT", "AGT"), str(tmp_path))
    assert result["code"] == "BAD_INPUT"
    assert not (tmp_path / ".easymsa-submit.lock").exists()
    assert not (tmp_path / "easymsa_job.json").exists()


@pytest.mark.parametrize("method", ["halign", "halign4", "halign5"])
def test_complete_job_contract(tmp_path, cloud, fasta, monkeypatch, method):
    monkeypatch.setenv("EASYMSA_API_BASE_URL", "https://api.example.org/")
    monkeypatch.setenv("EASYMSA_FRONTEND_BASE_URL", "https://frontend.example.org/")
    input_path = fasta("ACGT" * 5000, "AAGC" * 5000)
    directory = tmp_path / "results"
    original_upload = cloud_client.upload_stream

    def check_scratch(path, *, scratch_dir):
        assert scratch_dir == directory and (directory / ".easymsa-submit.lock").exists()
        return original_upload(path, scratch_dir=scratch_dir)

    monkeypatch.setattr(cloud_client, "upload_stream", check_scratch)
    handle = directory / "easymsa_job.json"
    states = iter(["queued", "aligning", "completed"])
    seen = []

    def handler(request):
        assert request.url.host == "api.example.org"
        route = request.url.raw_path.split(b"?")[0].decode()
        seen.append(route)
        if request.method == "POST":
            assert route == "/api/jobs"
            fields = multipart(request)
            filename, payload = fields.pop("input_file")
            assert filename.endswith(".fasta.gz")
            assert gzip.decompress(payload) == Path(input_path).read_bytes()
            assert json.loads(fields.pop("algorithm_params")[1]) == {"thread": 2}
            assert {k: v.decode() for k, (_, v) in fields.items()} == {
                "job_name": "run 1",
                "algorithm": "halign3",
                "preprocess_mode": "filter",
                "preprocess_strictness": "strict",
                "realign_enabled": "true",
                "realign_pattern": "2",
            }
            return httpx.Response(202, json=ACCEPTED)
        assert request.method == "GET"
        assert json.loads(handle.read_text(encoding="utf-8"))["token"] == ACCEPTED["token"]
        assert request.url.params["token"] == ACCEPTED["token"]
        assert route.startswith("/api/jobs/" + JOB)
        if route.endswith(JOB):
            return httpx.Response(
                200,
                json={
                    "status": next(states),
                    "expiresAt": "2027-01-08",
                    "algorithm": {"name": "auto", "resolvedName": "halign3"},
                    "realignment": {"status": "completed"},
                },
            )
        assert request.url.params["stage"] == "final"
        if route.endswith("/results/summary"):
            return httpx.Response(200, json={"sequenceCount": 2, "alignmentLength": 4})
        assert route.endswith("/download/alignment/gz")
        return httpx.Response(200, content=gzip.compress(ALIGNED))

    cloud(handler)
    result = run_msa(
        input_path,
        str(directory),
        method=method,
        job_name="run 1",
        threads=2,
        preprocess_mode="filter",
        preprocess_strictness="strict",
        realign_enabled=True,
        realign_pattern="global_then_local",
    )
    assert result["status"] == "completed", result
    assert len(seen) == 6
    base = "https://frontend.example.org/#/"
    assert result["status_page_url"] == base + f"job/{JOB}?token={TOKEN}"
    assert result["result_page_url"] == base + f"results/{JOB}?token={TOKEN}&stage=final"
    assert result["viewer_url"] == result["result_page_url"] + "&tab=alignment"
    saved = json.loads(handle.read_text(encoding="utf-8"))
    assert saved["jobId"] == ACCEPTED["jobId"] and saved["expiresAt"] == "2027-01-08"
    assert saved["viewerUrl"] == result["viewer_url"]
    assert Path(result["alignment_path"]).read_bytes() == ALIGNED
    assert gzip.decompress(Path(result["compressed_path"]).read_bytes()) == ALIGNED
    report = json.loads(Path(result["report_path"]).read_text(encoding="utf-8"))
    assert report["method"] == "halign3" and report["summary"]["sequenceCount"] == 2
    assert report["provenance"]["requested_method"] == method
    assert "promotion_notice" not in result
    assert TOKEN not in Path(result["reproduce_path"]).read_text(encoding="utf-8")


@pytest.mark.parametrize("method", ["halign4", "halign5"])
def test_cloud_halign_aliases_reject_proteins_before_submission(tmp_path, fasta, method):
    result = run_msa(fasta("MFE", "MFK"), str(tmp_path), method=method)
    assert result["status"] == "error"
    assert "only supports nucleotide" in result["message"]
    assert not (tmp_path / "easymsa_job.json").exists()


@pytest.mark.parametrize("stage", ["initial", "refined", "final"])
def test_resume_and_preprocessing_warnings(tmp_path, cloud, stage):
    def handler(request):
        assert request.method == "GET"
        route = request.url.path
        if route.endswith("/jobs/job"):
            return httpx.Response(
                200, json={"status": "completed", "preprocess": {"warningCounts": {"duplicate": 1}}}
            )
        if "/preprocess/" in route:
            return httpx.Response(200, json={"warnings": 1, "sequences": ["A" * 50000]})
        assert request.url.params["stage"] == stage
        if route.endswith("/summary"):
            return httpx.Response(200, json={"sequenceCount": 2, "alignmentLength": 4})
        return httpx.Response(200, content=gzip.compress(ALIGNED))

    cloud(handler)
    result = get_msa_job(
        str(tmp_path), job_id="job", token="token", stage=stage, decompress_fasta=False
    )
    assert result["status"] == "completed", result
    assert result["preprocess_summary"] == result["preprocess_result"] == {"warnings": 1}
    assert result["viewer_url"].endswith(f"&stage={stage}&tab=alignment")
    assert result["alignment_path"].endswith(".gz") and not (tmp_path / "aligned.fasta").exists()
    assert get_msa_job(str(tmp_path), stage=stage)["status"] == "completed"


def test_expiration(tmp_path, cloud):
    cloud(lambda req: httpx.Response(410, json={"error": {"code": "JOB_EXPIRED"}}))
    result = get_msa_job(str(tmp_path), job_id="old", token="secret")
    assert result["status"] == "expired" and result["code"] == "JOB_EXPIRED"


def test_worker_failure_diagnostics(tmp_path, cloud):
    def handler(request):
        route = request.url.path
        if route.endswith("/result"):
            return httpx.Response(200, json={"warnings": {"duplicates": 12}})
        if route.endswith("/summary"):
            return httpx.Response(200, json={"removed": 7})
        return httpx.Response(
            200,
            json={
                "status": "failed",
                "failure": {"code": "PREPROCESS_FAILED", "message": "bad rows"},
            },
        )

    cloud(handler)
    result = get_msa_job(str(tmp_path), job_id="job", token="secret")
    assert result["status"] == "failed"
    assert result["failure"]["code"] == "PREPROCESS_FAILED"
    assert result["preprocess_result"]["warnings"]["duplicates"] == 12
    assert result["preprocess_summary"]["removed"] == 7


def test_timeout_no_duplicate_submissions(tmp_path, cloud, fasta):
    posts = []

    def handler(request):
        if request.method == "POST":
            posts.append(request)
            fields = multipart(request)
            assert fields["input_file"][0] == "input.fasta"
            assert fields["algorithm"][1] == b"auto"
            assert fields["realign_enabled"][1] == b"false"
            return httpx.Response(202, json=ACCEPTED)
        return httpx.Response(200, json={"status": "aligning"})

    cloud(handler)
    path = fasta("ACGT", "ACTT")
    result = run_msa(path, str(tmp_path), max_wait_seconds=0.025)
    assert result["status"] == "running" and result["remote_status"] == "aligning"
    assert get_msa_job(str(tmp_path), wait_seconds=0)["status"] == "running"
    assert run_msa(path, str(tmp_path))["status"] == "error"
    assert len(posts) == 1
    assert (
        json.loads(Path(result["job_file"]).read_text(encoding="utf-8"))["token"]
        == ACCEPTED["token"]
    )

    def interrupted(req):
        raise httpx.ReadTimeout("interrupted", request=req)

    cloud(interrupted)
    assert get_msa_job(str(tmp_path))["status"] == "running"


@pytest.mark.parametrize(
    "seqs",
    [
        ["ACG"],
        ["A"] * 2001,
        ["A" * 30001] * 2,
        ["A" * 1001] * 1000,
        ["AC-", "--"],
        ["---", "ACA"],
        ["", "AAC"],
        ["ACN", "ACT"],
        ["ACU", "ACT"],
        ["AAC", "AA."],
    ],
)
def test_trial_limits_fail_before_post(fasta, seqs, tmp_path):
    path = fasta(*seqs)
    with pytest.raises(ValueError):
        validate_realign_input(path)
    result = refine_alignment(path, str(tmp_path))
    assert result["status"] == "error"
    assert not (tmp_path / "easymsa_job.json").exists()


def test_trial_boundaries_and_duplicates(tmp_path, fasta):
    validate_realign_input(fasta(*(["A" * 500] * 2000)))
    validate_realign_input(fasta("A" * 30000, "G" * 30000))
    p = tmp_path / "dup.fa"
    p.write_text(">r one\nAC-\n>r two\nACT\n")
    with pytest.raises(ValueError, match="unique"):
        validate_realign_input(p)


def test_refine_upload(tmp_path, cloud, fasta):
    def handler(req):
        assert req.method == "POST" and req.url.path == "/api/realign/jobs"
        fields = multipart(req)
        assert set(fields) == {"input_file", "job_name", "realign_pattern"}
        assert fields["job_name"][1] == b"test"
        assert fields["realign_pattern"][1] == b"1"
        return httpx.Response(202, json=ACCEPTED)

    cloud(handler)
    result = refine_alignment(fasta("AC-", "ACG"), str(tmp_path), job_name="test", wait=False)
    assert result["status"] == "queued" and result["method"] == "realign_n"
    assert Path(result["job_file"]).exists()


def test_failed_download_preserves_previous_files(tmp_path, cloud):
    old = tmp_path / "aligned.fasta"
    old.write_bytes(ALIGNED)

    def handler(req):
        if req.url.path.endswith("/gz"):
            return httpx.Response(200, content=gzip.compress(ALIGNED)[:-3])
        return httpx.Response(200, json={"status": "completed"})

    cloud(handler)
    result = get_msa_job(str(tmp_path), job_id="j", token="t")
    assert result["status"] == "error" and old.read_bytes() == ALIGNED
    assert (tmp_path / "easymsa_job.json").is_file()
