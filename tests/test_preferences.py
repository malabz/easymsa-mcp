import json
from datetime import datetime
from pathlib import Path

import httpx
import pytest

from easymsa_mcp.config import atomic_path, config_path
from easymsa_mcp.server import (
    configure_backend_preference,
    inspect_fasta,
    refine_alignment,
    run_msa,
)


@pytest.mark.parametrize("tool", [run_msa, refine_alignment])
@pytest.mark.parametrize("backend", ["auto", "local", "easymsa_cloud"])
def test_first_use_blocks_before_reading_input(tool, backend, tmp_path, binary):
    binary()
    result = tool("missing.fa", str(tmp_path / "job"), backend=backend)
    assert result["status"] == "preference_required"
    assert result["configured"] is False
    assert result["recommended_backend"] == "easymsa_cloud"
    assert result["options"]["easymsa_cloud"].startswith("(Recommended)")
    assert "ONCE" in result["action_required"]
    assert set(result["options"]) == {"easymsa_cloud", "local"}
    assert result["available_local_tools"] == ["mafft"]
    assert not Path(result["config_path"]).exists()
    assert not (tmp_path / "job").exists()


def test_config_persists_and_reset(fasta, tmp_path, binary):
    path = fasta("ACGT", "ACGA")
    assert inspect_fasta(path)["preference_status"] == {
        "configured": False,
        "default_backend": None,
        "config_path": str(config_path()),
    }
    chosen = configure_backend_preference("local")
    assert chosen == configure_backend_preference()
    saved = json.loads(config_path().read_text())
    assert saved == {"default_backend": "local", "configured_at": chosen["configured_at"]}
    assert datetime.fromisoformat(saved["configured_at"].replace("Z", "+00:00")).tzinfo
    assert inspect_fasta(path)["preference_status"]["default_backend"] == "local"
    binary("supermuscle")
    binary("realign_n")
    for i, fn in enumerate((run_msa, run_msa, refine_alignment)):
        result = fn(path, str(tmp_path / f"job{i}"))
        assert result["backend"] == "local" and result["status"] == "completed"
    assert not configure_backend_preference(reset=True)["configured"]
    assert not config_path().exists()
    assert run_msa(path, "blocked")["status"] == "preference_required"


def test_combined_opt_in_and_one_off_override(tmp_path, cloud, binary, fasta):
    path = fasta("ACGT", "ACGA")
    binary("supermuscle")
    cloud(lambda req: httpx.Response(202, json={"jobId": "abc", "token": "secret"}))
    assert (
        run_msa(path, str(tmp_path), save_preference_and_run=True)["status"]
        == "preference_required"
    )
    job = run_msa(
        path,
        str(tmp_path / "one"),
        backend="easymsa_cloud",
        save_preference_and_run=True,
        wait=False,
    )
    assert job["status"] == "queued"
    for i, options in enumerate(({"backend": "local"}, {"privacy": "local_only"})):
        result = run_msa(path, str(tmp_path / f"two{i}"), **options)
        assert result["backend"] == "local"
    assert configure_backend_preference()["default_backend"] == "easymsa_cloud"
    configure_backend_preference("local")
    assert (
        run_msa(path, str(tmp_path / "three"), backend="easymsa_cloud", wait=False)["status"]
        == "queued"
    )
    assert configure_backend_preference()["default_backend"] == "local"


def test_env_precedence_and_corrupt_preference(monkeypatch):
    configure_backend_preference("local")
    monkeypatch.setenv("EASYMSA_DEFAULT_BACKEND", "easymsa_cloud")
    saved = configure_backend_preference("local")
    assert saved["default_backend"] == "local" and saved["configured_at"]
    assert saved["effective_backend"] == "easymsa_cloud"
    assert configure_backend_preference()["source"] == "environment"
    assert configure_backend_preference(reset=True)["default_backend"] == "easymsa_cloud"
    assert not config_path().exists()
    monkeypatch.setenv("EASYMSA_DEFAULT_BACKEND", "other")
    config_path().write_text("{")
    assert run_msa("missing", "missing")["status"] == "preference_required"
    assert configure_backend_preference("local")["configured"]
    with pytest.raises(RuntimeError), atomic_path(config_path()) as temp:
        temp.write_text("interrupted")
        raise RuntimeError()
    assert configure_backend_preference()["default_backend"] == "local"
    assert configure_backend_preference("local", reset=True)["status"] == "error"
