import os

import httpx
import pytest

from easymsa_mcp import workflows
from easymsa_mcp.cloud_client import EasyMSAClient
from easymsa_mcp.discovery import BINARIES


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for key in list(os.environ):
        if key.startswith("EASYMSA_") and key != "EASYMSA_DISABLE_NUMPY":
            monkeypatch.delenv(key)
    monkeypatch.setenv("EASYMSA_CONFIG_PATH", str(tmp_path / "prefs" / "config.json"))
    for key in BINARIES:
        monkeypatch.setenv(f"EASYMSA_{key.upper()}_BIN", str(tmp_path / "absent"))
    monkeypatch.setenv("EASYMSA_POLL_INTERVAL", "0.002")

    def blocked(*args, **kwargs):
        pytest.fail("Tests must never access live APIs")

    monkeypatch.setattr(httpx.HTTPTransport, "handle_request", blocked)


@pytest.fixture
def cloud(monkeypatch):
    def setup(handler):
        monkeypatch.setattr(
            workflows,
            "EasyMSAClient",
            lambda: EasyMSAClient(transport=httpx.MockTransport(handler)),
        )

    return setup


@pytest.fixture
def fasta(tmp_path):
    def make(*sequences, name="in.fa"):
        p = tmp_path / name
        p.write_text(
            "".join(f">row{i} description\n{seq}\n" for i, seq in enumerate(sequences, 1)),
            encoding="utf-8",
        )
        return str(p)

    return make


@pytest.fixture
def binary(monkeypatch, tmp_path):
    def install(tool="mafft", content=None):
        path = tmp_path / (tool + " mock.py")
        path.write_text(
            content
            if content is not None
            else """
import sys
from pathlib import Path
args=sys.argv[1:]
lines=Path("input.fasta").read_text().splitlines()
width=max(map(len,lines[1::2]))
text="".join(line + "\\n" if line.startswith(">") else line.ljust(width,"-")+"\\n" for line in lines)
if "-a" in args:
    assert Path("raw.fasta").read_text()==Path("input.fasta").read_text().replace("-","")
if "-o" in args or "-output" in args:
    flag="-output" if "-output" in args else "-o"
    Path(args[args.index(flag)+1]).write_text(text)
else:
    sys.stdout.write(text)
print("worker log",file=sys.stderr)
""",
            encoding="utf-8",
        )
        monkeypatch.setenv(f"EASYMSA_{tool.upper()}_BIN", str(path))
        return path

    return install
