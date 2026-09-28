import subprocess
from pathlib import Path

import pytest

from modules.download.sra import SRA


def test_build_run_search_url_uses_ena_read_run_search():
    sra = SRA("Helicobacter pylori", "reads")
    url = sra.build_run_search_url(3)

    assert url.startswith("https://www.ebi.ac.uk/ena/portal/api/search")
    assert "result=read_run" in url
    assert "limit=3" in url


def test_count_runs_parses_count_endpoint(monkeypatch: pytest.MonkeyPatch):
    sra = SRA("Helicobacter pylori", "reads")

    class FakeResponse:
        def read(self):
            return b"count\n1234"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import modules.download.sra as sra_module

    captured = {}

    def fake_urlopen(url, timeout=None):
        captured["url"] = url
        return FakeResponse()

    monkeypatch.setattr(sra_module, "urlopen", fake_urlopen)

    assert sra.count_runs() == 1234
    assert "result=read_run" in captured["url"]
    assert captured["url"].startswith(SRA.ENA_COUNT_API)


def test_list_run_accessions_parses_tsv(monkeypatch: pytest.MonkeyPatch):
    sra = SRA("Helicobacter pylori", "reads")

    class FakeResponse:
        def read(self):
            return b"run_accession\nDRR014836\nDRR014840\n"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import modules.download.sra as sra_module

    monkeypatch.setattr(sra_module, "urlopen", lambda url, timeout=None: FakeResponse())

    assert sra.list_run_accessions(2) == ["DRR014836", "DRR014840"]


def test_download_wraps_commands_in_conda_env_when_configured(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    sra = SRA("Helicobacter pylori", tmp_path, conda_env="genomepipe_tools")
    calls = []

    def fake_run(cmd, text=True):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", fake_run)

    result = sra.download(execute=True, accessions=["DRR014836"])

    assert result == ["DRR014836"]
    assert all(cmd[0].endswith("conda") for cmd in calls)
    assert all(cmd[1:5] == ["run", "-n", "genomepipe_tools", "--no-capture-output"] for cmd in calls)


def test_download_requires_accessions(tmp_path: Path):
    sra = SRA("Helicobacter pylori", tmp_path)
    with pytest.raises(ValueError):
        sra.download(execute=True, accessions=[])


def test_download_limited_returns_empty_without_matches(monkeypatch: pytest.MonkeyPatch):
    sra = SRA("Helicobacter pylori", "reads")
    monkeypatch.setattr(sra, "list_run_accessions", lambda limit: [])
    assert sra.download_limited(3, execute=True) == []


def test_download_limited_calls_download_with_found_accessions(monkeypatch: pytest.MonkeyPatch):
    sra = SRA("Helicobacter pylori", "reads")
    monkeypatch.setattr(sra, "list_run_accessions", lambda limit: ["DRR014836"])

    calls = {}

    def fake_download(execute=False, accessions=None):
        calls["execute"] = execute
        calls["accessions"] = accessions

    monkeypatch.setattr(sra, "download", fake_download)

    result = sra.download_limited(1, execute=True)
    assert result == ["DRR014836"]
    assert calls == {"execute": True, "accessions": ["DRR014836"]}
