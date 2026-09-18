import subprocess
import zipfile
from pathlib import Path

import pytest

from modules.download.ncbi import NCBI


def test_build_summary_command_limited_uses_numeric_limit(tmp_path: Path):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")
    cmd = ncbi.build_summary_command_limited(5)

    assert cmd == [
        "datasets", "summary", "genome", "taxon", "Helicobacter pylori",
        "--as-json-lines", "--limit", "5",
    ]


def test_list_accessions_parses_jsonl(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    jsonl = (
        '{"accession": "GCF_000001.1", "organism": {"organism_name": "Helicobacter pylori"}}\n'
        '{"accession": "GCF_000002.1", "organism": {"organism_name": "Helicobacter pylori"}}\n'
    )

    def fake_run(cmd, capture_output, text, timeout):
        return subprocess.CompletedProcess(cmd, 0, stdout=jsonl, stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    accessions = ncbi.list_accessions(2)
    assert accessions == ["GCF_000001.1", "GCF_000002.1"]


def test_list_accessions_raises_on_failure(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    def fake_run(cmd, capture_output, text, timeout):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="boom")

    monkeypatch.setattr(subprocess, "run", fake_run)

    with pytest.raises(RuntimeError, match="boom"):
        ncbi.list_accessions(2)


def test_download_accessions_requires_at_least_one():
    ncbi = NCBI("Helicobacter pylori", "genomes")
    with pytest.raises(ValueError):
        ncbi.download_accessions([], execute=True)


def test_download_accessions_plan_only_without_execute(tmp_path: Path):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")
    plan = ncbi.download_accessions(["GCF_000001.1"], execute=False)

    assert plan["execute"] is False
    assert plan["accessions"] == ["GCF_000001.1"]


def test_download_accessions_extracts_zip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    genome_dir = tmp_path / "genomes"
    ncbi = NCBI("Helicobacter pylori", genome_dir)

    def fake_run(cmd, text):
        # Simulate `datasets download ... --filename <zip>` by writing a
        # real (tiny) zip at the requested path, exactly like the CLI would.
        output_zip = Path(cmd[cmd.index("--filename") + 1])
        output_zip.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(output_zip, "w") as archive:
            archive.writestr("ncbi_dataset/data/GCF_000001.1/GCF_000001.1_genomic.fna", ">seq\nACGT\n")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", fake_run)

    result = ncbi.download_accessions(["GCF_000001.1"], execute=True)

    assert result == genome_dir / "ncbi_genomes.zip"
    extracted = list(genome_dir.rglob("*.fna"))
    assert len(extracted) == 1


def test_download_limited_returns_accessions_without_execute(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    monkeypatch.setattr(ncbi, "list_accessions", lambda limit: ["GCF_000001.1", "GCF_000002.1"])

    result = ncbi.download_limited(2, execute=False)
    assert result == ["GCF_000001.1", "GCF_000002.1"]


def test_download_limited_executes_download_when_requested(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    monkeypatch.setattr(ncbi, "list_accessions", lambda limit: ["GCF_000001.1"])
    called = {}

    def fake_download_accessions(accessions, execute=False):
        called["accessions"] = accessions
        called["execute"] = execute
        return tmp_path / "genomes" / "ncbi_genomes.zip"

    monkeypatch.setattr(ncbi, "download_accessions", fake_download_accessions)

    result = ncbi.download_limited(1, execute=True)
    assert result == ["GCF_000001.1"]
    assert called == {"accessions": ["GCF_000001.1"], "execute": True}


def test_fetch_biosample_metadata_parses_real_field_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Mirrors the real field path (assembly_info.biosample.{collection_date,
    geo_loc_name}) confirmed against this project's own real
    assembly_data_report.jsonl / manuscripts/case_study/run_case_study.py."""
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    jsonl = (
        '{"accession": "GCF_000020245.1", "assembly_info": {"biosample": '
        '{"collection_date": "missing", "geo_loc_name": "Peru: Shimaa (Amazonian region)"}}}\n'
        '{"accession": "GCF_000008525.1", "assembly_info": {"biosample": {}}}\n'
    )

    def fake_run(cmd, capture_output, text, timeout):
        assert cmd[:5] == ["datasets", "summary", "genome", "accession", "GCF_000020245.1,GCF_000008525.1"]
        return subprocess.CompletedProcess(cmd, 0, stdout=jsonl, stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    metadata = ncbi.fetch_biosample_metadata(["GCF_000020245.1", "GCF_000008525.1"])

    assert metadata["GCF_000020245.1"] == {
        "collection_date": "missing",
        "geo_loc_name": "Peru: Shimaa (Amazonian region)",
    }
    assert metadata["GCF_000008525.1"] == {"collection_date": None, "geo_loc_name": None}


def test_fetch_biosample_metadata_empty_accessions_short_circuits(tmp_path: Path):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")
    assert ncbi.fetch_biosample_metadata([]) == {}


def test_fetch_biosample_metadata_raises_on_failure(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    ncbi = NCBI("Helicobacter pylori", tmp_path / "genomes")

    def fake_run(cmd, capture_output, text, timeout):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="boom")

    monkeypatch.setattr(subprocess, "run", fake_run)

    with pytest.raises(RuntimeError, match="boom"):
        ncbi.fetch_biosample_metadata(["GCF_000020245.1"])
