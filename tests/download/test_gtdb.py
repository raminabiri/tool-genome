import gzip
from pathlib import Path

import pytest

from modules.download.gtdb import GTDB


def _write_taxonomy(path: Path, rows: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for accession, taxonomy in rows:
            handle.write(f"{accession}\t{taxonomy}\n")


def test_list_accessions_matches_exact_species_only(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    gtdb = GTDB("Helicobacter pylori", tmp_path)

    def fake_taxonomy_file():
        local_gz = tmp_path / "gtdb_bac120_taxonomy.tsv.gz"
        _write_taxonomy(
            local_gz,
            [
                ("RS_GCF_000307795.1", "d__Bacteria;...;g__Helicobacter;s__Helicobacter pylori"),
                # A GTDB sub-species-cluster split -- must NOT match a
                # plain "Helicobacter pylori" search.
                ("RS_GCF_002222575.1", "d__Bacteria;...;g__Helicobacter;s__Helicobacter pylori_C"),
                ("GB_GCA_900087825.1", "d__Bacteria;...;g__Helicobacter;s__Helicobacter pylori"),
                ("RS_GCF_999999999.1", "d__Bacteria;...;g__Escherichia;s__Escherichia coli"),
            ],
        )
        return local_gz

    monkeypatch.setattr(gtdb, "_taxonomy_file", fake_taxonomy_file)

    accessions = gtdb.list_accessions(10)
    assert accessions == ["GCF_000307795.1", "GCA_900087825.1"]


def test_count_matches_counts_all_without_limiting(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    gtdb = GTDB("Helicobacter pylori", tmp_path)

    def fake_taxonomy_file():
        local_gz = tmp_path / "tax.tsv.gz"
        _write_taxonomy(
            local_gz,
            [
                ("RS_GCF_1.1", "...;s__Helicobacter pylori"),
                ("RS_GCF_2.1", "...;s__Helicobacter pylori"),
                ("RS_GCF_3.1", "...;s__Helicobacter pylori_C"),
            ],
        )
        return local_gz

    monkeypatch.setattr(gtdb, "_taxonomy_file", fake_taxonomy_file)

    assert gtdb.count_matches() == 2


def test_list_accessions_respects_limit(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    gtdb = GTDB("Helicobacter pylori", tmp_path)

    def fake_taxonomy_file():
        local_gz = tmp_path / "tax.tsv.gz"
        _write_taxonomy(
            local_gz,
            [
                ("RS_GCF_1.1", "...;s__Helicobacter pylori"),
                ("RS_GCF_2.1", "...;s__Helicobacter pylori"),
                ("RS_GCF_3.1", "...;s__Helicobacter pylori"),
            ],
        )
        return local_gz

    monkeypatch.setattr(gtdb, "_taxonomy_file", fake_taxonomy_file)

    assert gtdb.list_accessions(2) == ["GCF_1.1", "GCF_2.1"]


def test_download_limited_returns_empty_without_matches(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    gtdb = GTDB("Nonexistent organism", tmp_path)
    monkeypatch.setattr(gtdb, "list_accessions", lambda limit: [])
    assert gtdb.download_limited(5, execute=True) == []


def test_download_limited_uses_ncbi_for_actual_fetch(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    import modules.download.gtdb as gtdb_module

    gtdb = GTDB("Helicobacter pylori", tmp_path, ncbi_conda_env="genomepipe_tools")
    monkeypatch.setattr(gtdb, "list_accessions", lambda limit: ["GCF_000307795.1"])

    calls = {}

    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            calls["organism"] = organism
            calls["conda_env"] = conda_env

        def download_accessions(self, accessions, execute=False):
            calls["accessions"] = accessions
            calls["execute"] = execute

    monkeypatch.setattr(gtdb_module, "NCBI", FakeNCBI)

    result = gtdb.download_limited(1, execute=True)

    assert result == ["GCF_000307795.1"]
    assert calls == {
        "organism": "Helicobacter pylori",
        "conda_env": "genomepipe_tools",
        "accessions": ["GCF_000307795.1"],
        "execute": True,
    }


def test_download_without_execute_returns_plan(tmp_path: Path):
    gtdb = GTDB("Helicobacter pylori", tmp_path)
    plan = gtdb.download(execute=False)
    assert plan["execute"] is False
    assert plan["source"] == "gtdb"


def test_download_with_execute_raises():
    gtdb = GTDB("Helicobacter pylori", "somewhere")
    with pytest.raises(NotImplementedError):
        gtdb.download(execute=True)
