from pathlib import Path

from modules.amr.amrfinder_support import (
    resolve_amrfinder_database,
    resolve_amrfinder_organism,
    supported_organisms,
)


def _db(root: Path) -> Path:
    root.mkdir(parents=True)
    (root / "AMRProt.fa").write_text(">x\nM\n")
    (root / "taxgroup.tsv").write_text(
        "#taxgroup\tgpipe_taxgroup\tn\nCampylobacter\tCampylobacter\t0\n"
        "Escherichia\tEscherichia_coli_Shigella\t0\nHelicobacter_pylori\tHelicobacter_pylori\t0\n"
    )
    return root


def test_resolve_database_prefers_explicit_and_accepts_latest_subdir(tmp_path, monkeypatch):
    monkeypatch.delenv("GENOMEPIPE_AMRFINDER_DB", raising=False)
    db = _db(tmp_path / "amrdb" / "latest")
    assert resolve_amrfinder_database(tmp_path / "amrdb", candidates=()) == db
    assert resolve_amrfinder_database(None, candidates=(tmp_path / "nope", db)) == db
    assert resolve_amrfinder_database(None, candidates=(tmp_path / "nope",)) is None


def test_resolve_database_from_environment(tmp_path, monkeypatch):
    db = _db(tmp_path / "envdb")
    monkeypatch.setenv("GENOMEPIPE_AMRFINDER_DB", str(db))
    assert resolve_amrfinder_database(None, candidates=()) == db


def test_organism_mapping_species_genus_and_unsupported(tmp_path):
    db = _db(tmp_path / "db")
    assert supported_organisms(db) == ("Campylobacter", "Escherichia", "Helicobacter_pylori")
    assert resolve_amrfinder_organism("Helicobacter pylori", db) == "Helicobacter_pylori"
    assert resolve_amrfinder_organism("Campylobacter jejuni", db) == "Campylobacter"
    assert resolve_amrfinder_organism("Escherichia coli", db) == "Escherichia"
    assert resolve_amrfinder_organism("Mycobacterium tuberculosis", db) is None
    assert resolve_amrfinder_organism("Helicobacter pylori", None) is None
    assert resolve_amrfinder_organism("", db) is None
