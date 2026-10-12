from pathlib import Path

from modules.epidemiology.sample_metadata import (
    collect_sample_metadata,
    country_from_geo,
    normalize_collection_date,
    write_project_epi_metadata,
)


def test_normalize_collection_date():
    assert normalize_collection_date("2015") == "2015"
    assert normalize_collection_date("2015-06-03") == "2015-06-03"
    assert normalize_collection_date("2015-06-03T10:00:00Z") == "2015-06-03"
    assert normalize_collection_date("1996/1997") == "1996"
    assert normalize_collection_date("2008/2017") == ""        # too wide
    assert normalize_collection_date("1900") == ""             # NCBI placeholder
    assert normalize_collection_date("1900/2007") == ""
    assert normalize_collection_date("missing") == ""
    assert normalize_collection_date(None) == ""


def test_country_from_geo():
    assert country_from_geo("China: Hunan") == "China"
    assert country_from_geo("USA") == "USA"
    assert country_from_geo("not collected") == ""


def _project(tmp_path: Path) -> Path:
    meta = tmp_path / "input" / "metadata"
    meta.mkdir(parents=True)
    (meta / "biosample_metadata.tsv").write_text(
        "accession\tcollection_date\tgeo_loc_name\n"
        "GCA_000000001.1\t2010\tIran: Tehran\n"
        "GCA_000000002.1\tmissing\tJapan\n"     # twin of a GCF genome on disk
        "GCF_000000002.1\t2012-05\t\n"          # the genome's own record wins for date
        "GCA_000000003.1\tmissing\tmissing\n"
    )
    (meta / "sample_metadata.tsv").write_text(
        "genome_id\tcollection_date\tcountry\nGCA_000000001.1_x_genomic\t2011\tTurkey\n"
    )
    return tmp_path


def test_collect_priority_and_gca_gcf_twin(tmp_path):
    root = _project(tmp_path)
    ids = ("GCA_000000001.1_x_genomic", "GCF_000000002.1_y_genomic", "GCA_000000003.1_z_genomic")
    meta = collect_sample_metadata(root, ids)
    assert meta["GCA_000000001.1_x_genomic"] == {"collection_date": "2011", "geo_location": "Turkey", "country": "Turkey"}
    assert meta["GCF_000000002.1_y_genomic"] == {"collection_date": "2012-05", "geo_location": "Japan", "country": "Japan"}
    assert "GCA_000000003.1_z_genomic" not in meta


def test_write_project_epi_metadata(tmp_path):
    root = _project(tmp_path)
    rows = write_project_epi_metadata(root, ("GCA_000000001.1_x_genomic",))
    assert rows[0].country == "Turkey" and rows[0].decimal_year == 2011.5
    lines = (root / "output" / "epidemiology" / "epi_metadata.tsv").read_text().splitlines()
    assert lines[1].split("\t") == ["GCA_000000001.1_x_genomic", "2011", "2011.5000", "Turkey", "Turkey"]
