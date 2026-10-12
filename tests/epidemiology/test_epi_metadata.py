from pathlib import Path

from modules.epidemiology.metadata import build_epi_metadata, to_decimal_year, write_epi_metadata


def test_to_decimal_year_full_date():
    # 2015-06-15 is day 166 of a non-leap year.
    assert round(to_decimal_year("2015-06-15"), 3) == round(2015 + 165.5 / 365, 3)


def test_to_decimal_year_year_month():
    assert round(to_decimal_year("2015-06"), 4) == round(2015 + 5.5 / 12, 4)


def test_to_decimal_year_year_only():
    assert to_decimal_year("2015") == 2015.5


def test_to_decimal_year_leap_year_handles_feb29():
    # 2016 is a leap year; 2016-03-01 is day 61.
    result = to_decimal_year("2016-03-01")
    assert result is not None
    assert 2016.16 < result < 2016.17


def test_to_decimal_year_empty_or_none_returns_none():
    assert to_decimal_year("") is None
    assert to_decimal_year(None) is None


def test_to_decimal_year_unparseable_returns_none():
    assert to_decimal_year("not a date") is None


def test_build_epi_metadata_real_geo_loc_name():
    # Real BioSample attribute value, captured from GCA_000020245.1's
    # public NCBI record (SAMN02604319) -- one of only two real
    # epidemiological fields present across the 5 real H. pylori genomes
    # used to develop this pipeline (no real collection_date anywhere).
    raw = {
        "GCA_000020245.1": {"geo_location": "Peru: Shimaa (Amazonian region)"},
    }

    rows = build_epi_metadata(raw)

    assert len(rows) == 1
    assert rows[0].geo_location == "Peru: Shimaa (Amazonian region)"
    assert rows[0].collection_date == ""
    assert rows[0].decimal_year is None


def test_write_epi_metadata(tmp_path: Path):
    raw = {"G001": {"collection_date": "2015-06", "geo_location": "Iran: Tehran"}}
    rows = build_epi_metadata(raw)
    output = tmp_path / "epi_metadata.tsv"

    write_epi_metadata(rows, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "collection_date", "decimal_year", "geo_location", "country"]
    assert lines[1].startswith("G001\t2015-06\t2015.")
    assert lines[1].endswith("Iran: Tehran\tIran")
