from pathlib import Path

from modules.epidemiology.epidemiology_report import build_epidemiology_report, write_epidemiology_report
from modules.epidemiology.metadata import build_epi_metadata
from modules.phylogenomics.tree_analysis import LineageAssignment


def test_build_epidemiology_report_combines_all_sources():
    assignments = (
        LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),
        LineageAssignment("G002", lineage_id="L1", cluster_id="C2"),
    )
    epi_rows = build_epi_metadata({
        "G001": {"collection_date": "2015", "geo_location": "Iran: Tehran"},
    })
    root_to_tip = {"G001": 0.123, "G002": 0.456}

    rows = build_epidemiology_report(assignments, epi_rows, root_to_tip)

    by_id = {r.genome_id: r for r in rows}
    assert by_id["G001"].cluster_id == "C1"
    assert by_id["G001"].collection_date == "2015"
    assert by_id["G001"].geo_location == "Iran: Tehran"
    assert by_id["G001"].root_to_tip_distance == "0.123"
    assert by_id["G002"].collection_date == ""
    assert by_id["G002"].geo_location == ""


def test_build_epidemiology_report_without_root_to_tip():
    assignments = (LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),)

    rows = build_epidemiology_report(assignments, ())

    assert rows[0].root_to_tip_distance == ""


def test_write_epidemiology_report(tmp_path: Path):
    assignments = (LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),)
    epi_rows = build_epi_metadata({"G001": {"collection_date": "2015", "geo_location": "Iran"}})
    rows = build_epidemiology_report(assignments, epi_rows, {"G001": 0.1})
    output = tmp_path / "epidemiology_report.tsv"

    write_epidemiology_report(rows, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "lineage_id", "cluster_id", "collection_date", "geo_location", "root_to_tip_distance",
    ]
    assert lines[1] == "G001\tL1\tC1\t2015\tIran\t0.1"
