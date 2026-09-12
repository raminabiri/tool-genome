from pathlib import Path

from modules.epidemiology.metadata import build_epi_metadata
from modules.epidemiology.outbreak_cluster import build_cluster_epi_summary, write_cluster_epi_summary
from modules.phylogenomics.tree_analysis import LineageAssignment


def test_build_cluster_epi_summary_groups_by_cluster():
    assignments = (
        LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),
        LineageAssignment("G002", lineage_id="L1", cluster_id="C1"),
        LineageAssignment("G003", lineage_id="L1", cluster_id="C2"),
    )
    epi_rows = build_epi_metadata({
        "G001": {"collection_date": "2015-01", "geo_location": "Iran: Tehran"},
        "G002": {"collection_date": "2015-06", "geo_location": "Iran: Shiraz"},
        "G003": {"collection_date": "2018", "geo_location": "Peru: Lima"},
    })

    summaries = build_cluster_epi_summary(assignments, epi_rows)

    by_id = {s.cluster_id: s for s in summaries}
    assert by_id["C1"].genome_ids == ("G001", "G002")
    assert by_id["C1"].earliest_date == "2015-01"
    assert by_id["C1"].latest_date == "2015-06"
    assert by_id["C1"].locations == ("Iran: Shiraz", "Iran: Tehran")
    assert by_id["C2"].genome_ids == ("G003",)


def test_build_cluster_epi_summary_missing_metadata_leaves_dates_empty():
    assignments = (LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),)
    epi_rows = ()

    summaries = build_cluster_epi_summary(assignments, epi_rows)

    assert summaries[0].earliest_date == ""
    assert summaries[0].latest_date == ""
    assert summaries[0].locations == ()


def test_build_cluster_epi_summary_ignores_unassigned_genomes():
    assignments = (LineageAssignment("G001", lineage_id=None, cluster_id=None),)

    summaries = build_cluster_epi_summary(assignments, ())

    assert summaries == ()


def test_write_cluster_epi_summary(tmp_path: Path):
    assignments = (LineageAssignment("G001", lineage_id="L1", cluster_id="C1"),)
    epi_rows = build_epi_metadata({"G001": {"collection_date": "2015", "geo_location": "Iran"}})
    summaries = build_cluster_epi_summary(assignments, epi_rows)
    output = tmp_path / "cluster_epi_summary.tsv"

    write_cluster_epi_summary(summaries, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "cluster_id", "genome_count", "genome_ids", "earliest_date", "latest_date", "locations",
    ]
    assert lines[1] == "C1\t1\tG001\t2015\t2015\tIran"
