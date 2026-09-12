from pathlib import Path

from modules.mobile_elements.plasmid_screen import PlasmidHit
from modules.plasmid_hgt.plasmid_classification import (
    build_plasmid_classification,
    build_plasmid_network,
    write_plasmid_classification,
    write_plasmid_network,
)


def _hit(genome_id: str, replicon: str, contig: str) -> PlasmidHit:
    return PlasmidHit(
        genome_id=genome_id, replicon=replicon, product="replication protein",
        contig=contig, start=1, end=500, percent_coverage=100.0, percent_identity=99.0,
    )


def test_build_plasmid_classification_groups_by_genome():
    hits = (
        _hit("G001", "IncFIB", "contig_2"),
        _hit("G001", "IncFIC", "contig_2"),
        _hit("G002", "IncFIB", "contig_3"),
    )

    classifications = build_plasmid_classification(hits)

    by_id = {c.genome_id: c for c in classifications}
    assert by_id["G001"].replicon_types == ("IncFIB", "IncFIC")
    assert by_id["G001"].plasmid_contig_count == 1
    assert by_id["G002"].replicon_types == ("IncFIB",)


def test_write_plasmid_classification(tmp_path: Path):
    hits = (_hit("G001", "IncFIB", "contig_2"),)
    classifications = build_plasmid_classification(hits)
    output = tmp_path / "plasmid_classification.tsv"

    write_plasmid_classification(classifications, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "replicon_types", "plasmid_contig_count"]
    assert lines[1] == "G001\tIncFIB\t1"


def test_build_plasmid_network_finds_shared_replicon():
    hits = (
        _hit("G001", "IncFIB", "contig_2"),
        _hit("G002", "IncFIB", "contig_3"),
        _hit("G003", "IncX3", "contig_1"),
    )

    edges = build_plasmid_network(hits)

    assert len(edges) == 1
    assert edges[0].genome_a == "G001"
    assert edges[0].genome_b == "G002"
    assert edges[0].shared_replicons == ("IncFIB",)


def test_build_plasmid_network_no_shared_replicon_no_edge():
    hits = (
        _hit("G001", "IncFIB", "contig_2"),
        _hit("G002", "IncX3", "contig_3"),
    )

    edges = build_plasmid_network(hits)

    assert edges == ()


def test_write_plasmid_network(tmp_path: Path):
    hits = (
        _hit("G001", "IncFIB", "contig_2"),
        _hit("G002", "IncFIB", "contig_3"),
    )
    edges = build_plasmid_network(hits)
    output = tmp_path / "plasmid_network.tsv"

    write_plasmid_network(edges, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_a", "genome_b", "shared_replicons", "shared_count"]
    assert lines[1] == "G001\tG002\tIncFIB\t1"
