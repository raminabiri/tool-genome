from pathlib import Path

from modules.integration.cross_layer_association import (
    cross_layer_associations,
    write_cross_layer_associations,
)
from modules.integration.data_model import IntegratedGenomeRow


def _row(genome_id: str, amr: int = 0, plasmid_contigs: int = 0) -> IntegratedGenomeRow:
    return IntegratedGenomeRow(genome_id=genome_id, amr_gene_count=amr, plasmid_contig_count=plasmid_contigs)


def test_cross_layer_associations_finds_real_correlation():
    # AMR and plasmid presence perfectly correlated across 4 genomes.
    rows = (
        _row("G001", amr=2, plasmid_contigs=1),
        _row("G002", amr=3, plasmid_contigs=2),
        _row("G003", amr=0, plasmid_contigs=0),
        _row("G004", amr=0, plasmid_contigs=0),
    )

    results = cross_layer_associations(rows)

    by_pair = {(r.layer_a, r.layer_b): r for r in results}
    amr_plasmid = by_pair[("amr", "plasmid")]
    assert amr_plasmid.both_present == 2
    assert amr_plasmid.neither_present == 2
    assert amr_plasmid.only_a_present == 0
    assert amr_plasmid.only_b_present == 0
    assert amr_plasmid.p_value < 0.5


def test_cross_layer_associations_covers_all_unique_pairs():
    rows = (_row("G001"),)

    results = cross_layer_associations(rows)

    # C(7, 2) = 21 unique unordered layer pairs from the 7 real layers.
    assert len(results) == 21
    pairs = {(r.layer_a, r.layer_b) for r in results}
    assert len(pairs) == len(results)  # no duplicate/reversed pairs


def test_cross_layer_associations_empty_rows():
    results = cross_layer_associations(())

    assert len(results) == 21
    assert all(r.both_present == 0 for r in results)


def test_write_cross_layer_associations(tmp_path: Path):
    rows = (_row("G001", amr=1, plasmid_contigs=1), _row("G002"))
    results = cross_layer_associations(rows)
    output = tmp_path / "cross_layer.tsv"

    write_cross_layer_associations(results, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "layer_a", "layer_b", "both_present", "only_a_present", "only_b_present", "neither_present", "p_value",
    ]
    assert len(lines) == 22  # header + 21 pairs
