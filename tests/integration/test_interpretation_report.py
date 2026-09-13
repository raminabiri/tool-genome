from pathlib import Path

from modules.integration.cross_layer_association import CrossLayerAssociationResult
from modules.integration.data_model import IntegratedGenomeRow
from modules.integration.interpretation_report import build_interpretation_report, write_interpretation_report


def test_build_interpretation_report_summarizes_real_counts():
    rows = (
        IntegratedGenomeRow(genome_id="G001", amr_gene_count=2, plasmid_contig_count=1),
        IntegratedGenomeRow(genome_id="G002", amr_gene_count=0),
    )

    text = build_interpretation_report(rows, ())

    assert "2 genome(s)" in text
    assert "AMR genes present in: 1/2" in text
    assert "Plasmid replicon(s) present in: 1/2" in text


def test_build_interpretation_report_lists_significant_cross_layer_associations():
    rows = (IntegratedGenomeRow(genome_id="G001"),)
    cross_layer = (
        CrossLayerAssociationResult("amr", "plasmid", 2, 0, 0, 2, p_value=0.01),
        CrossLayerAssociationResult("virulence", "crispr", 1, 1, 1, 1, p_value=0.9),
    )

    text = build_interpretation_report(rows, cross_layer, significance_threshold=0.05)

    assert "amr <-> plasmid" in text
    assert "virulence <-> crispr" not in text


def test_build_interpretation_report_no_significant_associations():
    rows = (IntegratedGenomeRow(genome_id="G001"),)
    cross_layer = (CrossLayerAssociationResult("amr", "plasmid", 1, 1, 1, 1, p_value=0.9),)

    text = build_interpretation_report(rows, cross_layer)

    assert "No cross-layer associations significant" in text


def test_write_interpretation_report(tmp_path: Path):
    output = tmp_path / "report.txt"

    write_interpretation_report("hello world\n", output)

    assert output.read_text(encoding="utf-8") == "hello world\n"
