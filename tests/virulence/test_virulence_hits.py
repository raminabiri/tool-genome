from pathlib import Path

from modules.virulence.hits import (
    build_virulence_gene_matrix,
    build_virulence_report,
    parse_vfdb_tsv,
    write_virulence_gene_matrix,
    write_virulence_hits,
    write_virulence_report,
)

HEADER = "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE"


def _row(gene: str, product: str) -> str:
    return f"g.fna\tcontig1\t1\t100\t+\t{gene}\t1-100/100\t===\t0/0\t100.00\t97.50\tvfdb\tACC1\t{product}\t"


def test_parse_vfdb_tsv_extracts_vf_name_and_class(tmp_path: Path):
    tsv = tmp_path / "G001.vfdb.tsv"
    product = "(cagA) cag T4SS translocated effector CagA [CagA (VF0059) - Effector delivery system (VFC0086)] [Helicobacter pylori 26695]"
    tsv.write_text(HEADER + "\n" + _row("cagA", product) + "\n", encoding="utf-8")

    hits = parse_vfdb_tsv("G001", tsv)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.gene_symbol == "cagA"
    assert hit.virulence_factor == "CagA"
    assert hit.virulence_factor_id == "VF0059"
    assert hit.virulence_class == "Effector delivery system"
    assert hit.virulence_class_id == "VFC0086"
    assert hit.percent_identity == 97.5
    assert hit.contig == "contig1"


def test_parse_vfdb_tsv_handles_product_without_brackets(tmp_path: Path):
    tsv = tmp_path / "G001.vfdb.tsv"
    tsv.write_text(HEADER + "\n" + _row("x", "some product with no brackets") + "\n", encoding="utf-8")

    hits = parse_vfdb_tsv("G001", tsv)
    assert hits[0].virulence_factor == ""
    assert hits[0].virulence_class == ""


def test_parse_vfdb_tsv_missing_file_returns_empty():
    assert parse_vfdb_tsv("G001", None) == ()


def test_build_virulence_gene_matrix_and_write(tmp_path: Path):
    tsv = tmp_path / "G001.vfdb.tsv"
    product = "(vacA) vacuolating cytotoxin [VacA (VF0058) - Exotoxin (VFC0235)] [Helicobacter pylori 26695]"
    tsv.write_text(HEADER + "\n" + _row("vacA", product) + "\n", encoding="utf-8")
    hits = parse_vfdb_tsv("G001", tsv)

    matrix = build_virulence_gene_matrix(hits)
    assert matrix == {"G001": {"vacA": True}}

    output = tmp_path / "matrix.tsv"
    write_virulence_gene_matrix(matrix, ("G001", "G002"), output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "genome_id\tvacA"
    assert lines[1] == "G001\t1"
    assert lines[2] == "G002\t0"


def test_build_and_write_virulence_report(tmp_path: Path):
    tsv = tmp_path / "G001.vfdb.tsv"
    product = "(cagA) effector [CagA (VF0059) - Effector delivery system (VFC0086)] [x]"
    tsv.write_text(HEADER + "\n" + _row("cagA", product) + "\n", encoding="utf-8")
    hits = parse_vfdb_tsv("G001", tsv)

    report = build_virulence_report(hits, ("G001", "G002"))
    assert len(report) == 2
    g1 = next(r for r in report if r.genome_id == "G001")
    assert g1.total_genes == 1
    assert g1.virulence_classes == ("Effector delivery system",)
    g2 = next(r for r in report if r.genome_id == "G002")
    assert g2.total_genes == 0

    output = tmp_path / "report.tsv"
    write_virulence_report(report, output)
    write_virulence_hits(hits, tmp_path / "hits.tsv")
    assert (tmp_path / "hits.tsv").exists()
    assert "Effector delivery system" in output.read_text(encoding="utf-8")
