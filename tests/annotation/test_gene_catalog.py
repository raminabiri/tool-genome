from pathlib import Path

from modules.annotation.gene_catalog import (
    build_gene_catalog,
    parse_gff_genes,
    write_gene_catalog,
)
from modules.annotation.output_summary import AnnotationSummaryRow


def _write_gff3(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                (
                    "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\t"
                    "ID=g1;Name=6%2C7-dimethyl;locus_tag=g1;gene=nusB;"
                    "product=Transcription antitermination protein NusB"
                ),
                "contig1\tprodigal\tCDS\t100\t199\t.\t-\t0\tID=g2;locus_tag=g2;product=hypothetical protein",
                "contig1\ttrnascan\ttRNA\t200\t270\t.\t+\t0\tID=t1;locus_tag=t1;product=tRNA-Ala",
                "##FASTA",
                ">contig1",
                "ACGT",
            ]
        ),
        encoding="utf-8",
    )


def _row(genome_id: str, gff_path: Path) -> AnnotationSummaryRow:
    return AnnotationSummaryRow(
        genome_id=genome_id,
        tool="bakta",
        executed=True,
        returncode=0,
        valid=True,
        feature_counts={},
        protein_count=0,
        gff_path=gff_path,
        genbank_path=None,
        protein_path=None,
        nucleotide_path=None,
    )


def test_parse_gff_genes_extracts_cds_with_decoded_attributes(tmp_path: Path):
    gff = tmp_path / "genome.gff3"
    _write_gff3(gff)

    entries = parse_gff_genes("G001", gff)

    assert len(entries) == 2
    first = entries[0]
    assert first.genome_id == "G001"
    assert first.locus_tag == "g1"
    assert first.gene == "nusB"
    assert first.product == "Transcription antitermination protein NusB"
    assert first.start == 1 and first.end == 99 and first.strand == "+"


def test_parse_gff_genes_can_include_other_feature_types(tmp_path: Path):
    gff = tmp_path / "genome.gff3"
    _write_gff3(gff)

    entries = parse_gff_genes("G001", gff, feature_types=("CDS", "tRNA"))

    feature_types = {e.feature_type for e in entries}
    assert feature_types == {"CDS", "tRNA"}
    assert len(entries) == 3


def test_parse_gff_genes_missing_file_returns_empty():
    assert parse_gff_genes("G001", None) == ()


def test_build_and_write_gene_catalog_across_genomes(tmp_path: Path):
    gff_a = tmp_path / "a.gff3"
    gff_b = tmp_path / "b.gff3"
    _write_gff3(gff_a)
    _write_gff3(gff_b)

    rows = (_row("G001", gff_a), _row("G002", gff_b))
    catalog = build_gene_catalog(rows)

    assert len(catalog) == 4  # 2 CDS per genome x 2 genomes
    assert {e.genome_id for e in catalog} == {"G001", "G002"}

    output = tmp_path / "gene_catalog.tsv"
    write_gene_catalog(catalog, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "contig", "feature_type", "start", "end", "strand", "locus_tag", "gene", "product",
    ]
    assert len(lines) == 5  # header + 4 entries
