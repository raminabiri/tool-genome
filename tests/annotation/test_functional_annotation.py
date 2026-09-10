from pathlib import Path

from modules.annotation.functional_annotation import (
    build_functional_annotations,
    parse_gff_functional_annotations,
    write_functional_annotations,
)
from modules.annotation.output_summary import AnnotationSummaryRow


def _write_bakta_style_gff3(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                (
                    "contig1\tbakta\tCDS\t1\t99\t.\t+\t0\t"
                    "ID=g1;locus_tag=g1;gene=nusB;product=NusB protein;"
                    "Dbxref=COG:COG0781,COG:K,GO:0003723,GO:0005829,KEGG:K03625,RefSeq:WP_1"
                ),
                "##FASTA",
                ">contig1",
                "ACGT",
            ]
        ),
        encoding="utf-8",
    )


def _write_prokka_style_gff(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                (
                    "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\t"
                    "ID=g1;locus_tag=g1;gene=nusB;db_xref=COG:COG0781;product=NusB protein"
                ),
                "##FASTA",
                ">contig1",
                "ACGT",
            ]
        ),
        encoding="utf-8",
    )


def test_extracts_cog_go_kegg_from_bakta_style_dbxref(tmp_path: Path):
    gff = tmp_path / "genome.gff3"
    _write_bakta_style_gff3(gff)

    entries = parse_gff_functional_annotations("G001", gff)

    assert len(entries) == 1
    entry = entries[0]
    assert entry.cog == ("COG0781", "K")
    assert entry.go == ("0003723", "0005829")
    assert entry.kegg == ("K03625",)


def test_extracts_cog_only_from_prokka_style_db_xref(tmp_path: Path):
    gff = tmp_path / "genome.gff"
    _write_prokka_style_gff(gff)

    entries = parse_gff_functional_annotations("G001", gff)

    assert len(entries) == 1
    entry = entries[0]
    assert entry.cog == ("COG0781",)
    assert entry.go == ()
    assert entry.kegg == ()


def test_missing_dbxref_yields_empty_tuples(tmp_path: Path):
    gff = tmp_path / "genome.gff"
    gff.write_text(
        "##gff-version 3\ncontig1\tx\tCDS\t1\t10\t.\t+\t0\tID=g1;locus_tag=g1\n",
        encoding="utf-8",
    )
    entries = parse_gff_functional_annotations("G001", gff)
    assert entries[0].cog == () and entries[0].go == () and entries[0].kegg == ()


def test_build_and_write_across_genomes(tmp_path: Path):
    gff = tmp_path / "genome.gff3"
    _write_bakta_style_gff3(gff)

    row = AnnotationSummaryRow(
        genome_id="G001",
        tool="bakta",
        executed=True,
        returncode=0,
        valid=True,
        feature_counts={},
        protein_count=0,
        gff_path=gff,
        genbank_path=None,
        protein_path=None,
        nucleotide_path=None,
    )

    entries = build_functional_annotations((row,))
    assert len(entries) == 1

    output = tmp_path / "functional_annotation.tsv"
    write_functional_annotations(entries, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "locus_tag", "gene", "product", "cog", "go", "kegg"]
    assert lines[1].split("\t")[0] == "G001"
    assert "COG0781,K" in lines[1]
