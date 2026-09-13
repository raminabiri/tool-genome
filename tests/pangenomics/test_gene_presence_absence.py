from pathlib import Path

from modules.pangenomics.gene_presence_absence import (
    CATEGORY_CLOUD,
    CATEGORY_CORE,
    CATEGORY_SHELL,
    classify_pangenome_genes,
    find_unique_genes,
    parse_presence_absence_rtab,
    write_gene_classifications,
    write_unique_genes,
)

# Real Panaroo Rtab rows, captured from an actual run on 4 real
# H. pylori genomes' Bakta GFF3 annotations -- not hand-typed. adhE is
# present in all 4 (core); group_756 in 3 of 4 (shell, 75%); group_765
# in exactly 1 (unique -- 25% with only 4 genomes, which is >= the real
# 15% shell/cloud boundary, so it's real "shell" here, not "cloud";
# with n=4 there just aren't enough genomes for any single-genome gene
# to mathematically fall under 15%).
REAL_RTAB = (
    "Gene\tGCA_000008525.1_ASM852v1_genomic\tGCA_000011725.1_ASM1172v1_genomic\t"
    "GCA_000013245.1_ASM1324v1_genomic\tGCA_000020245.1_ASM2024v1_genomic\n"
    "adhE\t1\t1\t1\t1\n"
    "group_756\t1\t1\t1\t0\n"
    "group_765\t1\t0\t0\t0\n"
)


def test_parse_presence_absence_rtab_real_format(tmp_path: Path):
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(REAL_RTAB, encoding="utf-8")

    matrix = parse_presence_absence_rtab(path)

    assert matrix is not None
    assert matrix.genome_ids == (
        "GCA_000008525.1_ASM852v1_genomic", "GCA_000011725.1_ASM1172v1_genomic",
        "GCA_000013245.1_ASM1324v1_genomic", "GCA_000020245.1_ASM2024v1_genomic",
    )
    assert matrix.genes["adhE"]["GCA_000008525.1_ASM852v1_genomic"] is True
    assert matrix.genes["group_756"]["GCA_000020245.1_ASM2024v1_genomic"] is False


def test_parse_presence_absence_rtab_missing_file_returns_none():
    assert parse_presence_absence_rtab(None) is None


def test_parse_presence_absence_rtab_normalizes_genome_id_column(tmp_path: Path):
    # Real behavior: Panaroo names matrix columns after the input GFF3
    # file's stem, which for this pipeline's own annotation output is
    # always "genome_<genome_id>" (Phase 3's real filename convention),
    # confirmed via a real run_existing_project + Panaroo end-to-end test.
    rtab = (
        "Gene\tgenome_GCA_000008525.1_ASM852v1_genomic\tgenome_GCA_000011725.1_ASM1172v1_genomic\n"
        "adhE\t1\t1\n"
    )
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(rtab, encoding="utf-8")
    mapping = {
        "genome_GCA_000008525.1_ASM852v1_genomic": "GCA_000008525.1_ASM852v1_genomic",
        "genome_GCA_000011725.1_ASM1172v1_genomic": "GCA_000011725.1_ASM1172v1_genomic",
    }

    matrix = parse_presence_absence_rtab(path, genome_id_by_column=mapping)

    assert matrix.genome_ids == ("GCA_000008525.1_ASM852v1_genomic", "GCA_000011725.1_ASM1172v1_genomic")
    assert matrix.genes["adhE"]["GCA_000008525.1_ASM852v1_genomic"] is True


def test_parse_presence_absence_rtab_unmapped_column_kept_as_is(tmp_path: Path):
    rtab = "Gene\tunmapped_col\nadhE\t1\n"
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(rtab, encoding="utf-8")

    matrix = parse_presence_absence_rtab(path, genome_id_by_column={})

    assert matrix.genome_ids == ("unmapped_col",)


def test_classify_pangenome_genes_real_data(tmp_path: Path):
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(REAL_RTAB, encoding="utf-8")
    matrix = parse_presence_absence_rtab(path)

    classifications = classify_pangenome_genes(matrix)

    by_gene = {c.gene: c for c in classifications}
    assert by_gene["adhE"].category == CATEGORY_CORE
    assert by_gene["adhE"].genome_count == 4
    assert by_gene["group_756"].category == CATEGORY_SHELL
    assert by_gene["group_756"].presence_fraction == 0.75
    assert by_gene["group_765"].category == CATEGORY_SHELL
    assert by_gene["group_765"].genome_count == 1
    assert by_gene["group_765"].presence_fraction == 0.25


def test_classify_pangenome_genes_cloud_category_needs_enough_genomes(tmp_path: Path):
    # The real 4-genome fixture above can't reach the cloud band (a
    # single-genome gene is already 25% >= the 15% cloud/shell boundary)
    # -- this synthetic 10-genome matrix demonstrates the boundary itself
    # is applied correctly once there are enough genomes for 1/n < 15%.
    header = "Gene\t" + "\t".join(f"G{i}" for i in range(10))
    row = "singleton\t1\t" + "\t".join("0" for _ in range(9))
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(header + "\n" + row + "\n", encoding="utf-8")
    matrix = parse_presence_absence_rtab(path)

    classifications = classify_pangenome_genes(matrix)

    assert classifications[0].category == CATEGORY_CLOUD
    assert classifications[0].presence_fraction == 0.1


def test_find_unique_genes_real_data(tmp_path: Path):
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(REAL_RTAB, encoding="utf-8")
    matrix = parse_presence_absence_rtab(path)

    unique = find_unique_genes(matrix)

    assert unique == (("group_765", "GCA_000008525.1_ASM852v1_genomic"),)


def test_write_gene_classifications(tmp_path: Path):
    path = tmp_path / "gene_presence_absence.Rtab"
    path.write_text(REAL_RTAB, encoding="utf-8")
    matrix = parse_presence_absence_rtab(path)
    classifications = classify_pangenome_genes(matrix)

    output = tmp_path / "gene_classifications.tsv"
    write_gene_classifications(classifications, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["gene", "category", "genome_count", "presence_fraction"]
    assert len(lines) == 4  # header + 3 genes


def test_write_unique_genes(tmp_path: Path):
    output = tmp_path / "unique_genes.tsv"
    write_unique_genes((("group_765", "G001"),), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "gene\tgenome_id"
    assert lines[1] == "group_765\tG001"
