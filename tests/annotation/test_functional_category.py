from modules.annotation.functional_annotation import FunctionalAnnotationEntry
from modules.annotation.functional_category import (
    build_functional_category_summaries,
    summarize_functional_categories,
    write_functional_category_summary,
)


def _entry(genome_id: str, cog: tuple[str, ...]) -> FunctionalAnnotationEntry:
    return FunctionalAnnotationEntry(
        genome_id=genome_id,
        locus_tag="g1",
        gene="geneA",
        product="productA",
        cog=cog,
        go=(),
        kegg=(),
    )


def test_summarize_counts_category_letters_not_cog_ids():
    entries = (
        _entry("G001", ("COG0781", "K")),
        _entry("G001", ("COG0054", "H")),
        _entry("G001", ()),
    )

    summary = summarize_functional_categories("G001", entries)

    assert summary.total_genes == 3
    assert summary.genes_with_category == 2
    assert summary.category_counts == {"K": 1, "H": 1}


def test_build_summaries_groups_by_genome():
    entries = (
        _entry("G001", ("COG0781", "K")),
        _entry("G002", ("COG0054", "H")),
        _entry("G002", ("COG0781", "K")),
    )

    summaries = build_functional_category_summaries(entries)
    by_id = {s.genome_id: s for s in summaries}

    assert by_id["G001"].total_genes == 1
    assert by_id["G002"].total_genes == 2
    assert by_id["G002"].category_counts == {"H": 1, "K": 1}


def test_write_functional_category_summary_has_all_category_columns(tmp_path):
    summary = summarize_functional_categories("G001", (_entry("G001", ("COG0781", "K")),))
    output = tmp_path / "functional_category.tsv"

    write_functional_category_summary((summary,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert header[:3] == ["genome_id", "total_genes", "genes_with_category"]
    assert "K" in header
    assert len(header) == 3 + 25  # 25 standard COG categories
