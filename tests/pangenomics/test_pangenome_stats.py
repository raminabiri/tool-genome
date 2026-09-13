from pathlib import Path

from modules.pangenomics.pangenome_stats import (
    parse_summary_statistics,
    render_pangenome_stats_svg,
    write_pangenome_stats,
)

# Real Panaroo output, captured from an actual run on 4 real H. pylori
# genomes' Bakta GFF3 annotations -- not hand-typed.
REAL_SUMMARY_STATISTICS = (
    "Core genes\t(99% <= strains <= 100%)\t1309\n"
    "Soft core genes\t(95% <= strains < 99%)\t0\n"
    "Shell genes\t(15% <= strains < 95%)\t510\n"
    "Cloud genes\t(0% <= strains < 15%)\t0\n"
    "Total genes\t(0% <= strains <= 100%)\t1819"
)


def test_parse_summary_statistics_real_output(tmp_path: Path):
    path = tmp_path / "summary_statistics.txt"
    path.write_text(REAL_SUMMARY_STATISTICS, encoding="utf-8")

    stats = parse_summary_statistics(path)

    assert stats is not None
    assert stats.core_genes == 1309
    assert stats.soft_core_genes == 0
    assert stats.shell_genes == 510
    assert stats.cloud_genes == 0
    assert stats.total_genes == 1819


def test_parse_summary_statistics_missing_file_returns_none():
    assert parse_summary_statistics(None) is None


def test_write_pangenome_stats(tmp_path: Path):
    path = tmp_path / "summary_statistics.txt"
    path.write_text(REAL_SUMMARY_STATISTICS, encoding="utf-8")
    stats = parse_summary_statistics(path)

    output = tmp_path / "pangenome_stats.tsv"
    write_pangenome_stats(stats, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["core_genes", "soft_core_genes", "shell_genes", "cloud_genes", "total_genes"]
    assert lines[1].split("\t") == ["1309", "0", "510", "0", "1819"]


def test_render_pangenome_stats_svg(tmp_path: Path):
    path = tmp_path / "summary_statistics.txt"
    path.write_text(REAL_SUMMARY_STATISTICS, encoding="utf-8")
    stats = parse_summary_statistics(path)

    output = tmp_path / "pangenome_stats.svg"
    render_pangenome_stats_svg(stats, output)

    content = output.read_text(encoding="utf-8")
    assert content.startswith("<svg")
    assert "Core" in content
    assert "1309" in content
    assert "Shell" in content
    assert "510" in content
