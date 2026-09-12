from pathlib import Path

from modules.annotation.gene_catalog import GeneCatalogEntry
from modules.plasmid_hgt.hgt_detection import (
    detect_hgt_candidates,
    gc_content,
    load_contig_sequences,
    write_hgt_candidates,
)


def test_gc_content_computes_percentage():
    assert gc_content("GGCC") == 100.0
    assert gc_content("AATT") == 0.0
    assert gc_content("ATGC") == 50.0


def test_gc_content_empty_sequence_returns_zero():
    assert gc_content("") == 0.0


def test_load_contig_sequences_parses_multi_record_fasta(tmp_path: Path):
    fasta = tmp_path / "genome.fna"
    fasta.write_text(">contig_1 description\nATGC\nGGCC\n>contig_2\nAATT\n", encoding="utf-8")

    sequences = load_contig_sequences(fasta)

    assert sequences == {"contig_1": "ATGCGGCC", "contig_2": "AATT"}


def test_detect_hgt_candidates_flags_outlier_gene():
    # Most genes ~50% GC, one gene is nearly all G/C -- a real compositional
    # outlier by construction, mirroring what a genuinely foreign gene
    # (different codon usage/GC) would look like against a native genome.
    catalog = tuple(
        GeneCatalogEntry("G001", "contig_1", "CDS", i * 20 + 1, i * 20 + 20, "+", f"G001_{i:05d}", "", "")
        for i in range(10)
    )
    normal_seq = "ATGC" * 5  # 50% GC, 20bp
    outlier_seq = "GCGC" * 5  # 100% GC, 20bp
    sequence = "".join(normal_seq for _ in range(9)) + outlier_seq
    contig_sequences = {"G001": {"contig_1": sequence}}

    candidates = detect_hgt_candidates(catalog, contig_sequences, min_abs_zscore=1.5)

    assert len(candidates) == 1
    assert candidates[0].locus_tag == "G001_00009"
    assert candidates[0].gc_content == 100.0
    assert candidates[0].z_score > 0


def test_detect_hgt_candidates_no_threshold_reports_everything():
    catalog = tuple(
        GeneCatalogEntry("G001", "contig_1", "CDS", i * 20 + 1, i * 20 + 20, "+", f"G001_{i:05d}", "", "")
        for i in range(3)
    )
    # Three genes with genuinely different GC% (0%, 50%, 100%) so a
    # non-zero standard deviation exists to compute z-scores against.
    sequence = ("ATAT" * 5) + ("ATGC" * 5) + ("GCGC" * 5)
    contig_sequences = {"G001": {"contig_1": sequence}}

    candidates = detect_hgt_candidates(catalog, contig_sequences)

    assert len(candidates) == 3


def test_detect_hgt_candidates_skips_genome_with_too_few_genes():
    catalog = (GeneCatalogEntry("G001", "contig_1", "CDS", 1, 20, "+", "G001_00001", "", ""),)
    contig_sequences = {"G001": {"contig_1": "ATGC" * 5}}

    candidates = detect_hgt_candidates(catalog, contig_sequences)

    assert candidates == ()


def test_detect_hgt_candidates_missing_sequence_skipped():
    catalog = (GeneCatalogEntry("G001", "contig_missing", "CDS", 1, 20, "+", "G001_00001", "", ""),)

    candidates = detect_hgt_candidates(catalog, {"G001": {}})

    assert candidates == ()


def test_write_hgt_candidates(tmp_path: Path):
    catalog = tuple(
        GeneCatalogEntry("G001", "contig_1", "CDS", i * 20 + 1, i * 20 + 20, "+", f"G001_{i:05d}", "", "")
        for i in range(3)
    )
    sequence = ("ATAT" * 5) + ("ATGC" * 5) + ("GCGC" * 5)
    contig_sequences = {"G001": {"contig_1": sequence}}
    candidates = detect_hgt_candidates(catalog, contig_sequences)
    output = tmp_path / "hgt_candidates.tsv"

    write_hgt_candidates(candidates, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "locus_tag", "contig", "gc_content", "genome_mean_gc", "z_score",
    ]
    assert len(lines) == 4  # header + 3 genes
