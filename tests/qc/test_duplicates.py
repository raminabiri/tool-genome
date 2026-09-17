from pathlib import Path

from modules.qc.checksums import sha256_file
from modules.qc.duplicates import (
    find_duplicate_files_by_size,
    find_duplicate_genome_ids,
    find_paired_accession_duplicates,
    select_non_redundant_genome_ids,
)
from modules.qc.input_manager import GenomeInput


def test_duplicate_ids_are_reported(tmp_path: Path):
    genomes = (
        GenomeInput(tmp_path / "a.fasta", "same"),
        GenomeInput(tmp_path / "nested" / "a.fasta", "same"),
    )
    assert find_duplicate_genome_ids(genomes) == ("same",)


def test_same_size_is_only_a_candidate(tmp_path: Path):
    a = tmp_path / "a.fasta"
    b = tmp_path / "b.fasta"
    a.write_text(">a\nAAAA\n")
    b.write_text(">b\nTTTT\n")
    groups = find_duplicate_files_by_size((GenomeInput(a, "a"), GenomeInput(b, "b")))
    assert len(groups) == 1
    assert sha256_file(a) != sha256_file(b)


def _genome(tmp_path: Path, genome_id: str) -> GenomeInput:
    return GenomeInput(tmp_path / f"{genome_id}.fna", genome_id)


def test_find_paired_accession_duplicates_matches_real_ncbi_naming(tmp_path: Path):
    genomes = (
        _genome(tmp_path, "GCA_000008525.1_ASM852v1_genomic"),
        _genome(tmp_path, "GCF_000008525.1_ASM852v1_genomic"),
        _genome(tmp_path, "GCA_000013245.1_ASM1324v1_genomic"),  # unpaired, no GCF counterpart
    )

    pairs = find_paired_accession_duplicates(genomes)

    assert pairs == (
        ("GCA_000008525.1_ASM852v1_genomic", "GCF_000008525.1_ASM852v1_genomic"),
    )


def test_find_paired_accession_duplicates_ignores_non_ncbi_ids(tmp_path: Path):
    genomes = (_genome(tmp_path, "g1"), _genome(tmp_path, "g2"))
    assert find_paired_accession_duplicates(genomes) == ()


def test_select_non_redundant_genome_ids_prefers_refseq(tmp_path: Path):
    genomes = (
        _genome(tmp_path, "GCA_000008525.1_ASM852v1_genomic"),
        _genome(tmp_path, "GCF_000008525.1_ASM852v1_genomic"),
        _genome(tmp_path, "GCA_000013245.1_ASM1324v1_genomic"),
    )

    kept = select_non_redundant_genome_ids(genomes)

    assert kept == (
        "GCF_000008525.1_ASM852v1_genomic",
        "GCA_000013245.1_ASM1324v1_genomic",
    )


def test_select_non_redundant_genome_ids_falls_back_when_no_refseq_copy(tmp_path: Path):
    genomes = (
        _genome(tmp_path, "GCA_000008525.1_ASM852v1_genomic"),
        _genome(tmp_path, "GCA_000008525.1_alt_name_genomic"),
    )

    kept = select_non_redundant_genome_ids(genomes)

    # neither is GCF, so the lexicographically-first genome_id is kept
    assert kept == ("GCA_000008525.1_ASM852v1_genomic",)
