from pathlib import Path

from modules.qc.assembly_classification import (
    LEVEL_COMPLETE,
    LEVEL_CONTIG,
    LEVEL_DRAFT_UNSPECIFIED,
    LEVEL_SCAFFOLD,
    LEVEL_UNCLASSIFIED,
    classify_assembly,
    classify_genomes,
    genome_ids_by_level,
    summarize_by_level,
)


def test_classify_complete_genome_real_header(tmp_path: Path):
    # Real header, captured from GCA_000008525.1's actual NCBI deposit.
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">AE000511.1 Helicobacter pylori 26695, complete genome\nACGT\n", encoding="utf-8")

    result = classify_assembly("g1", fasta)

    assert result.level == LEVEL_COMPLETE


def test_classify_complete_genome_with_plasmid_real_header(tmp_path: Path):
    # Real header, captured from GCA_000013245.1's actual NCBI deposit:
    # chromosome + plasmid, two records, both "complete". Only the first
    # record is read (real per-file submissions are self-consistent).
    fasta = tmp_path / "g2.fna"
    fasta.write_text(
        ">CP000241.1 Helicobacter pylori HPAG1, complete genome\nACGT\n"
        ">CP000242.1 Helicobacter pylori HPAG1 plasmid pHPAG1, complete sequence\nACGT\n",
        encoding="utf-8",
    )

    result = classify_assembly("g2", fasta)

    assert result.level == LEVEL_COMPLETE


def test_classify_scaffold_real_header(tmp_path: Path):
    # Real header, captured from a real scaffold-level H. pylori assembly
    # (GCF_000730525.1).
    fasta = tmp_path / "g3.fna"
    fasta.write_text(
        ">NZ_JOKW01000001.1 Helicobacter pylori strain Col2025 scaffold13, whole genome shotgun sequence\nACGT\n",
        encoding="utf-8",
    )

    result = classify_assembly("g3", fasta)

    assert result.level == LEVEL_SCAFFOLD


def test_classify_contig_real_header(tmp_path: Path):
    # Real header, captured from a real contig-level H. pylori assembly
    # (GCF_000258825.1).
    fasta = tmp_path / "g4.fna"
    fasta.write_text(
        ">NZ_AIHW01000001.1 Helicobacter pylori strain HP2RS Contig1, whole genome shotgun sequence\nACGT\n",
        encoding="utf-8",
    )

    result = classify_assembly("g4", fasta)

    assert result.level == LEVEL_CONTIG


def test_classify_wgs_without_scaffold_or_contig_word_is_draft_unspecified(tmp_path: Path):
    fasta = tmp_path / "g5.fna"
    fasta.write_text(
        ">NODE_1 some assembly, whole genome shotgun sequence\nACGT\n", encoding="utf-8",
    )

    result = classify_assembly("g5", fasta)

    assert result.level == LEVEL_DRAFT_UNSPECIFIED


def test_classify_no_recognizable_pattern_is_unclassified(tmp_path: Path):
    fasta = tmp_path / "g6.fna"
    fasta.write_text(">some_local_id no useful description\nACGT\n", encoding="utf-8")

    result = classify_assembly("g6", fasta)

    assert result.level == LEVEL_UNCLASSIFIED


def test_classify_only_reads_first_header(tmp_path: Path):
    # A contrived (non-real) file where the first record says complete
    # but a later one says WGS -- verifies the documented performance
    # optimization (only the first header is read) actually behaves that
    # way, rather than silently scanning the whole file.
    fasta = tmp_path / "g8.fna"
    fasta.write_text(
        ">acc1 X, complete genome\nACGT\n"
        ">acc2 X contig5, whole genome shotgun sequence\nACGT\n",
        encoding="utf-8",
    )

    result = classify_assembly("g8", fasta)

    assert result.level == LEVEL_COMPLETE


def test_classify_is_case_insensitive(tmp_path: Path):
    fasta = tmp_path / "g7.fna"
    fasta.write_text(">acc1 Some Organism, COMPLETE GENOME\nACGT\n", encoding="utf-8")

    result = classify_assembly("g7", fasta)

    assert result.level == LEVEL_COMPLETE


def test_summarize_by_level(tmp_path: Path):
    complete = tmp_path / "complete.fna"
    complete.write_text(">acc1 X, complete genome\nACGT\n", encoding="utf-8")
    scaffold = tmp_path / "scaffold.fna"
    scaffold.write_text(">acc2 X scaffold1, whole genome shotgun sequence\nACGT\n", encoding="utf-8")

    class FakeGenome:
        def __init__(self, genome_id, path):
            self.genome_id = genome_id
            self.path = path

    classifications = classify_genomes((FakeGenome("g1", complete), FakeGenome("g2", scaffold)))
    summary = summarize_by_level(classifications)

    assert summary == {LEVEL_COMPLETE: 1, LEVEL_SCAFFOLD: 1}
    assert genome_ids_by_level(classifications, LEVEL_COMPLETE) == ("g1",)
