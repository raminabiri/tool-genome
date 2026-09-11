from pathlib import Path

from modules.qc.input_manager import GenomeInput, GenomeInputManager, select_genomes_by_ids


def test_discovers_supported_genome_files(tmp_path: Path):
    (tmp_path / "a.fasta").write_text(">a\nATGC\n")
    (tmp_path / "b.fna").write_text(">b\nATGC\n")
    (tmp_path / "notes.txt").write_text("ignore")
    genomes = GenomeInputManager(tmp_path).discover()
    assert [g.genome_id for g in genomes] == ["a", "b"]


def test_missing_root_is_empty(tmp_path: Path):
    genomes = GenomeInputManager(tmp_path / "missing").discover()
    assert genomes == ()


def test_empty_file_is_reported(tmp_path: Path):
    (tmp_path / "empty.fasta").touch()
    errors = GenomeInputManager(tmp_path).validate()
    assert any("Empty genome file" in error for error in errors)


def _genome(genome_id: str) -> GenomeInput:
    return GenomeInput(path=Path(f"/genomes/{genome_id}.fna"), genome_id=genome_id)


def test_select_genomes_by_ids_exact_match():
    genomes = (_genome("GCA_1"), _genome("GCA_2"), _genome("GCA_3"))
    result = select_genomes_by_ids(genomes, ("GCA_2",))
    assert [g.genome_id for g in result.selected] == ["GCA_2"]
    assert result.missing == ()


def test_select_genomes_by_ids_is_case_insensitive():
    genomes = (_genome("GCA_1"),)
    result = select_genomes_by_ids(genomes, ("gca_1",))
    assert [g.genome_id for g in result.selected] == ["GCA_1"]


def test_select_genomes_by_ids_prefix_match():
    # A real, typed-by-hand accession like "GCA_000011725.1" should match
    # a real filename stem like "GCA_000011725.1_ASM1172v1_genomic"
    # without requiring the exact assembly-name suffix.
    genomes = (_genome("GCA_000011725.1_ASM1172v1_genomic"),)
    result = select_genomes_by_ids(genomes, ("GCA_000011725.1",))
    assert [g.genome_id for g in result.selected] == ["GCA_000011725.1_ASM1172v1_genomic"]
    assert result.missing == ()


def test_select_genomes_by_ids_reports_missing():
    genomes = (_genome("GCA_1"),)
    result = select_genomes_by_ids(genomes, ("GCA_1", "GCA_does_not_exist"))
    assert [g.genome_id for g in result.selected] == ["GCA_1"]
    assert result.missing == ("GCA_does_not_exist",)


def test_select_genomes_by_ids_preserves_requested_order():
    genomes = (_genome("GCA_1"), _genome("GCA_2"), _genome("GCA_3"))
    result = select_genomes_by_ids(genomes, ("GCA_3", "GCA_1"))
    assert [g.genome_id for g in result.selected] == ["GCA_3", "GCA_1"]
