from pathlib import Path

import pytest

from modules.annotation.engine import AnnotationEngine, AnnotationEngineConfig


def test_engine_creates_prokka_plan_without_execution(tmp_path: Path):
    engine = AnnotationEngine(
        AnnotationEngineConfig("prokka", tmp_path / "out", cpus=4, organism="Helicobacter")
    )
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    assert plan.gate.allowed is True
    assert plan.tool.name == "prokka"
    assert plan.output_dir == tmp_path / "out" / "G001"
    assert plan.command[0] == "prokka"
    assert "--cpus" in plan.command
    assert "--genus" in plan.command


def test_engine_wraps_command_in_conda_env_when_configured(tmp_path: Path):
    engine = AnnotationEngine(
        AnnotationEngineConfig("prokka", tmp_path / "out", conda_env="genomepipe_tools")
    )
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")
    assert "prokka" in plan.command


def test_engine_includes_bakta_database_and_genus_when_configured(tmp_path: Path):
    db_path = tmp_path / "bakta_db"
    engine = AnnotationEngine(
        AnnotationEngineConfig(
            "bakta", tmp_path / "out", organism="Escherichia", database=db_path
        )
    )
    plan = engine.plan("G003", tmp_path / "G003.fasta", qc_passed=True)

    assert plan.command[0] == "bakta"
    assert "--db" in plan.command
    assert str(db_path) in plan.command
    assert "--genus" in plan.command
    assert "Escherichia" in plan.command


def test_engine_bakta_defaults_to_keep_contig_headers(tmp_path: Path):
    # Without this, Bakta renames contigs to its own scheme, breaking
    # anything that cross-references "contig" between annotation output
    # and BLAST-based screens run against the same standardized FASTA
    # (found via a real toxin-antitoxin pairing run producing zero pairs
    # that should have matched).
    engine = AnnotationEngine(AnnotationEngineConfig("bakta", tmp_path / "out"))
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)
    assert "--keep-contig-headers" in plan.command


def test_engine_bakta_keep_contig_headers_can_be_disabled(tmp_path: Path):
    engine = AnnotationEngine(
        AnnotationEngineConfig("bakta", tmp_path / "out", keep_contig_headers=False)
    )
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)
    assert "--keep-contig-headers" not in plan.command


def test_engine_prokka_defaults_to_compliant_mode(tmp_path: Path):
    # Prokka enforces a <=37-char contig ID limit and fails on any genome_id
    # long enough to cross it (real accession-derived ids like
    # "GCA_000011725.1_ASM1172v1_genomic" do); --compliant is Prokka's own
    # fix (it renames contigs itself) and should be on unless disabled.
    engine = AnnotationEngine(AnnotationEngineConfig("prokka", tmp_path / "out"))
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    assert "--compliant" in plan.command


def test_engine_prokka_compliant_can_be_disabled(tmp_path: Path):
    engine = AnnotationEngine(AnnotationEngineConfig("prokka", tmp_path / "out", compliant=False))
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    assert "--compliant" not in plan.command


def test_engine_splits_organism_into_genus_and_species(tmp_path: Path):
    engine = AnnotationEngine(
        AnnotationEngineConfig("prokka", tmp_path / "out", organism="Helicobacter pylori")
    )
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    genus_idx = plan.command.index("--genus")
    assert plan.command[genus_idx + 1] == "Helicobacter"
    species_idx = plan.command.index("--species")
    assert plan.command[species_idx + 1] == "pylori"


def test_engine_organism_without_species_omits_species_flag(tmp_path: Path):
    engine = AnnotationEngine(
        AnnotationEngineConfig("bakta", tmp_path / "out", organism="Helicobacter")
    )
    plan = engine.plan("G001", tmp_path / "G001.fasta", qc_passed=True)

    assert "--species" not in plan.command


def test_engine_blocks_failed_qc(tmp_path: Path):
    engine = AnnotationEngine(AnnotationEngineConfig("bakta", tmp_path / "out"))
    plan = engine.plan("G002", tmp_path / "G002.fasta", qc_passed=False)
    assert plan.gate.allowed is False
    assert "failed QC" in plan.gate.reason


def test_invalid_cpus_rejected(tmp_path: Path):
    with pytest.raises(ValueError):
        AnnotationEngine(AnnotationEngineConfig("prokka", tmp_path, cpus=0))


def test_unknown_tool_rejected(tmp_path: Path):
    with pytest.raises(ValueError):
        AnnotationEngine(AnnotationEngineConfig("unknown", tmp_path))
