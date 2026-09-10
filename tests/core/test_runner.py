import json
from pathlib import Path

import pytest

import modules.core.runner as runner_module
from modules.annotation.annotation_qc import AnnotationQCCriteria
from modules.annotation.executor import AnnotationRunResult
from modules.annotation.output_validator import AnnotationValidationResult
from modules.core.runner import run_existing_project


def _write_minimal_project(project: Path) -> Path:
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1.fasta\nATGCGC\n", encoding="utf-8")
    return config


def test_runner_processes_limited_existing_genomes(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    for name in ("g1.fasta", "g2.fasta"):
        (genomes / name).write_text(f">{name}\nATGCGC\n", encoding="utf-8")

    result = run_existing_project(config, limit=1)
    assert result.discovered == 1
    assert result.valid == 1
    assert result.qc_pass == 1
    assert result.filtered_pass == 1
    assert result.standardized == 1
    assert result.annotation_plans == 1
    assert result.provenance == 1

    output = project / "output"
    assert (output / "qc" / "qc_report.tsv").exists()
    assert (output / "qc" / "pipeline_summary.tsv").exists()
    assert list((output / "standardized").glob("*.fna"))
    assert list((output / "standardized").glob("*.headers.tsv"))
    assert list((output / "provenance").glob("*.provenance.json"))
    assert list((output / "annotation_plans").glob("*.txt"))


def test_runner_annotation_plan_targets_configured_tool(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1.fasta\nATGCGC\n", encoding="utf-8")

    result = run_existing_project(config, annotation_tool="bakta")
    assert result.annotation_plans == 1

    plan_files = list((project / "output" / "annotation_plans").glob("*.txt"))
    assert len(plan_files) == 1
    assert "bakta" in plan_files[0].read_text(encoding="utf-8").lower()


def test_runner_executes_annotation_and_writes_manifest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        gff = plan.output_dir / "genome.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\tID=g1;locus_tag=g1;gene=nusB;product=NusB protein\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)

    assert result.annotation_success == 1
    assert result.annotation_failed == 0
    assert result.annotation_qc_pass == 1
    assert result.annotation_qc_fail == 0
    assert result.gene_catalog_entries == 1

    manifest_files = list((project / "output" / "annotation").rglob("manifest.json"))
    assert len(manifest_files) == 1
    manifest = json.loads(manifest_files[0].read_text(encoding="utf-8"))
    assert manifest["tool"] == "bakta"
    assert manifest["parameters"]["executed"] is True
    assert manifest["parameters"]["validation_valid"] is True
    assert manifest["parameters"]["annotation_qc_passed"] is True

    summary = project / "output" / "annotation" / "annotation_summary.tsv"
    assert summary.exists()
    summary_lines = summary.read_text(encoding="utf-8").splitlines()
    assert summary_lines[0].split("\t")[:2] == ["genome_id", "tool"]

    catalog = project / "output" / "annotation" / "gene_catalog.tsv"
    assert catalog.exists()
    catalog_lines = catalog.read_text(encoding="utf-8").splitlines()
    assert catalog_lines[0].split("\t")[:3] == ["genome_id", "contig", "feature_type"]
    assert len(catalog_lines) == 2  # header + 1 CDS
    assert "nusB" in catalog_lines[1]

    assert result.functional_annotation_entries == 1
    functional = project / "output" / "annotation" / "functional_annotation.tsv"
    assert functional.exists()
    functional_lines = functional.read_text(encoding="utf-8").splitlines()
    assert functional_lines[0].split("\t") == ["genome_id", "locus_tag", "gene", "product", "cog", "go", "kegg"]


def test_runner_counts_failed_annotation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=1,
            stderr="boom",
            validation=AnnotationValidationResult(plan.genome_id, valid=False, missing_files=("gff3",)),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)

    assert result.annotation_success == 0
    assert result.annotation_failed == 1
    assert result.annotation_qc_pass == 0
    assert result.annotation_qc_fail == 1


def test_runner_applies_strict_annotation_qc_criteria(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(
        config,
        annotation_tool="bakta",
        execute_annotation=True,
        annotation_qc_criteria=AnnotationQCCriteria(min_cds=100),
    )

    # the fake plan's output dir has no GFF, so feature_counts is empty -> CDS = 0
    assert result.annotation_qc_pass == 0
    assert result.annotation_qc_fail == 1
