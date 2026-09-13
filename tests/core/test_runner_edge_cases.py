"""Genomepipe Phase 18.4 -- real edge-case / error-handling coverage for
run_existing_project: an empty genome folder, a corrupted/empty FASTA file,
duplicate genome IDs across subdirectories, and a non-existent config path.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from modules.core.config import ConfigError
from modules.core.runner import run_existing_project


def _write_project_config(project: Path) -> Path:
    config = project / "config" / "project.yaml"
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: edge\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    return config


def test_run_existing_project_raises_for_missing_config(tmp_path: Path):
    with pytest.raises(ConfigError):
        run_existing_project(tmp_path / "does_not_exist" / "project.yaml")


def test_run_existing_project_handles_empty_genome_folder(tmp_path: Path):
    project = tmp_path / "empty_folder"
    config = _write_project_config(project)
    (project / "input" / "genomes").mkdir(parents=True)

    result = run_existing_project(config)

    assert result.discovered == 0
    assert result.valid == 0
    assert result.qc_pass == 0
    assert result.qc_fail == 0
    assert result.standardized == 0


def test_run_existing_project_reports_empty_fasta_as_failed_not_dropped(tmp_path: Path):
    """A corrupted/empty FASTA fails GenomeInputManager's own validation
    before a real qc_record can be computed for it -- it must still show
    up as a real FAIL with its real error, not vanish from every count
    and report as if it never existed."""
    project = tmp_path / "empty_fasta"
    config = _write_project_config(project)
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    (genomes / "empty.fna").write_text("", encoding="utf-8")
    (genomes / "good.fna").write_text(">good\nATGCGCATGCGC\n", encoding="utf-8")

    result = run_existing_project(config)

    assert result.discovered == 2
    assert result.qc_pass == 1
    assert result.qc_fail == 1
    assert result.standardized == 1

    qc_report = (project / "output" / "qc" / "qc_report.tsv").read_text(encoding="utf-8")
    assert "empty" in qc_report
    assert "FAIL" in qc_report
    assert "Empty genome file" in qc_report


def test_run_existing_project_rejects_duplicate_genome_ids_without_overwriting(tmp_path: Path):
    """Two files with the same stem in different subdirectories (the
    discovery walk is recursive) must not silently overwrite each
    other's standardized output -- both are rejected with a real
    "Duplicate genome ID" error instead."""
    project = tmp_path / "dup_ids"
    config = _write_project_config(project)
    sub_a = project / "input" / "genomes" / "subA"
    sub_b = project / "input" / "genomes" / "subB"
    sub_a.mkdir(parents=True)
    sub_b.mkdir(parents=True)
    (sub_a / "dup.fna").write_text(">seqA\nATGCGCATGC\n", encoding="utf-8")
    (sub_b / "dup.fna").write_text(">seqB\nGGGGCCCCTT\n", encoding="utf-8")

    result = run_existing_project(config)

    assert result.discovered == 2
    assert result.qc_pass == 0
    assert result.qc_fail == 2
    assert result.standardized == 0

    qc_report = (project / "output" / "qc" / "qc_report.tsv").read_text(encoding="utf-8")
    assert qc_report.count("Duplicate genome ID") == 2
