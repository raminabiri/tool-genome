"""Real, committed end-to-end integration test, Genomepipe Phase 18.1-18.3.

Runs the actual `run_existing_project` entry point (not a standalone script)
against a small set of real, committed H. pylori genomes (see
tests/fixtures/benchmark_genomes/manifest.tsv, Phase 18.8). Covers a real
full QC + standardization pipeline run needing no external conda tool, a
real reproducibility check (Phase 18.5), and a real opt-in-stage (MLST)
integration test that skips itself when the required conda environment
isn't set up on this machine rather than failing the whole suite.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from modules.core.runner import run_existing_project
from modules.validation.benchmark import load_benchmark_manifest

FIXTURES_DIR = Path(__file__).resolve().parent.parent / "fixtures" / "benchmark_genomes"


def _write_benchmark_project(project: Path) -> Path:
    config = project / "config" / "project.yaml"
    genomes_dir = project / "input" / "genomes"
    genomes_dir.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: benchmark\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    for fasta in FIXTURES_DIR.glob("*.fna"):
        shutil.copy2(fasta, genomes_dir / fasta.name)
    return config


def test_benchmark_manifest_matches_real_committed_files():
    manifest = load_benchmark_manifest(FIXTURES_DIR / "manifest.tsv")
    assert len(manifest) == 2
    for genome in manifest:
        fasta = FIXTURES_DIR / genome.filename
        assert fasta.is_file(), f"benchmark manifest references a missing file: {genome.filename}"
        real_length = sum(len(line.strip()) for line in fasta.open() if not line.startswith(">"))
        assert real_length == genome.sequence_length_bp, (
            f"{genome.accession}: manifest says {genome.sequence_length_bp}bp, "
            f"real file is {real_length}bp"
        )


def test_full_pipeline_qc_and_standardization_on_real_benchmark_genomes(tmp_path: Path):
    project = tmp_path / "benchmark_project"
    config = _write_benchmark_project(project)
    result = run_existing_project(config)
    assert result.discovered == 2
    assert result.valid == 2
    assert result.qc_pass == 2
    assert result.qc_fail == 0
    assert result.standardized == 2
    assert result.provenance == 2
    standardized_files = list((project / "output" / "standardized").glob("*.fna"))
    assert len(standardized_files) == 2
    for fasta in standardized_files:
        assert fasta.stat().st_size > 0


def test_pipeline_is_reproducible_across_repeated_runs(tmp_path: Path):
    """Phase 18.5: running the same real input twice (same project
    directory, so the same absolute genome paths) produces identical
    QC/standardization output (deterministic, not just "close")."""
    project = tmp_path / "benchmark_project"
    config = _write_benchmark_project(project)

    outputs = []
    for _ in range(2):
        run_existing_project(config)
        qc_report = (project / "output" / "qc" / "qc_report.tsv").read_text(encoding="utf-8")
        standardized = sorted(
            (f.name, f.read_text(encoding="utf-8"))
            for f in (project / "output" / "standardized").glob("*.fna")
        )
        outputs.append((qc_report, standardized))
    assert outputs[0] == outputs[1]


@pytest.mark.skipif(
    shutil.which("conda") is None,
    reason="conda not available in this environment",
)
def test_full_pipeline_mlst_typing_on_real_benchmark_genomes(tmp_path: Path):
    """Real opt-in stage integration test -- skipped automatically if the
    dedicated mlst_env conda environment isn't set up on this machine,
    rather than failing the whole suite."""
    env_check = subprocess.run(
        ["conda", "env", "list"], capture_output=True, text=True, timeout=30,
    )
    if "mlst_env" not in env_check.stdout:
        pytest.skip("mlst_env conda environment not set up on this machine")
    project = tmp_path / "benchmark_project"
    config = _write_benchmark_project(project)
    result = run_existing_project(config, execute_typing=True, mlst_conda_env="mlst_env")
    assert result.typing_screened == 2
    mlst_calls = (project / "output" / "typing" / "mlst_calls.tsv").read_text(encoding="utf-8")
    assert "helicobacter" in mlst_calls
