from __future__ import annotations

import json
from pathlib import Path

from modules.core.runner import run_existing_project
from modules.validation.provenance_check import (
    validate_provenance_directory,
    validate_provenance_record,
)


def _write_benchmark_project(project: Path) -> Path:
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: prov\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1\nATGCGCATGCGCATGC\n", encoding="utf-8")
    return config


def test_validate_provenance_record_passes_for_real_pipeline_output(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_benchmark_project(project)
    run_existing_project(config)

    provenance_files = list((project / "output" / "provenance").glob("*.provenance.json"))
    assert len(provenance_files) == 1

    result = validate_provenance_record(provenance_files[0])
    assert result.valid
    assert result.errors == ()


def test_validate_provenance_record_detects_checksum_mismatch(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_benchmark_project(project)
    run_existing_project(config)

    provenance_files = list((project / "output" / "provenance").glob("*.provenance.json"))
    provenance_path = provenance_files[0]
    record = json.loads(provenance_path.read_text(encoding="utf-8"))

    input_file = Path(record["input_file"])
    input_file.write_text(">g1\nTAMPEREDTAMPERED\n", encoding="utf-8")

    result = validate_provenance_record(provenance_path)
    assert not result.valid
    assert any("Checksum mismatch" in error for error in result.errors)


def test_validate_provenance_record_detects_missing_fields(tmp_path: Path):
    provenance_path = tmp_path / "bad.provenance.json"
    provenance_path.write_text(json.dumps({"genome_id": "g1"}), encoding="utf-8")

    result = validate_provenance_record(provenance_path)
    assert not result.valid
    assert len(result.errors) >= 3


def test_validate_provenance_record_missing_file():
    result = validate_provenance_record(Path("/does/not/exist.provenance.json"))
    assert not result.valid
    assert "not found" in result.errors[0]


def test_validate_provenance_directory_on_real_pipeline_output(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_benchmark_project(project)
    run_existing_project(config)

    results = validate_provenance_directory(project / "output" / "provenance")
    assert len(results) == 1
    assert all(r.valid for r in results)


def test_validate_provenance_directory_missing_dir_returns_empty(tmp_path: Path):
    assert validate_provenance_directory(tmp_path / "no_such_dir") == ()
