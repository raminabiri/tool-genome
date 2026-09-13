from __future__ import annotations

from pathlib import Path

import pytest

from modules.validation.benchmark import BenchmarkGenome, load_benchmark_manifest


def test_load_benchmark_manifest_parses_real_committed_manifest():
    manifest_path = (
        Path(__file__).resolve().parent.parent / "fixtures" / "benchmark_genomes" / "manifest.tsv"
    )
    genomes = load_benchmark_manifest(manifest_path)
    assert len(genomes) == 2
    first = genomes[0]
    assert isinstance(first, BenchmarkGenome)
    assert first.accession == "GCA_000008525.1"
    assert first.organism == "Helicobacter pylori"
    assert first.sequence_length_bp == 1667867
    assert first.assembly_level == "complete"


def test_load_benchmark_manifest_missing_file_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        load_benchmark_manifest(tmp_path / "does_not_exist.tsv")


def test_load_benchmark_manifest_empty_file_returns_empty_tuple(tmp_path: Path):
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("", encoding="utf-8")
    assert load_benchmark_manifest(manifest) == ()
