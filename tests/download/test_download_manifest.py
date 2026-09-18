from pathlib import Path

from modules.download.manifest import load_manifest, manifest_path, record_download, summarize_by_source


def test_manifest_path_lives_beside_genome_dir(tmp_path: Path):
    genome_dir = tmp_path / "project" / "input" / "genomes"
    assert manifest_path(genome_dir) == genome_dir.parent / "download_manifest.jsonl"


def test_record_and_load_roundtrip(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    record_download(genome_dir, "ncbi", "Helicobacter pylori", 5)
    record_download(genome_dir, "bvbrc", "Helicobacter pylori", 3)

    entries = load_manifest(genome_dir)
    assert len(entries) == 2
    assert entries[0]["source"] == "ncbi"
    assert entries[0]["count"] == 5
    assert entries[1]["source"] == "bvbrc"
    assert entries[1]["count"] == 3
    assert "timestamp" in entries[0]


def test_load_manifest_empty_when_no_file(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    assert load_manifest(genome_dir) == ()


def test_summarize_by_source_sums_repeated_downloads(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    record_download(genome_dir, "ncbi", "Helicobacter pylori", 5)
    record_download(genome_dir, "ncbi", "Helicobacter pylori", 2)
    record_download(genome_dir, "gtdb", "Helicobacter pylori", 1)

    totals = summarize_by_source(load_manifest(genome_dir))
    assert totals == {"ncbi": 7, "gtdb": 1}
