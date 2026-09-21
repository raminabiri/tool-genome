from pathlib import Path

from modules.core.qc_cache import QCCacheEntry, append_qc_cache_entry, cache_path, load_qc_cache
from modules.qc.qc_report import GenomeQCRecord


def _entry(original_id: str, genome_id: str, status: str = "PASS", errors: tuple = ()) -> QCCacheEntry:
    return QCCacheEntry(
        original_genome_id=original_id,
        qc_record=GenomeQCRecord(
            genome_id=genome_id,
            path=Path(f"/data/{original_id}.fasta"),
            status=status,
            sequence_count=2,
            total_bases=1000,
            n50=600,
            gc_percent=45.678912,
            invalid_bases=0,
            errors=errors,
        ),
        checksum_sha256="abc123",
    )


def test_cache_path_lives_under_output_root_qc(tmp_path: Path):
    assert cache_path(tmp_path) == tmp_path / "qc" / "qc_cache.tsv"


def test_load_qc_cache_empty_when_no_file(tmp_path: Path):
    assert load_qc_cache(tmp_path / "qc_cache.tsv") == {}


def test_append_and_load_roundtrip_preserves_real_fields(tmp_path: Path):
    path = tmp_path / "qc_cache.tsv"
    append_qc_cache_entry(path, _entry("Genome 01", "Genome_01"))

    loaded = load_qc_cache(path)
    assert set(loaded) == {"Genome 01"}
    entry = loaded["Genome 01"]
    assert entry.checksum_sha256 == "abc123"
    assert entry.qc_record.genome_id == "Genome_01"
    assert entry.qc_record.status == "PASS"
    assert entry.qc_record.sequence_count == 2
    assert entry.qc_record.total_bases == 1000
    assert entry.qc_record.n50 == 600
    assert abs(entry.qc_record.gc_percent - 45.678912) < 1e-6
    assert entry.qc_record.invalid_bases == 0
    assert entry.qc_record.errors == ()


def test_roundtrip_preserves_real_errors_with_pipe_separator(tmp_path: Path):
    path = tmp_path / "qc_cache.tsv"
    append_qc_cache_entry(path, _entry("bad", "bad", status="FAIL", errors=("invalid_base_found", "empty_sequence")))

    loaded = load_qc_cache(path)
    assert loaded["bad"].qc_record.errors == ("invalid_base_found", "empty_sequence")
    assert loaded["bad"].qc_record.status == "FAIL"


def test_append_multiple_entries_across_calls(tmp_path: Path):
    path = tmp_path / "qc_cache.tsv"
    append_qc_cache_entry(path, _entry("g1", "g1"))
    append_qc_cache_entry(path, _entry("g2", "g2"))

    loaded = load_qc_cache(path)
    assert set(loaded) == {"g1", "g2"}
