import logging
import re
from pathlib import Path

from modules.core.qc_cache import QCCacheEntry
from modules.core.qc_pipeline import QCPipeline
from modules.qc.input_manager import GenomeInput
from modules.qc.qc_report import GenomeQCRecord

# Same real regex the webapp (webapp/app.py's PROGRESS_LINE) uses to find
# live progress in the log -- proves QCPipeline.run()'s new log lines are
# actually readable by it, not just "some logging exists".
_PROGRESS_LINE = re.compile(r"^\S+ [\d:,]+ \| INFO \| (.+?) (\d+)/(\d+):")


def test_qc_pipeline_processes_local_fasta(tmp_path: Path):
    fasta = tmp_path / "Genome 01.fasta"
    fasta.write_text(">contig1\nACGTACGT\n>contig2\nGGCC\n", encoding="utf-8")

    result = QCPipeline().process_genome(GenomeInput(fasta, fasta.stem))

    assert result.genome_id == "Genome_01"
    assert result.status == "PASS"
    assert result.qc_record is not None
    assert result.qc_record.sequence_count == 2
    assert result.qc_record.total_bases == 12
    assert result.qc_record.n50 == 8
    assert result.quality_assessment is not None
    assert result.quality_assessment.quality_label == "PENDING"
    assert result.checksum_sha256 is not None


def test_qc_pipeline_rejects_invalid_fasta(tmp_path: Path):
    fasta = tmp_path / "bad.fasta"
    fasta.write_text(">contig1\nACGTX\n", encoding="utf-8")

    result = QCPipeline().process_genome(GenomeInput(fasta, fasta.stem))

    assert result.status == "FAIL"
    assert result.qc_record is not None
    assert result.qc_record.invalid_bases == 1
    assert result.qc_record.errors


def test_qc_pipeline_run_logs_parseable_progress(tmp_path: Path, caplog):
    """Real gap closed: run() used to log nothing at all, making a real
    multi-thousand-genome QC re-validation pass (which happens on every
    resume, before any of the 13 phases can proceed) indistinguishable
    from a hang. Confirms both that a line is logged per genome AND that
    it's in the exact shape the webapp's own PROGRESS_LINE regex parses
    for every other stage -- not just "some log output exists"."""
    (tmp_path / "a.fasta").write_text(">a\nACGT\n", encoding="utf-8")
    (tmp_path / "b.fasta").write_text(">b\nGGCC\n", encoding="utf-8")
    genomes = QCPipeline(tmp_path).discover()

    with caplog.at_level(logging.INFO, logger="genomepipe.qc_pipeline"):
        results = QCPipeline().run(genomes)

    assert len(results) == 2
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    qc_records = [r for r in caplog.records if r.name == "genomepipe.qc_pipeline"]
    assert len(qc_records) == 2
    for i, record in enumerate(qc_records, 1):
        formatted = formatter.format(record)
        match = _PROGRESS_LINE.match(formatted)
        assert match is not None, f"not parseable by the webapp's own PROGRESS_LINE regex: {formatted!r}"
        stage_name, current, total = match.group(1), int(match.group(2)), int(match.group(3))
        assert stage_name == "QC"
        assert (current, total) == (i, 2)


def test_result_from_cache_matches_a_real_fresh_result_for_the_same_genome(tmp_path: Path):
    """The whole point of caching: a cached result must be indistinguishable
    (for every downstream consumer -- reports, filtering) from what a real
    fresh process_genome() call on the exact same input would produce."""
    fasta = tmp_path / "genome.fasta"
    fasta.write_text(">contig1\nACGTACGT\n>contig2\nGGCC\n", encoding="utf-8")

    fresh = QCPipeline().process_genome(GenomeInput(fasta, "genome"))

    entry = QCCacheEntry(
        original_genome_id="genome",
        qc_record=fresh.qc_record,
        checksum_sha256=fresh.checksum_sha256,
    )
    cached = QCPipeline.result_from_cache("genome", entry)

    assert cached.genome_id == fresh.genome_id
    assert cached.status == fresh.status
    assert cached.qc_record == fresh.qc_record
    assert cached.checksum_sha256 == fresh.checksum_sha256
    assert cached.quality_assessment == fresh.quality_assessment
    assert cached.metadata["original_genome_id"] == fresh.metadata["original_genome_id"]
    assert cached.metadata["input_path"] == fresh.metadata["input_path"]


def test_qc_pipeline_discovers_local_genomes(tmp_path: Path):
    (tmp_path / "a.fna").write_text(">a\nACGT\n", encoding="utf-8")
    (tmp_path / "b.fasta").write_text(">b\nGGCC\n", encoding="utf-8")
    (tmp_path / "notes.txt").write_text("not a genome", encoding="utf-8")

    genomes = QCPipeline(tmp_path).discover()

    assert [genome.genome_id for genome in genomes] == ["a", "b"]


def test_qc_pipeline_writes_provenance(tmp_path: Path):
    fasta = tmp_path / "genome.fasta"
    fasta.write_text(">contig1\nACGTACGT\n", encoding="utf-8")

    pipeline = QCPipeline()
    result = pipeline.process_genome(GenomeInput(fasta, fasta.stem))
    provenance = pipeline.write_provenance(result, tmp_path / "provenance")

    assert provenance.exists()
    text = provenance.read_text(encoding="utf-8")
    assert '"stage": "phase_2.6_qc"' in text
    assert result.checksum_sha256 in text
