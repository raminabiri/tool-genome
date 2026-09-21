"""Genomepipe Phase 2.8 - genome QC, filtering and standardization orchestration."""

from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
import csv

from modules.core.logging import get_logger
from modules.core.qc_cache import QCCacheEntry
from modules.provenance.record import create_provenance_record, write_provenance
from modules.qc.checksums import sha256_file
from modules.qc.filtering import GenomeFilterCriteria, GenomeFilterResult, filter_genome
from modules.qc.input_manager import GenomeInput, GenomeInputManager
from modules.qc.qc_report import GenomeQCRecord, qc_genome
from modules.qc.quality_assessment import QualityAssessment, assess_quality
from modules.standardization.fasta_headers import normalize_fasta_headers
from modules.standardization.normalizer import normalize_genome_id

logger = get_logger("qc_pipeline")


@dataclass(frozen=True)
class QCPipelineResult:
    genome_id: str
    status: str
    steps: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)
    qc_record: GenomeQCRecord | None = None
    quality_assessment: QualityAssessment | None = None
    checksum_sha256: str | None = None
    validation_errors: tuple[str, ...] = ()


class QCPipeline:
    """Coordinate local genome validation, QC, filtering and standardization."""

    VERSION = "2.8.0"

    def __init__(self, genome_root: Path | None = None):
        self.genome_root = Path(genome_root) if genome_root is not None else None

    def discover(self) -> tuple[GenomeInput, ...]:
        if self.genome_root is None:
            return ()
        return GenomeInputManager(self.genome_root).discover()

    def process_genome(self, genome: GenomeInput) -> QCPipelineResult:
        manager = GenomeInputManager(genome.path.parent)
        validation_errors = manager.validate((genome,))
        if validation_errors:
            return QCPipelineResult(
                genome_id=genome.genome_id,
                status="FAIL",
                steps=("input_validation",),
                metadata={"input_path": str(genome.path)},
                validation_errors=validation_errors,
            )

        steps: list[str] = ["input_validation"]
        normalized = normalize_genome_id(genome.genome_id)
        steps.append("standardization")
        standardized = GenomeInput(path=genome.path, genome_id=normalized.normalized)
        qc_record = qc_genome(standardized)
        steps.append("qc_assessment")
        checksum = sha256_file(standardized.path)
        steps.append("checksum")
        quality = assess_quality(standardized.genome_id)
        steps.append("quality_assessment")
        status = "PASS" if qc_record.status == "PASS" else "FAIL"
        return QCPipelineResult(
            genome_id=standardized.genome_id,
            status=status,
            steps=tuple(steps),
            metadata={
                "input_path": str(standardized.path),
                "original_genome_id": normalized.original,
                "created_at": datetime.now(timezone.utc).isoformat(),
            },
            qc_record=qc_record,
            quality_assessment=quality,
            checksum_sha256=checksum,
        )

    @staticmethod
    def result_from_cache(original_genome_id: str, entry: QCCacheEntry) -> QCPipelineResult:
        """Reconstructs the exact QCPipelineResult process_genome() would
        have produced, from an already-computed modules.core.qc_cache
        entry -- skips re-parsing/re-hashing a genome file that was
        already validated in an earlier run. Caller (modules.core.runner)
        is responsible for deciding a cache entry is still trustworthy
        (verifying the genome's real standardized output file still
        exists on disk for a cached PASS, mirroring the Annotation
        stage's own "already has valid output on disk" resume check) --
        this function does no such verification itself, it only rebuilds
        the object shape."""
        quality = assess_quality(entry.qc_record.genome_id)
        return QCPipelineResult(
            genome_id=entry.qc_record.genome_id,
            status=entry.qc_record.status,
            steps=("input_validation", "standardization", "qc_assessment(cached)", "checksum(cached)", "quality_assessment"),
            metadata={
                "input_path": str(entry.qc_record.path),
                "original_genome_id": original_genome_id,
                "created_at": datetime.now(timezone.utc).isoformat(),
            },
            qc_record=entry.qc_record,
            quality_assessment=quality,
            checksum_sha256=entry.checksum_sha256,
        )

    def run(self, genomes: tuple[GenomeInput, ...] | None = None) -> tuple[QCPipelineResult, ...]:
        inputs = genomes if genomes is not None else self.discover()
        total = len(inputs)
        results = []
        # Real gap this closes: every resume of a real multi-thousand-genome
        # project re-validates every genome here before annotation (or any
        # other phase) can resume -- for 9,000+ real genomes this alone is a
        # real multi-minute step, and until this logging existed it produced
        # NOTHING in the log during that whole window, making a live run
        # genuinely indistinguishable from a hang (confirmed as the real
        # cause of a user reporting "it keeps stopping with no progress" --
        # it wasn't stopping, this step just had no visible progress at
        # all). Same "STAGE N/M: id" line shape PROGRESS_LINE (webapp/
        # app.py) already parses for every other stage -- no new parsing
        # needed on the reading side, this just gives it something to read.
        for index, genome in enumerate(inputs, 1):
            result = self.process_genome(genome)
            results.append(result)
            logger.info("QC %d/%d: %s (%s)", index, total, genome.genome_id, result.status)
        return tuple(results)

    @staticmethod
    def filter_results(
        results: tuple[QCPipelineResult, ...],
        criteria: GenomeFilterCriteria | None = None,
    ) -> tuple[GenomeFilterResult, ...]:
        criteria = criteria or GenomeFilterCriteria()
        return tuple(
            GenomeFilterResult(result.genome_id, False, ("qc_result_missing",))
            if result.qc_record is None
            else filter_genome(result.qc_record, result.quality_assessment, criteria)
            for result in results
        )

    @staticmethod
    def standardize_fasta(
        genome: GenomeInput,
        output_path: Path,
        mapping_path: Path | None = None,
    ) -> tuple[Any, ...]:
        """Create a normalized FASTA and header mapping without changing input."""
        return normalize_fasta_headers(genome.path, output_path, genome.genome_id, mapping_path)

    def write_provenance(self, result: QCPipelineResult, output_dir: Path) -> Path:
        if result.qc_record is None or result.checksum_sha256 is None:
            raise ValueError("QC result is incomplete; provenance cannot be written")
        record = create_provenance_record(
            genome_id=result.genome_id,
            input_file=Path(result.metadata["input_path"]),
            stage="phase_2.6_qc",
            checksum=result.checksum_sha256,
            tool="Genomepipe",
            tool_version=self.VERSION,
        )
        return write_provenance(record, output_dir / f"{result.genome_id}.provenance.json")

    @staticmethod
    def write_summary(
        results: tuple[QCPipelineResult, ...],
        output: Path,
        filter_results: tuple[GenomeFilterResult, ...] | None = None,
    ) -> Path:
        output.parent.mkdir(parents=True, exist_ok=True)
        filter_by_id = {item.genome_id: item for item in (filter_results or ())}
        with output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow([
                "genome_id", "status", "filter_status", "filter_reasons",
                "sequence_count", "total_bases", "N50", "GC_percent",
                "quality_label", "checksum_sha256", "errors",
            ])
            for result in results:
                qc = result.qc_record
                errors = result.validation_errors or (qc.errors if qc else ())
                decision = filter_by_id.get(result.genome_id)
                writer.writerow([
                    result.genome_id,
                    result.status,
                    "ACCEPT" if decision and decision.accepted else ("REJECT" if decision else "NOT_APPLIED"),
                    " | ".join(decision.reasons) if decision else "",
                    qc.sequence_count if qc else "",
                    qc.total_bases if qc else "",
                    qc.n50 if qc else "",
                    f"{qc.gc_percent:.4f}" if qc else "",
                    result.quality_assessment.quality_label if result.quality_assessment else "",
                    result.checksum_sha256 or "",
                    " | ".join(errors),
                ])
        return output
