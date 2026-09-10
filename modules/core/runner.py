from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .config import build_context
from .data_mode import require_existing_input
from .logging import configure_logging, get_logger
from .qc_pipeline import QCPipeline

from modules.qc.input_manager import GenomeInputManager
from modules.qc.qc_report import write_qc_report
from modules.annotation.engine import (
    AnnotationEngine,
    AnnotationEngineConfig,
)


@dataclass(frozen=True)
class PipelineRunResult:
    project: str
    discovered: int
    valid: int
    qc_pass: int
    qc_fail: int
    filtered_pass: int = 0
    standardized: int = 0
    annotation_plans: int = 0
    provenance: int = 0


def run_existing_project(
    config_path: Path,
    limit: int | None = None,
    annotation_tool: str = "bakta",
    cpus: int = 1,
    annotation_conda_env: str | None = None,
    annotation_database: Path | None = None,
) -> PipelineRunResult:

    # -------------------------------------------------
    # 1. Build project context
    # -------------------------------------------------

    context = build_context(config_path)

    input_root = require_existing_input(context)

    # -------------------------------------------------
    # 2. Logging
    # -------------------------------------------------

    log_file = context.output_root / "logs" / "pipeline.log"

    configure_logging(log_file)

    logger = get_logger("runner")

    # -------------------------------------------------
    # 3. Discover genomes
    # -------------------------------------------------

    genome_root = input_root / "genomes"

    manager = GenomeInputManager(genome_root)

    genomes = manager.discover()

    if limit is not None:
        genomes = genomes[:limit]

    logger.info(
        "Discovered %d local genome files",
        len(genomes),
    )

    # -------------------------------------------------
    # 4. QC Pipeline
    # -------------------------------------------------

    pipeline = QCPipeline(genome_root)

    results = pipeline.run(genomes)

    # -------------------------------------------------
    # 5. Keep results with QC records
    # -------------------------------------------------

    valid_results = tuple(
        result
        for result in results
        if result.qc_record is not None
    )

    qc_passed = tuple(
        result
        for result in valid_results
        if result.status == "PASS"
    )

    qc_failed = tuple(
        result
        for result in valid_results
        if result.status == "FAIL"
    )

    # -------------------------------------------------
    # 6. Legacy QC report
    #
    # Keep qc_report.tsv for backward compatibility.
    # -------------------------------------------------

    qc_records = tuple(
        result.qc_record
        for result in valid_results
        if result.qc_record is not None
    )

    write_qc_report(
        qc_records,
        context.output_root / "qc" / "qc_report.tsv",
    )

    # -------------------------------------------------
    # 7. Genome filtering
    # -------------------------------------------------

    filter_results = pipeline.filter_results(
        valid_results
    )

    accepted = tuple(
        result
        for result, decision in zip(
            valid_results,
            filter_results,
        )
        if decision.accepted
    )

    # -------------------------------------------------
    # 8. Integrated pipeline summary
    # -------------------------------------------------

    output_root = context.output_root

    pipeline.write_summary(
        valid_results,
        output_root / "qc" / "pipeline_summary.tsv",
        filter_results,
    )

    # -------------------------------------------------
    # 9. Standardization
    # -------------------------------------------------

    standardized_root = (
        output_root / "standardized"
    )

    provenance_root = (
        output_root / "provenance"
    )

    standardized_count = 0
    provenance_count = 0

    genome_by_id = {
        genome.genome_id: genome
        for genome in genomes
    }

    for result in accepted:

        original_id = result.metadata[
            "original_genome_id"
        ]

        genome = genome_by_id.get(original_id)

        if genome is None:
            raise RuntimeError(
                f"Genome not found for result: "
                f"{original_id}"
            )

        normalized_id = result.genome_id

        fasta_output = (
            standardized_root
            / f"{normalized_id}.fna"
        )

        mapping_output = (
            standardized_root
            / f"{normalized_id}.headers.tsv"
        )

        pipeline.standardize_fasta(
            genome,
            fasta_output,
            mapping_output,
        )

        standardized_count += 1

        # -------------------------------------------------
        # 10. Provenance
        # -------------------------------------------------

        pipeline.write_provenance(
            result,
            provenance_root,
        )

        provenance_count += 1

    # -------------------------------------------------
    # 11. Annotation planning
    #
    # IMPORTANT:
    # No Prokka/Bakta execution occurs here.
    # Only deterministic command plans are generated.
    # -------------------------------------------------

    annotation_root = (
        output_root / "annotation"
    )

    annotation_engine = AnnotationEngine(
        AnnotationEngineConfig(
            tool=annotation_tool,
            output_root=annotation_root,
            cpus=cpus,
            organism=context.organism,
            conda_env=annotation_conda_env,
            database=annotation_database,
        )
    )

    annotation_plans = []

    for result in accepted:

        fasta = (
            standardized_root
            / f"{result.genome_id}.fna"
        )

        plan = annotation_engine.plan(
            genome_id=result.genome_id,
            fasta=fasta,
            qc_passed=result.status == "PASS",
        )

        annotation_plans.append(plan)

    # -------------------------------------------------
    # 12. Save annotation plans
    # -------------------------------------------------

    plan_root = (
        output_root / "annotation_plans"
    )

    plan_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    for plan in annotation_plans:

        plan_file = (
            plan_root
            / f"{plan.genome_id}.txt"
        )

        plan_file.write_text(
            "\n".join(plan.command),
            encoding="utf-8",
        )

    # -------------------------------------------------
    # 13. Final result
    # -------------------------------------------------

    result = PipelineRunResult(
        project=context.project_name,
        discovered=len(genomes),
        valid=len(valid_results),
        qc_pass=len(qc_passed),
        qc_fail=len(qc_failed),
        filtered_pass=len(accepted),
        standardized=standardized_count,
        annotation_plans=len(annotation_plans),
        provenance=provenance_count,
    )

    logger.info(
        "Integrated pipeline completed: %s",
        result,
    )

    return result