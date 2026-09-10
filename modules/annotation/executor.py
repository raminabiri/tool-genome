"""Executes annotation job plans produced by AnnotationEngine.

This is the Phase 3.2 counterpart to the execution-free planning layer in
engine.py: it actually invokes the annotation tool and validates its output.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass

from .engine import AnnotationJobPlan
from .output_validator import AnnotationValidationResult, validate_annotation_output


@dataclass(frozen=True)
class AnnotationRunResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str
    validation: AnnotationValidationResult | None


def execute_plan(plan: AnnotationJobPlan, timeout: int | None = None) -> AnnotationRunResult:
    if not plan.gate.allowed:
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=False,
            returncode=None,
            stderr=plan.gate.reason,
            validation=None,
        )

    # Tools like Prokka create (and own) their --outdir themselves and refuse
    # to run if it already exists; only ensure the parent directory is ready.
    plan.output_dir.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(
        plan.command,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    validation = validate_annotation_output(
        plan.genome_id, plan.output_dir, plan.tool.core_outputs
    )
    return AnnotationRunResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
        validation=validation,
    )
