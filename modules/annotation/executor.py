"""Executes annotation job plans produced by AnnotationEngine.

This is the Phase 3.2 counterpart to the execution-free planning layer in
engine.py: it actually invokes the annotation tool and validates its output.
"""

from __future__ import annotations

import shutil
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

    # Tools like Prokka/Bakta create (and own) their --outdir themselves and
    # refuse to run if it already exists ("output path ... already exists!
    # ... force overwriting it via '--force'", confirmed against a real
    # Bakta error) -- only ensure the parent directory is ready. A leftover
    # directory here only ever means a PREVIOUS attempt for this exact
    # genome was interrupted mid-run (killed, crashed, power loss) without
    # producing valid output -- execute_plan is only called when the runner
    # already decided this genome needs a fresh run (an already-valid
    # genome is skipped before ever reaching here), so any stale contents
    # are safe to discard. Real bug found and fixed here: without this,
    # a genome interrupted once would permanently fail every future retry
    # with the same "already exists" error and never actually get
    # annotated, silently, since the runner treats "executed but invalid"
    # as a real (if failed) attempt and moves on rather than looping.
    if plan.output_dir.exists():
        shutil.rmtree(plan.output_dir)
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
