"""Macrel-based antimicrobial peptide prediction from bacterial contigs."""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class AMPScreenConfig:
    output_root: Path
    conda_env: str | None = None


@dataclass(frozen=True)
class AMPScreenPlan:
    genome_id: str
    input_fasta: Path
    output_file: Path
    command: tuple[str, ...]


@dataclass(frozen=True)
class AMPScreenResult:
    genome_id: str
    returncode: int
    stderr: str


def plan_amp_screen(genome_id: str, fasta: Path, config: AMPScreenConfig) -> AMPScreenPlan:
    command = [
        "macrel",
        "contigs",
        "--fasta",
        str(fasta),
        "--output",
        str(config.output_root),
        "--force",
        "--outtag",
        genome_id,
    ]
    if config.conda_env:
        command = [
            resolve_conda_executable(),
            "run",
            "-n",
            config.conda_env,
            "--no-capture-output",
            *command,
        ]
    return AMPScreenPlan(
        genome_id=genome_id,
        input_fasta=fasta,
        output_file=config.output_root / f"{genome_id}.prediction.gz",
        command=tuple(command),
    )


def execute_amp_screen(plan: AMPScreenPlan, timeout: int | None = None) -> AMPScreenResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return AMPScreenResult(
        genome_id=plan.genome_id,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )
