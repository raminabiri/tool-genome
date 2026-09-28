"""AMR gene/mutation screening via AMRFinderPlus for Genomepipe Phase 4.

AMRFinderPlus scans a nucleotide (or protein) FASTA directly -- it does
its own gene-calling internally -- so this does not depend on Prokka or
Bakta having run. `organism` is passed straight through to AMRFinderPlus's
own `--organism` flag only when the caller supplies one; nothing here
assumes or hardcodes a species, so an unsupported organism simply runs
without point-mutation screening (AMRFinderPlus's own behavior), and any
organism it does support works unchanged.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class AMRScreenConfig:
    output_root: Path
    conda_env: str | None = None
    organism: str | None = None
    database: Path | None = None
    threads: int = 1


@dataclass(frozen=True)
class AMRScreenPlan:
    genome_id: str
    input_fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_amr_screen(genome_id: str, nucleotide_fasta: Path, config: AMRScreenConfig) -> AMRScreenPlan:
    output_file = config.output_root / f"{genome_id}.tsv"
    command = [
        "amrfinder",
        "--plus",
        "-n", str(nucleotide_fasta),
        "-o", str(output_file),
        "--threads", str(config.threads),
    ]
    if config.organism:
        command.extend(["--organism", config.organism])
    if config.database:
        command.extend(["--database", str(config.database)])
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return AMRScreenPlan(
        genome_id=genome_id,
        input_fasta=nucleotide_fasta,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class AMRScreenResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_amr_screen(plan: AMRScreenPlan, timeout: int | None = None) -> AMRScreenResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return AMRScreenResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )
