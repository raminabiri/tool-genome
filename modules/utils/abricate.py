"""Generic abricate execution wrapper, shared by any domain that screens
genomes against an abricate database (AMR/CARD in modules.amr, virulence
factors/VFDB in modules.virulence, etc).

`database` is caller-supplied (any database abricate has set up locally,
e.g. "card", "vfdb", "resfinder", "victors") -- nothing here is tied to
one database, tool purpose, or organism.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class AbricateScreenConfig:
    output_root: Path
    database: str
    conda_env: str | None = None
    min_coverage: float | None = None
    min_identity: float | None = None


@dataclass(frozen=True)
class AbricateScreenPlan:
    genome_id: str
    input_fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_abricate_screen(genome_id: str, fasta: Path, config: AbricateScreenConfig) -> AbricateScreenPlan:
    output_file = config.output_root / f"{genome_id}.{config.database}.tsv"
    command = ["abricate", "--db", config.database]
    if config.min_coverage is not None:
        command.extend(["--mincov", str(config.min_coverage)])
    if config.min_identity is not None:
        command.extend(["--minid", str(config.min_identity)])
    command.append(str(fasta))
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return AbricateScreenPlan(
        genome_id=genome_id,
        input_fasta=fasta,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class AbricateScreenResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_abricate_screen(plan: AbricateScreenPlan, timeout: int | None = None) -> AbricateScreenResult:
    # abricate writes results to stdout rather than an -o file; capture and
    # save them ourselves so the rest of the pipeline sees a plain file.
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    if completed.returncode == 0:
        plan.output_file.write_text(completed.stdout, encoding="utf-8")
    return AbricateScreenResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )
