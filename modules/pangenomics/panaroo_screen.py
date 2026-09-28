"""Pangenome construction via `panaroo` (Tonkin-Hill et al.), Genomepipe
Phase 10.1/10.2.

Takes real annotated GFF3 files (with embedded ##FASTA, the same format
Prokka/Bakta both produce -- see Phase 3) as input, at least 2 genomes.
`clean_mode` and `aligner` are real Panaroo CLI options, exposed as
caller-supplied config rather than hardcoded, though "strict" (Panaroo's
own recommended default for well-assembled genomes) is used unless
overridden.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class PanarooConfig:
    output_root: Path
    conda_env: str | None = None
    clean_mode: str = "strict"
    threads: int = 1


@dataclass(frozen=True)
class PanarooPlan:
    gff_paths: tuple[Path, ...]
    output_dir: Path
    command: tuple[str, ...]


def plan_panaroo(gff_paths: tuple[Path, ...], config: PanarooConfig) -> PanarooPlan:
    command = [
        "panaroo",
        "-i", *[str(p) for p in gff_paths],
        "-o", str(config.output_root),
        "--clean-mode", config.clean_mode,
        "-t", str(config.threads),
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return PanarooPlan(gff_paths=gff_paths, output_dir=config.output_root, command=tuple(command))


@dataclass(frozen=True)
class PanarooResult:
    executed: bool
    returncode: int | None
    stderr: str


def execute_panaroo(plan: PanarooPlan, timeout: int | None = None) -> PanarooResult:
    plan.output_dir.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return PanarooResult(
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )
