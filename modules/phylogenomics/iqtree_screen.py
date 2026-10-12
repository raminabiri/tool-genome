"""Core-genome phylogeny via `iqtree` (Bui Quang Minh et al.), Genomepipe
Phase 12.1/12.2.

Takes the core-genome alignment produced by Phase 11's snippy-core
(modules.genome_comparison.snippy_core) as input -- no separate alignment
step needed here. Model selection (ModelFinder) always runs (IQ-TREE's
own default, "-m MFP"); nothing about the substitution model is
hardcoded or organism-specific. Ultrafast bootstrap is opt-in via
`bootstrap_replicates` (real tool feature, needs >= 4 sequences).
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class IQTreeConfig:
    output_root: Path
    conda_env: str | None = None
    prefix: str = "tree"
    bootstrap_replicates: int | None = 1000
    threads: int = 2
    seed: int | None = None
    # Real ascertainment-bias correction for a SNP-only alignment (e.g.
    # snp-sites' output): the "A,C,G,T" invariant-site count line
    # snp-sites -C reports, passed through verbatim to IQ-TREE's own
    # -fconst flag. None (default) omits -fconst entirely, for a normal
    # (non-SNP-only) alignment.
    constant_site_pattern: str | None = None


@dataclass(frozen=True)
class IQTreePlan:
    alignment: Path
    output_dir: Path
    prefix: str
    command: tuple[str, ...]


def plan_iqtree(alignment: Path, config: IQTreeConfig) -> IQTreePlan:
    command = [
        "iqtree",
        "-s", str(alignment),
        "--prefix", config.prefix,
        "-T", str(config.threads),
        "-redo",
    ]
    if config.bootstrap_replicates is not None:
        command.extend(["-B", str(config.bootstrap_replicates)])
    if config.seed is not None:
        command.extend(["--seed", str(config.seed)])
    if config.constant_site_pattern is not None:
        command.extend(["-fconst", config.constant_site_pattern])
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return IQTreePlan(
        alignment=alignment, output_dir=config.output_root, prefix=config.prefix, command=tuple(command),
    )


@dataclass(frozen=True)
class IQTreeResult:
    executed: bool
    returncode: int | None
    stderr: str


FINISHED_CHECKPOINT_MESSAGE = "indicates that a previous run successfully finished"


def execute_iqtree(plan: IQTreePlan, timeout: int | None = None) -> IQTreeResult:
    plan.output_dir.mkdir(parents=True, exist_ok=True)
    command = plan.command
    # Resume instead of restarting: when IQ-TREE's checkpoint is newer than
    # the alignment (same input, run stopped by a crash/reboot), drop -redo
    # so IQ-TREE continues from it. A changed alignment still gets -redo.
    checkpoint = plan.output_dir / f"{plan.prefix}.ckp.gz"
    alignment = plan.alignment if plan.alignment.is_absolute() else plan.output_dir / plan.alignment
    resuming = (
        checkpoint.is_file() and alignment.is_file()
        and checkpoint.stat().st_mtime > alignment.stat().st_mtime
    )
    if resuming:
        command = tuple(part for part in command if part != "-redo")
    completed = subprocess.run(
        command, capture_output=True, text=True, timeout=timeout, cwd=plan.output_dir,
    )
    returncode = completed.returncode
    # Without -redo, a run that already finished makes IQ-TREE refuse to
    # start (exit 2); its outputs are complete, so that is a reuse.
    if (
        resuming and returncode != 0
        and FINISHED_CHECKPOINT_MESSAGE in completed.stdout + completed.stderr
        and (plan.output_dir / f"{plan.prefix}.treefile").is_file()
    ):
        returncode = 0
    return IQTreeResult(
        executed=True,
        returncode=returncode,
        stderr=completed.stderr[-4000:],
    )


def parse_best_fit_model(iqtree_report: Path | None) -> str | None:
    if iqtree_report is None or not iqtree_report.is_file():
        return None
    for line in iqtree_report.read_text(encoding="utf-8").splitlines():
        if line.startswith("Best-fit model according to"):
            return line.split(":", 1)[1].strip()
    return None
