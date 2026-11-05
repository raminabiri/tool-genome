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

import math
import random
import subprocess
from dataclasses import dataclass, replace
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class PanarooConfig:
    output_root: Path
    conda_env: str | None = None
    clean_mode: str = "strict"
    threads: int = 1
    # panaroo-merge forks one worker per thread, each with its own copy of
    # the graphs; fewer threads cut peak memory. None = same as threads.
    merge_threads: int | None = None
    # Drop CDS Panaroo cannot parse (e.g. internal stops in one annotation)
    # instead of aborting the whole run on them -- one bad gene among
    # ~1,500 genomes otherwise costs the entire run.
    remove_invalid_genes: bool = True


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
    if config.remove_invalid_genes:
        command.append("--remove-invalid-genes")
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return PanarooPlan(gff_paths=gff_paths, output_dir=config.output_root, command=tuple(command))


COMMAND_FILE = "panaroo_command.txt"


def write_command(plan: PanarooPlan, output_root: Path) -> Path:
    """Record the exact command, so the Methods quotes what ran rather than
    what the code would run today. The two drift as soon as a default moves."""
    output_root.mkdir(parents=True, exist_ok=True)
    path = output_root / COMMAND_FILE
    path.write_text(" ".join(plan.command) + "\n", encoding="utf-8")
    return path


def describe_parameters(config: PanarooConfig) -> list[tuple[str, str]]:
    """The options this pipeline sets, named for a Methods section. Anything
    not listed was left at Panaroo's own default for the recorded version --
    said explicitly, because "default" is only reproducible next to a version."""
    return [
        ("clean mode", config.clean_mode),
        ("invalid CDS", "dropped (--remove-invalid-genes)" if config.remove_invalid_genes
                        else "kept"),
        ("sequence identity and coverage thresholds", "Panaroo defaults for the version above"),
        ("gene family alignment", "Panaroo default"),
    ]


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


# ------------------------------------------------------------------ batched runs
#
# Panaroo's time and memory grow faster than linearly with genome count (on
# this machine: 100 H. pylori genomes 9 min / ~3 GB, 200 genomes 26 min /
# ~7 GB), and a run cannot resume. For large sets the genomes are split into
# batches run independently, then combined with `panaroo-merge` (Panaroo's
# own tool for merging independent runs; it writes the same output files).
# Each finished batch is kept, so an interrupted run redoes one batch only.

BATCH_DONE = ".panaroo_done"
BATCH_MANIFEST = "manifest.tsv"


def split_batches(gff_paths: tuple[Path, ...], batch_size: int, seed: int = 1) -> list[tuple[Path, ...]]:
    """Near-equal batches of at most `batch_size`, shuffled with a fixed seed
    so each batch mixes studies/lineages (accessions sort by submitter)."""
    shuffled = sorted(gff_paths)
    random.Random(seed).shuffle(shuffled)
    count = math.ceil(len(shuffled) / batch_size)
    return [tuple(shuffled[i::count]) for i in range(count)]


def _load_or_write_manifest(root: Path, batches: list[tuple[Path, ...]]) -> list[tuple[Path, ...]]:
    """Reuse an earlier split when it covers the same genomes, so finished
    batches stay valid after an interruption."""
    manifest = root / BATCH_MANIFEST
    wanted = {p for batch in batches for p in batch}
    if manifest.is_file():
        previous: dict[int, list[Path]] = {}
        for line in manifest.read_text(encoding="utf-8").splitlines():
            index, path = line.split("\t", 1)
            previous.setdefault(int(index), []).append(Path(path))
        if {p for paths in previous.values() for p in paths} == wanted:
            return [tuple(previous[i]) for i in sorted(previous)]
    root.mkdir(parents=True, exist_ok=True)
    manifest.write_text("".join(f"{i}\t{p}\n" for i, batch in enumerate(batches) for p in batch), encoding="utf-8")
    for stale in root.glob(f"batch_*/{BATCH_DONE}"):
        stale.unlink()
    return batches


def plan_panaroo_merge(batch_dirs: list[Path], config: PanarooConfig) -> tuple[str, ...]:
    command = [
        "panaroo-merge", "-d", *[str(d) for d in batch_dirs],
        "-o", str(config.output_root), "-t", str(config.merge_threads or config.threads),
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return tuple(command)


def execute_panaroo_batched(
    gff_paths: tuple[Path, ...], config: PanarooConfig, batch_size: int, log=None,
) -> PanarooResult:
    """One Panaroo run per batch (skipping batches already done), then
    panaroo-merge into config.output_root. Sets small enough for a single
    batch run directly."""
    if len(gff_paths) <= batch_size:
        return execute_panaroo(plan_panaroo(gff_paths, config))
    root = config.output_root / "batches"
    batches = _load_or_write_manifest(root, split_batches(gff_paths, batch_size))
    batch_dirs = []
    for index, batch in enumerate(batches):
        batch_dir = root / f"batch_{index:02d}"
        batch_dirs.append(batch_dir)
        if (batch_dir / BATCH_DONE).is_file():
            if log:
                log(f"Pangenomics: batch {index + 1}/{len(batches)} already done, reusing")
            continue
        if log:
            log(f"Pangenomics: batch {index + 1}/{len(batches)} ({len(batch)} genomes)...")
        result = execute_panaroo(plan_panaroo(batch, replace(config, output_root=batch_dir)))
        if result.returncode != 0:
            return result
        (batch_dir / BATCH_DONE).write_text("", encoding="utf-8")
    if log:
        log(f"Pangenomics: merging {len(batch_dirs)} batches with panaroo-merge...")
    config.output_root.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan_panaroo_merge(batch_dirs, config), capture_output=True, text=True)
    return PanarooResult(executed=True, returncode=completed.returncode, stderr=completed.stderr[-4000:])
