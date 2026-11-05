"""SNP-only alignment extraction via `snp-sites` (Page et al.), bundled
with snippy -- no separate install needed, Genomepipe Phase 12 extension.

snippy-core's real core-genome alignment (modules.genome_comparison.
snippy_core) includes every core position, invariant sites included.
For a real, standard microbial phylogenomics workflow that scales to a
large genome collection, `snp-sites` reduces that alignment to just its
variable columns before IQ-TREE sees it -- the same real tool/workflow
combination Torsten Seemann's own snippy documentation recommends. The
real invariant-site counts snp-sites -C reports let IQ-TREE's own
`-fconst` flag account for them exactly (ascertainment-bias correction),
without ever loading those invariant columns into the alignment IQ-TREE
actually parses.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class SnpSitesConfig:
    output_root: Path
    conda_env: str | None = None
    prefix: str = "core"


@dataclass(frozen=True)
class SnpSitesPlan:
    alignment: Path
    snp_alignment_file: Path
    constant_sites_file: Path
    snp_command: tuple[str, ...]
    constant_sites_command: tuple[str, ...]


def plan_snp_sites(alignment: Path, config: SnpSitesConfig) -> SnpSitesPlan:
    snp_alignment_file = config.output_root / f"{config.prefix}.snp_sites.aln"
    constant_sites_file = config.output_root / f"{config.prefix}.constant_sites.txt"

    # -c: only columns with exclusively real ACGT calls (drops gap/N
    # columns) -- the same real convention snippy's own tutorials use
    # before handing an alignment to a tree tool.
    snp_command = ["snp-sites", "-c", "-o", str(snp_alignment_file), str(alignment)]
    # -C: real invariant-site counts (A,C,G,T) for the same input, for
    # IQ-TREE's -fconst -- not the SNP alignment itself.
    constant_sites_command = ["snp-sites", "-c", "-C", "-o", str(constant_sites_file), str(alignment)]

    if config.conda_env:
        snp_command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *snp_command]
        constant_sites_command = [
            resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *constant_sites_command
        ]

    return SnpSitesPlan(
        alignment=alignment,
        snp_alignment_file=snp_alignment_file,
        constant_sites_file=constant_sites_file,
        snp_command=tuple(snp_command),
        constant_sites_command=tuple(constant_sites_command),
    )


@dataclass(frozen=True)
class SnpSitesResult:
    executed: bool
    snp_returncode: int | None
    constant_sites_returncode: int | None
    stderr: str


def _done_marker(plan: SnpSitesPlan) -> Path:
    return plan.snp_alignment_file.with_suffix(".done")


def execute_snp_sites(plan: SnpSitesPlan, timeout: int | None = None) -> SnpSitesResult:
    plan.snp_alignment_file.parent.mkdir(parents=True, exist_ok=True)
    # Reuse a finished run for the same input: rewriting the SNP alignment
    # makes it newer than IQ-TREE's checkpoint, which then restarts the
    # whole tree search with -redo instead of resuming (lost ~29 h once).
    marker = _done_marker(plan)
    if (
        marker.is_file() and plan.snp_alignment_file.is_file() and plan.constant_sites_file.is_file()
        # ">=", not ">": the marker is written only after the work finished, so
        # a marker stamped in the same filesystem tick as the input is still
        # valid. With a strict ">" an equal timestamp -- common under heavy I/O,
        # and on filesystems with coarse resolution -- silently re-ran snp-sites
        # on a multi-gigabyte alignment and took IQ-TREE down with it. Nanoseconds
        # because st_mtime is a float and loses precision on large timestamps.
        and plan.alignment.is_file()
        and marker.stat().st_mtime_ns >= plan.alignment.stat().st_mtime_ns
    ):
        return SnpSitesResult(executed=False, snp_returncode=0, constant_sites_returncode=0, stderr="")
    marker.unlink(missing_ok=True)
    snp_completed = subprocess.run(plan.snp_command, capture_output=True, text=True, timeout=timeout)
    constant_completed = subprocess.run(
        plan.constant_sites_command, capture_output=True, text=True, timeout=timeout
    )
    if snp_completed.returncode == 0 and constant_completed.returncode == 0:
        marker.touch()
    return SnpSitesResult(
        executed=True,
        snp_returncode=snp_completed.returncode,
        constant_sites_returncode=constant_completed.returncode,
        stderr=(snp_completed.stderr + constant_completed.stderr)[-4000:],
    )


def parse_constant_sites(path: Path) -> str | None:
    """The real "A,C,G,T" count line snp-sites -C writes, exactly the
    format IQ-TREE's -fconst expects -- None if missing/empty rather
    than a fabricated "0,0,0,0"."""
    if not path.is_file():
        return None
    content = path.read_text(encoding="utf-8").strip()
    return content or None
