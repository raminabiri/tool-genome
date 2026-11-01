"""Core-genome SNP matrix via `snippy-core`, Genomepipe Phase 11.3.

Wraps the per-genome snippy output directories (modules.genome_comparison.
snippy_screen) into one core-genome alignment/matrix, the same real tool
already bundled with snippy -- no separate installation needed.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class SnippyCoreConfig:
    output_root: Path
    conda_env: str | None = None
    prefix: str = "core"


@dataclass(frozen=True)
class SnippyCorePlan:
    reference: Path
    genome_dirs: tuple[Path, ...]
    output_dir: Path
    prefix: str
    command: tuple[str, ...]


def plan_snippy_core(reference: Path, genome_dirs: tuple[Path, ...], config: SnippyCoreConfig) -> SnippyCorePlan:
    # Absolute paths: snippy-core runs with cwd=output_dir (see
    # execute_snippy_core), so relative ones no longer resolve and it
    # exits 2 ("... failed").
    command = [
        "snippy-core",
        "--ref", str(reference.resolve()),
        "--prefix", config.prefix,
        *[str(d.resolve()) for d in genome_dirs],
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return SnippyCorePlan(
        reference=reference, genome_dirs=genome_dirs, output_dir=config.output_root,
        prefix=config.prefix, command=tuple(command),
    )


@dataclass(frozen=True)
class SnippyCoreResult:
    executed: bool
    returncode: int | None
    stderr: str


def execute_snippy_core(plan: SnippyCorePlan, timeout: int | None = None) -> SnippyCoreResult:
    plan.output_dir.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(
        plan.command, capture_output=True, text=True, timeout=timeout, cwd=plan.output_dir,
    )
    return SnippyCoreResult(
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class CoreGenomeStats:
    genome_id: str
    length: int
    aligned: int
    unaligned: int
    variant: int
    het: int
    masked: int
    lowcov: int

    @property
    def unaligned_fraction(self) -> float:
        return self.unaligned / self.length if self.length else 0.0


def parse_core_txt(txt_path: Path | None) -> tuple[CoreGenomeStats, ...]:
    if txt_path is None or not txt_path.is_file():
        return ()
    lines = txt_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return ()
    header = lines[0].split("\t")
    index = {name: i for i, name in enumerate(header)}

    def cell(fields: list[str], key: str) -> int:
        i = index.get(key)
        try:
            return int(fields[i]) if i is not None and i < len(fields) else 0
        except ValueError:
            return 0

    stats = []
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split("\t")
        genome_id = fields[index["ID"]] if "ID" in index and index["ID"] < len(fields) else ""
        if not genome_id:
            continue
        stats.append(CoreGenomeStats(
            genome_id=genome_id,
            length=cell(fields, "LENGTH"),
            aligned=cell(fields, "ALIGNED"),
            unaligned=cell(fields, "UNALIGNED"),
            variant=cell(fields, "VARIANT"),
            het=cell(fields, "HET"),
            masked=cell(fields, "MASKED"),
            lowcov=cell(fields, "LOWCOV"),
        ))
    return tuple(stats)


def write_core_genome_stats(stats: tuple[CoreGenomeStats, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "length", "aligned", "unaligned", "variant", "het", "masked", "lowcov"]
    lines = ["\t".join(header)]
    for s in stats:
        lines.append("\t".join([
            s.genome_id, str(s.length), str(s.aligned), str(s.unaligned),
            str(s.variant), str(s.het), str(s.masked), str(s.lowcov),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
