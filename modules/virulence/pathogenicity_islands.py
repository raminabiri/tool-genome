"""Pathogenicity/genomic island detection via IslandPath-DIMOB, for
Genomepipe Phase 5.4.

Takes a GenBank file -- Prokka's .gbk or Bakta's .gbff, resolved
generically via AnnotationSummaryRow.genbank_path from Phase 3.3, so this
works with either annotation tool without caring which one ran.
`conda_env`/`executable` are caller-supplied: IslandPath needs its own
dedicated conda environment on this machine (a perl dependency conflicts
with the annotation tools' env), which is a deployment detail this module
does not assume.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class IslandPathConfig:
    output_root: Path
    conda_env: str | None = None
    executable: str = "islandpath"


@dataclass(frozen=True)
class IslandPathPlan:
    genome_id: str
    genbank_file: Path
    output_file: Path
    command: tuple[str, ...]


def plan_islandpath(genome_id: str, genbank_file: Path, config: IslandPathConfig) -> IslandPathPlan:
    output_file = config.output_root / f"{genome_id}.islands.txt"
    command = [config.executable, str(genbank_file), str(output_file)]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return IslandPathPlan(
        genome_id=genome_id,
        genbank_file=genbank_file,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class IslandPathResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_islandpath(plan: IslandPathPlan, timeout: int | None = None) -> IslandPathResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return IslandPathResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class PathogenicityIsland:
    genome_id: str
    island_id: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def parse_islandpath_output(genome_id: str, output_file: Path | None) -> tuple[PathogenicityIsland, ...]:
    if output_file is None or not output_file.is_file():
        return ()

    islands: list[PathogenicityIsland] = []
    with output_file.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            island_id, start, end = fields[0], fields[1], fields[2]
            try:
                islands.append(
                    PathogenicityIsland(genome_id=genome_id, island_id=island_id, start=int(start), end=int(end))
                )
            except ValueError:
                continue
    return tuple(islands)


def write_pathogenicity_islands(islands: tuple[PathogenicityIsland, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "island_id", "start", "end", "length"]
    lines = ["\t".join(header)]
    for island in islands:
        lines.append(
            "\t".join(
                [island.genome_id, island.island_id, str(island.start), str(island.end), str(island.length)]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
