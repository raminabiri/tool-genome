"""MLST allele/ST identification via `mlst` (Torsten Seemann),
Genomepipe Phase 9.2/9.3.

Auto-detects the matching PubMLST scheme by default -- mlst's own
designed behavior, BLASTing a genome against every scheme it bundles and
picking the best match -- which is why this needs no organism-name-to-
scheme mapping table. `scheme` is only an optional override for
ambiguous cases (e.g. several scheme variants exist for closely related
species, like "campylobacter_nonjejuni_2".."_9"), never something this
module guesses at from the organism string.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class MLSTConfig:
    output_root: Path
    conda_env: str | None = None
    scheme: str | None = None


@dataclass(frozen=True)
class MLSTPlan:
    genome_id: str
    fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_mlst(genome_id: str, fasta: Path, config: MLSTConfig) -> MLSTPlan:
    output_file = config.output_root / f"{genome_id}.mlst.tsv"
    command = ["mlst", "--nopath"]
    if config.scheme:
        command.extend(["--scheme", config.scheme])
    command.append(str(fasta))
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return MLSTPlan(genome_id=genome_id, fasta=fasta, output_file=output_file, command=tuple(command))


@dataclass(frozen=True)
class MLSTResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_mlst(plan: MLSTPlan, timeout: int | None = None) -> MLSTResult:
    # mlst writes its one-line TSV result to stdout and its progress log
    # to stderr (confirmed against a real run); capture and save stdout
    # ourselves, same pattern as the abricate wrapper.
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    if completed.returncode == 0:
        plan.output_file.write_text(completed.stdout, encoding="utf-8")
    return MLSTResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class MLSTCall:
    genome_id: str
    scheme: str
    sequence_type: str  # kept as str, not int: mlst reports "-" for no ST assigned
    alleles: dict[str, str]  # gene -> allele id; "~N" = inexact/novel, "-" = missing


def parse_mlst_tsv(genome_id: str, tsv_path: Path | None) -> MLSTCall | None:
    if tsv_path is None or not tsv_path.is_file():
        return None
    line = tsv_path.read_text(encoding="utf-8").strip()
    if not line:
        return None
    fields = line.split("\t")
    if len(fields) < 3:
        return None

    alleles: dict[str, str] = {}
    for field in fields[3:]:
        gene, _, rest = field.partition("(")
        alleles[gene] = rest.rstrip(")")

    return MLSTCall(genome_id=genome_id, scheme=fields[1], sequence_type=fields[2], alleles=alleles)


def write_mlst_calls(calls: tuple[MLSTCall, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "scheme", "st", "alleles"]
    lines = ["\t".join(header)]
    for call in calls:
        allele_str = ",".join(f"{gene}={allele_id}" for gene, allele_id in sorted(call.alleles.items()))
        lines.append("\t".join([call.genome_id, call.scheme, call.sequence_type, allele_str]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
