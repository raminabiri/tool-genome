"""CRISPR array detection via minced, Genomepipe Phase 7.2.

minced runs directly on genome nucleotide sequence (no annotation
needed) and is already installed alongside Prokka/Bakta in this
environment -- both use it internally for their own CRISPR annotation,
confirmed via their own tool-discovery log output.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class MincedConfig:
    output_root: Path
    conda_env: str | None = None


@dataclass(frozen=True)
class MincedPlan:
    genome_id: str
    fasta: Path
    text_output: Path
    gff_output: Path
    command: tuple[str, ...]


def plan_minced(genome_id: str, fasta: Path, config: MincedConfig) -> MincedPlan:
    text_output = config.output_root / f"{genome_id}.crisprs.txt"
    gff_output = config.output_root / f"{genome_id}.crisprs.gff"
    command = ["minced", "-gffFull", str(fasta), str(text_output), str(gff_output)]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return MincedPlan(
        genome_id=genome_id,
        fasta=fasta,
        text_output=text_output,
        gff_output=gff_output,
        command=tuple(command),
    )


@dataclass(frozen=True)
class MincedResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_minced(plan: MincedPlan, timeout: int | None = None) -> MincedResult:
    plan.gff_output.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return MincedResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class CRISPRArray:
    genome_id: str
    contig: str
    array_id: str
    start: int
    end: int
    repeat_count: int
    repeat_consensus: str


def _parse_attributes(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for pair in raw.split(";"):
        if "=" not in pair:
            continue
        key, _, value = pair.partition("=")
        attrs[key.strip()] = value.strip()
    return attrs


def parse_minced_gff(genome_id: str, gff_path: Path | None) -> tuple[CRISPRArray, ...]:
    """Reads minced's -gffFull output. Only "repeat_region" lines (one
    per array) are kept -- the individual "repeat_unit" child features
    are redundant with repeat_count and not needed at this granularity."""
    if gff_path is None or not gff_path.is_file():
        return ()

    arrays: list[CRISPRArray] = []
    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "repeat_region":
                continue
            contig, _source, _type, start, end, score, *_rest, raw_attrs = fields
            attrs = _parse_attributes(raw_attrs)
            arrays.append(
                CRISPRArray(
                    genome_id=genome_id,
                    contig=contig,
                    array_id=attrs.get("ID", ""),
                    start=int(start),
                    end=int(end),
                    repeat_count=int(float(score)) if score not in ("", ".") else 0,
                    repeat_consensus=attrs.get("rpt_unit_seq", ""),
                )
            )
    return tuple(arrays)


def write_crispr_arrays(arrays: tuple[CRISPRArray, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "contig", "array_id", "start", "end", "repeat_count", "repeat_consensus"]
    lines = ["\t".join(header)]
    for array in arrays:
        lines.append(
            "\t".join(
                [
                    array.genome_id, array.contig, array.array_id,
                    str(array.start), str(array.end),
                    str(array.repeat_count), array.repeat_consensus,
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
