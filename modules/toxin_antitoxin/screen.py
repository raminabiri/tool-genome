"""blastn-based screening of a genome against the TADB reference database,
for Genomepipe Phase 6.2.

Same query/db orientation as abricate's VFDB/CARD screening (genome as
query, curated reference genes as the BLAST database), which keeps hit
coordinates (qstart/qend) in genome/contig space -- needed for the
proximity-based toxin-antitoxin pairing in pairing.py.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable

BLAST_OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"


@dataclass(frozen=True)
class TAScreenConfig:
    output_root: Path
    blast_db: Path
    conda_env: str | None = None
    # TADB spans a much wider phylogenetic range (including archaea) than
    # VFDB/CARD's bacteria-focused curation, so a strict default (like
    # abricate's usual ~80%) misses real, adjacent toxin/antitoxin pairs
    # in real testing -- confirmed against 5 real H. pylori genomes: 70%
    # found only lone antitoxin hits in most of them; 50% recovered
    # correctly-paired toxin+antitoxin loci (0-14bp apart, i.e. real
    # overlapping/adjacent gene architecture) in 4 of the 5.
    min_identity: float = 50.0
    evalue: float = 1e-10


@dataclass(frozen=True)
class TAScreenPlan:
    genome_id: str
    input_fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_ta_screen(genome_id: str, fasta: Path, config: TAScreenConfig) -> TAScreenPlan:
    output_file = config.output_root / f"{genome_id}.tadb.tsv"
    command = [
        "blastn",
        "-query", str(fasta),
        "-db", str(config.blast_db),
        "-outfmt", BLAST_OUTFMT,
        "-evalue", str(config.evalue),
        "-perc_identity", str(config.min_identity),
        "-out", str(output_file),
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return TAScreenPlan(
        genome_id=genome_id,
        input_fasta=fasta,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class TAScreenResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_ta_screen(plan: TAScreenPlan, timeout: int | None = None) -> TAScreenResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return TAScreenResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )
