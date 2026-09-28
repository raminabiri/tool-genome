"""Generic curated-Pfam-subset HMM screening, shared by any domain that
wants to hmmscan annotated proteins against a small hand-picked set of
Pfam-A families rather than the whole database -- toxin-antitoxin systems
in modules.toxin_antitoxin, Cas genes in modules.defense, and potentially
future phases. Reuses whatever Pfam-A HMM database is already available
locally (e.g. the one bundled for Bakta annotation) rather than requiring
a separate download.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


def _wrap_conda(command: list[str], conda_env: str | None) -> list[str]:
    if conda_env:
        return [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def extract_hmm_subset(
    pfam_db: Path,
    domain_names: tuple[str, ...],
    output_dir: Path,
    subset_name: str,
    conda_env: str | None = None,
) -> Path:
    """Pulls just the named Pfam models out of the full database into
    output_dir/<subset_name>.hmm, then hmmpresses it. Idempotent: skips
    rebuilding if the pressed database already exists."""
    output_dir.mkdir(parents=True, exist_ok=True)
    subset_hmm = output_dir / f"{subset_name}.hmm"
    pressed_marker = output_dir / f"{subset_name}.hmm.h3m"

    if not pressed_marker.exists():
        names_file = output_dir / f"{subset_name}_names.txt"
        names_file.write_text("\n".join(domain_names) + "\n", encoding="utf-8")

        fetch_command = _wrap_conda(["hmmfetch", "-f", str(pfam_db), str(names_file)], conda_env)
        with subset_hmm.open("w", encoding="utf-8") as out:
            result = subprocess.run(fetch_command, stdout=out, stderr=subprocess.PIPE, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"hmmfetch failed: {result.stderr.strip()}")

        press_command = _wrap_conda(["hmmpress", str(subset_hmm)], conda_env)
        press_result = subprocess.run(press_command, capture_output=True, text=True)
        if press_result.returncode != 0:
            raise RuntimeError(f"hmmpress failed: {press_result.stderr.strip()}")

    return subset_hmm


@dataclass(frozen=True)
class HmmScanConfig:
    output_root: Path
    hmm_db: Path
    conda_env: str | None = None
    evalue: float = 1e-5


@dataclass(frozen=True)
class HmmScanPlan:
    genome_id: str
    protein_fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_hmmscan(genome_id: str, protein_fasta: Path, config: HmmScanConfig, suffix: str) -> HmmScanPlan:
    output_file = config.output_root / f"{genome_id}.{suffix}.domtblout"
    command = [
        "hmmscan",
        "--domtblout", str(output_file),
        "-E", str(config.evalue),
        "--noali",
        str(config.hmm_db),
        str(protein_fasta),
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return HmmScanPlan(
        genome_id=genome_id,
        protein_fasta=protein_fasta,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class HmmScanResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_hmmscan(plan: HmmScanPlan, timeout: int | None = None) -> HmmScanResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    # hmmscan's --domtblout is the machine-readable output; regular
    # stdout is a human-readable report we don't need, so it's discarded
    # (not written anywhere) rather than mixed into stderr capture.
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return HmmScanResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class DomtbloutHit:
    genome_id: str
    locus_tag: str
    domain: str
    evalue: float
    score: float


def parse_domtblout(
    genome_id: str,
    domtblout_path: Path | None,
    max_evalue: float = 1e-5,
    keep_domain: "callable[[str], bool] | None" = None,
) -> tuple[DomtbloutHit, ...]:
    """Parses hmmscan's --domtblout format (whitespace-separated, but the
    last column, the free-text query description, can itself contain
    spaces -- so only the first 22 fixed fields are split explicitly).
    `keep_domain`, if given, filters by domain name (e.g. "is this one of
    my curated families") before the evalue check."""
    if domtblout_path is None or not domtblout_path.is_file():
        return ()

    hits: list[DomtbloutHit] = []
    with domtblout_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split(None, 22)
            if len(fields) < 22:
                continue
            domain_name = fields[0]
            if keep_domain is not None and not keep_domain(domain_name):
                continue
            locus_tag = fields[3]
            domain_evalue = float(fields[12])
            score = float(fields[13])

            if domain_evalue > max_evalue:
                continue

            hits.append(
                DomtbloutHit(
                    genome_id=genome_id,
                    locus_tag=locus_tag,
                    domain=domain_name,
                    evalue=domain_evalue,
                    score=score,
                )
            )
    return tuple(hits)
