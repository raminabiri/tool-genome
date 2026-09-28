"""HMM-based toxin-antitoxin screening via a curated Pfam-A subset,
Phase 6 (complementary to the TADB/BLAST screen).

Extracts just the toxin/antitoxin domain models (pfam_domains.py) from a
full Pfam-A database into a small, fast custom HMM database once, then
hmmscan's each genome's own annotated proteins against it. Unlike
database.py/screen.py (blastn against genome nucleotide sequence), this
needs the genome's proteins already called -- i.e. annotation
(Phase 3) must have run first.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

from ..annotation.gene_catalog import GeneCatalogEntry
from .hits import TAHit
from .pfam_domains import ANTITOXIN_PFAM_DOMAINS, TOXIN_PFAM_DOMAINS, domain_role, domain_ta_type
from modules.utils.conda_exec import resolve_conda_executable


def _wrap_conda(command: list[str], conda_env: str | None) -> list[str]:
    if conda_env:
        return [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def extract_ta_hmm_subset(pfam_db: Path, output_dir: Path, conda_env: str | None = None) -> Path:
    """Pulls just the toxin/antitoxin Pfam models out of the full
    database into output_dir/ta_pfam.hmm, then hmmpresses it. Idempotent:
    skips rebuilding if the pressed database already exists."""
    output_dir.mkdir(parents=True, exist_ok=True)
    subset_hmm = output_dir / "ta_pfam.hmm"
    pressed_marker = output_dir / "ta_pfam.hmm.h3m"

    if not pressed_marker.exists():
        names_file = output_dir / "ta_domain_names.txt"
        all_domains = (*TOXIN_PFAM_DOMAINS, *ANTITOXIN_PFAM_DOMAINS)
        names_file.write_text("\n".join(all_domains) + "\n", encoding="utf-8")

        fetch_command = _wrap_conda(
            ["hmmfetch", "-f", str(pfam_db), str(names_file)], conda_env
        )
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
class PfamTAScreenConfig:
    output_root: Path
    hmm_db: Path
    conda_env: str | None = None
    evalue: float = 1e-5


@dataclass(frozen=True)
class PfamTAScreenPlan:
    genome_id: str
    protein_fasta: Path
    output_file: Path
    command: tuple[str, ...]


def plan_pfam_ta_screen(genome_id: str, protein_fasta: Path, config: PfamTAScreenConfig) -> PfamTAScreenPlan:
    output_file = config.output_root / f"{genome_id}.ta_pfam.domtblout"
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
    return PfamTAScreenPlan(
        genome_id=genome_id,
        protein_fasta=protein_fasta,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class PfamTAScreenResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_pfam_ta_screen(plan: PfamTAScreenPlan, timeout: int | None = None) -> PfamTAScreenResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    # hmmscan's --domtblout is the machine-readable output; regular
    # stdout is a human-readable report we don't need, so it's discarded
    # (not written anywhere) rather than mixed into stderr capture.
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return PfamTAScreenResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class PfamTAHit:
    genome_id: str
    locus_tag: str
    domain: str
    role: str
    evalue: float
    score: float


def parse_pfam_ta_domtblout(genome_id: str, domtblout_path: Path | None, max_evalue: float = 1e-5) -> tuple[PfamTAHit, ...]:
    """Parses hmmscan's --domtblout format (whitespace-separated, but the
    last column, the free-text query description, can itself contain
    spaces -- so only the first 22 fixed fields are split explicitly)."""
    if domtblout_path is None or not domtblout_path.is_file():
        return ()

    hits: list[PfamTAHit] = []
    with domtblout_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split(None, 22)
            if len(fields) < 22:
                continue
            domain_name = fields[0]
            locus_tag = fields[3]
            domain_evalue = float(fields[12])
            score = float(fields[13])

            role = domain_role(domain_name)
            if role is None or domain_evalue > max_evalue:
                continue

            hits.append(
                PfamTAHit(
                    genome_id=genome_id,
                    locus_tag=locus_tag,
                    domain=domain_name,
                    role=role,
                    evalue=domain_evalue,
                    score=score,
                )
            )
    return tuple(hits)


def resolve_pfam_hits_to_ta_hits(
    pfam_hits: tuple[PfamTAHit, ...],
    gene_catalog: tuple[GeneCatalogEntry, ...],
) -> tuple[TAHit, ...]:
    """Joins hmmscan hits (locus_tag only) with the gene/protein catalog
    (Phase 3.5, has contig/start/end per locus_tag) to produce genomic
    coordinates -- turning them into the same TAHit shape the BLAST/TADB
    screen produces, so both evidence sources share one pairing/matrix/
    report pipeline (modules.toxin_antitoxin.pairing). A locus_tag with no
    catalog entry (shouldn't happen if the catalog came from the same
    annotation run, but a real folder can always have gone stale) is
    silently skipped rather than raising, mirroring how missing genome ids
    are handled elsewhere in this pipeline (reported via logging in the
    runner, not exceptions in the parsing/joining layer)."""
    by_locus = {entry.locus_tag: entry for entry in gene_catalog}
    ta_hits: list[TAHit] = []
    for hit in pfam_hits:
        entry = by_locus.get(hit.locus_tag)
        if entry is None:
            continue
        ta_hits.append(
            TAHit(
                genome_id=hit.genome_id,
                contig=entry.contig,
                role=hit.role,
                ta_type=domain_ta_type(hit.domain),
                reference_id=f"PFAM:{hit.domain}",
                description=hit.domain,
                start=entry.start,
                end=entry.end,
                percent_identity=hit.score,
                evalue=hit.evalue,
                source="pfam_hmm",
            )
        )
    return tuple(ta_hits)
