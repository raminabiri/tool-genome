"""TADB-based toxin-antitoxin reference database, for Genomepipe Phase 6.1.

TADB (bioinfo-mml.sjtu.edu.cn/TADB2) is the standard curated database of
bacterial (and archaeal) toxin-antitoxin loci. Unlike VFDB/CARD it has no
abricate integration or REST search API -- it ships as plain per-type
FASTA files. This downloads those once, combines them into a single
reference FASTA re-tagged with a generic role/type label (so downstream
parsing never depends on TADB's own header format), and builds a BLAST
nucleotide database from it.

`ta_types` is caller-supplied (default: Type II only, the best-
characterized and most numerous class in TADB and in real bacterial
genomes) -- nothing here is tied to one organism or, beyond the default,
one TA class.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from urllib.request import urlretrieve
from modules.utils.conda_exec import resolve_conda_executable

TADB_BASE_URL = "https://bioinfo-mml.sjtu.edu.cn/TADB2/download/TADB2/20171013/nucleotide"

ALL_TA_TYPES = ("type_I", "type_II", "type_III", "type_IV", "type_V", "type_VI")


@dataclass(frozen=True)
class TADatabaseConfig:
    output_root: Path
    ta_types: tuple[str, ...] = ("type_II",)
    conda_env: str | None = None


def _wrap_conda(command: list[str], conda_env: str | None) -> list[str]:
    if conda_env:
        return [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def _retag_fasta(fasta_path: Path, role: str, ta_type: str) -> list[str]:
    """Rewrites a raw TADB FASTA's headers to '>role|ta_type|index|description'
    with whitespace removed from the description -- BLAST's sseqid in
    tabular output is only the first whitespace-delimited token of the
    subject header, so any spaces left in the description would silently
    truncate it there.
    """
    lines_out: list[str] = []
    index = 0
    for line in fasta_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            index += 1
            description = "_".join(line[1:].strip().split())
            lines_out.append(f">{role}|{ta_type}|{index}|{description}")
        else:
            lines_out.append(line)
    return lines_out


def download_reference_fasta(config: TADatabaseConfig) -> Path:
    config.output_root.mkdir(parents=True, exist_ok=True)
    combined = config.output_root / "tadb_reference.fna"
    if combined.exists():
        return combined

    records: list[str] = []
    for ta_type in config.ta_types:
        for role, suffix in (("toxin", "T"), ("antitoxin", "AT")):
            raw_path = config.output_root / f"{ta_type}_{suffix}.fas"
            if not raw_path.exists():
                urlretrieve(f"{TADB_BASE_URL}/{ta_type}_{suffix}.fas", raw_path)
            records.extend(_retag_fasta(raw_path, role, ta_type))

    combined.write_text("\n".join(records) + "\n", encoding="utf-8")
    return combined


def build_blast_db(reference_fasta: Path, conda_env: str | None = None) -> Path:
    db_path = reference_fasta.with_suffix("")
    command = _wrap_conda(
        ["makeblastdb", "-in", str(reference_fasta), "-dbtype", "nucl", "-out", str(db_path)],
        conda_env,
    )
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"makeblastdb failed: {result.stderr.strip()}")
    return db_path


def prepare_reference_database(config: TADatabaseConfig) -> Path:
    """Download + combine + index, in one call. Returns the BLAST db path
    (pass to blastn -db). Idempotent: skips the download if the combined
    FASTA already exists in output_root."""
    fasta = download_reference_fasta(config)
    return build_blast_db(fasta, config.conda_env)
