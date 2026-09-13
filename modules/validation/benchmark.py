"""Curated real benchmark genome manifest loader, Genomepipe Phase 18.8.

The manifest (tests/fixtures/benchmark_genomes/manifest.tsv) records known
real properties -- accession, organism, exact sequence length, real assembly
level -- of a small set of real, committed genome FASTA files used for this
project's own end-to-end validation tests. This loader is generic over the
manifest's TSV format; it does not hardcode today's specific genomes.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class BenchmarkGenome:
    accession: str
    filename: str
    organism: str
    strain: str
    sequence_length_bp: int
    assembly_level: str
    notes: str = ""


def load_benchmark_manifest(manifest_path: Path) -> tuple[BenchmarkGenome, ...]:
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Benchmark manifest not found: {manifest_path}")

    lines = [line for line in manifest_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        return ()

    header = lines[0].split("\t")
    genomes = []
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))
        genomes.append(BenchmarkGenome(
            accession=row.get("accession", ""),
            filename=row.get("filename", ""),
            organism=row.get("organism", ""),
            strain=row.get("strain", ""),
            sequence_length_bp=int(row.get("sequence_length_bp") or 0),
            assembly_level=row.get("assembly_level", ""),
            notes=row.get("notes", ""),
        ))
    return tuple(genomes)
