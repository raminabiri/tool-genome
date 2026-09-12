"""HGT candidate detection via GC-content compositional-anomaly scoring,
Genomepipe Phase 13.4.

A real, standard, independent method for flagging horizontal gene
transfer candidates (genes whose nucleotide composition deviates from
their own genome's typical composition) -- classic composition-based HGT
detection (the same family of idea behind tools like Alien_Hunter/
IVOM/SIGI-HMM), used here specifically because Phase 10 (Pangenomics,
which would enable the accessory-gene-based method) is deliberately
deferred (see README). Every gene's GC% is compared as a z-score against
its OWN genome's per-gene GC distribution -- nothing here assumes a
"normal" GC% ahead of time; that distribution is computed fresh per
genome, per run, so nothing is organism-specific or hardcoded.

`min_abs_zscore` is optional here (None = report every gene's z-score,
no filtering) -- mirrors modules/annotation/annotation_qc.py's philosophy
of never inventing a threshold inside the function itself. The runner
applies a real, non-organism-specific statistical convention (|z| >= 2,
~95% two-tailed under a normal approximation) as its own operational
default -- documented there, not baked in here.
"""

from __future__ import annotations

import statistics
from dataclasses import dataclass
from pathlib import Path

from modules.annotation.gene_catalog import GeneCatalogEntry


def load_contig_sequences(fasta_path: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    with fasta_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                current = line[1:].split()[0]
                sequences[current] = []
            elif current is not None:
                sequences[current].append(line.strip())
    return {name: "".join(parts) for name, parts in sequences.items()}


def gc_content(sequence: str) -> float:
    if not sequence:
        return 0.0
    gc = sum(1 for base in sequence.upper() if base in ("G", "C"))
    return 100.0 * gc / len(sequence)


@dataclass(frozen=True)
class HGTCandidate:
    genome_id: str
    locus_tag: str
    contig: str
    gc_content: float
    genome_mean_gc: float
    z_score: float


def detect_hgt_candidates(
    gene_catalog: tuple[GeneCatalogEntry, ...],
    contig_sequences_by_genome: dict[str, dict[str, str]],
    min_abs_zscore: float | None = None,
) -> tuple[HGTCandidate, ...]:
    by_genome: dict[str, list[GeneCatalogEntry]] = {}
    for entry in gene_catalog:
        by_genome.setdefault(entry.genome_id, []).append(entry)

    candidates: list[HGTCandidate] = []
    for genome_id, entries in by_genome.items():
        contig_sequences = contig_sequences_by_genome.get(genome_id, {})
        entry_gc: dict[GeneCatalogEntry, float] = {}
        for entry in entries:
            sequence = contig_sequences.get(entry.contig, "")
            gene_seq = sequence[entry.start - 1:entry.end] if sequence else ""
            if not gene_seq:
                continue
            entry_gc[entry] = gc_content(gene_seq)

        gc_values = list(entry_gc.values())
        if len(gc_values) < 2:
            continue

        mean_gc = statistics.mean(gc_values)
        stdev_gc = statistics.stdev(gc_values)
        if stdev_gc == 0:
            continue

        for entry, gc in entry_gc.items():
            z = (gc - mean_gc) / stdev_gc
            if min_abs_zscore is not None and abs(z) < min_abs_zscore:
                continue
            candidates.append(HGTCandidate(
                genome_id=genome_id,
                locus_tag=entry.locus_tag,
                contig=entry.contig,
                gc_content=round(gc, 2),
                genome_mean_gc=round(mean_gc, 2),
                z_score=round(z, 3),
            ))
    return tuple(candidates)


def write_hgt_candidates(candidates: tuple[HGTCandidate, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "locus_tag", "contig", "gc_content", "genome_mean_gc", "z_score"]
    lines = ["\t".join(header)]
    for c in candidates:
        lines.append("\t".join([
            c.genome_id, c.locus_tag, c.contig, str(c.gc_content), str(c.genome_mean_gc), str(c.z_score),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
