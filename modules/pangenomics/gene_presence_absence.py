"""Parses Panaroo's real gene_presence_absence.Rtab matrix and derives
per-gene core/accessory classification and unique (singleton) genes,
Genomepipe Phase 10.3/10.4/10.5/10.6.

Per-gene classification uses the SAME real percentage bands Panaroo's
own summary_statistics.txt reports its totals with (99-100% core,
95-99% soft-core, 15-95% shell, 0-15% cloud) -- the field's standard
convention (shared with Roary), not invented here; this module just
applies it gene-by-gene using the real presence data Panaroo already
computed, since Panaroo itself only reports the aggregate counts, not a
per-gene label file.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

CATEGORY_CORE = "core"
CATEGORY_SOFT_CORE = "soft_core"
CATEGORY_SHELL = "shell"
CATEGORY_CLOUD = "cloud"


@dataclass(frozen=True)
class PresenceAbsenceMatrix:
    genome_ids: tuple[str, ...]
    genes: dict[str, dict[str, bool]]  # gene -> genome_id -> present


def parse_presence_absence_rtab(
    path: Path | None,
    genome_id_by_column: dict[str, str] | None = None,
) -> PresenceAbsenceMatrix | None:
    """`genome_id_by_column` is optional: Panaroo names its own matrix
    columns after each input GFF3 file's stem, which for this pipeline's
    own annotation output is always "genome_<genome_id>" (Phase 3's
    filename convention) -- not this pipeline's own genome_id. Pass a
    real {column_name: genome_id} mapping (built from the same GFF paths
    given to Panaroo) to normalize columns back to genome_id; columns
    with no entry in the mapping are kept as-is."""
    if path is None or not path.is_file():
        return None

    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return None

    genome_id_by_column = genome_id_by_column or {}
    header = lines[0].split("\t")
    genome_ids = tuple(genome_id_by_column.get(col, col) for col in header[1:])

    genes: dict[str, dict[str, bool]] = {}
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split("\t")
        gene = fields[0]
        presence = {
            genome_id: fields[i + 1] not in ("0", "")
            for i, genome_id in enumerate(genome_ids)
        }
        genes[gene] = presence

    return PresenceAbsenceMatrix(genome_ids=genome_ids, genes=genes)


@dataclass(frozen=True)
class GeneClassification:
    gene: str
    category: str
    genome_count: int
    presence_fraction: float


def classify_pangenome_genes(matrix: PresenceAbsenceMatrix) -> tuple[GeneClassification, ...]:
    total_genomes = len(matrix.genome_ids)
    classifications = []
    for gene, presence in matrix.genes.items():
        genome_count = sum(1 for present in presence.values() if present)
        fraction = genome_count / total_genomes if total_genomes else 0.0

        if fraction >= 0.99:
            category = CATEGORY_CORE
        elif fraction >= 0.95:
            category = CATEGORY_SOFT_CORE
        elif fraction >= 0.15:
            category = CATEGORY_SHELL
        else:
            category = CATEGORY_CLOUD

        classifications.append(GeneClassification(
            gene=gene, category=category, genome_count=genome_count, presence_fraction=round(fraction, 4),
        ))
    return tuple(classifications)


def find_unique_genes(
    matrix: PresenceAbsenceMatrix,
) -> tuple[tuple[str, str], ...]:
    """Genes present in exactly one genome -- returns (gene, genome_id) pairs."""
    unique = []
    for gene, presence in matrix.genes.items():
        present_in = [genome_id for genome_id, is_present in presence.items() if is_present]
        if len(present_in) == 1:
            unique.append((gene, present_in[0]))
    return tuple(unique)


def write_gene_classifications(classifications: tuple[GeneClassification, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["gene", "category", "genome_count", "presence_fraction"]
    lines = ["\t".join(header)]
    for c in classifications:
        lines.append("\t".join([c.gene, c.category, str(c.genome_count), str(c.presence_fraction)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_unique_genes(unique_genes: tuple[tuple[str, str], ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["gene\tgenome_id"]
    for gene, genome_id in unique_genes:
        lines.append(f"{gene}\t{genome_id}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
