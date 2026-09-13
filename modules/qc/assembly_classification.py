"""Assembly-level classification of local genome files by their real
FASTA header content, for the wizard's existing-mode genome selection.

NCBI-deposited FASTA headers embed the depositor's own real assembly-
level description as plain text -- "complete genome"/"complete
sequence" for finished assemblies, "whole genome shotgun sequence" for
drafts -- confirmed against real downloaded genomes at 3 real assembly
levels (Complete Genome, Scaffold, Contig), not assumed. This is far
more reliable than guessing from record count alone: a real complete
genome can have multiple real sequences (a chromosome plus several
plasmids, each its own record -- e.g. this project's own real
GCA_000013245.1 has 2: "Helicobacter pylori HPAG1, complete genome" and
"... plasmid pHPAG1, complete sequence"), so record count alone can't
distinguish "complete" from "draft".

Distinguishing "scaffold" from "contig" within a WGS draft is NOT
reliably keyword-guaranteed across submitters: confirmed against two
real WGS assemblies, one whose own record descriptions said
"scaffold13"/"scaffold22"/... and one that said "Contig1"/"Contig10"/...
-- both said "whole genome shotgun sequence" identically. When neither
literal word appears, this is honestly reported as "draft_unspecified",
never guessed.

Only the FIRST header line of each file is read (real per-genome
assembly submissions are self-consistent -- every record in one file
carries the same overall assembly-level description convention, so the
first record's wording already tells you what all of them say). This
matters for real-world scale: existing-mode folders on this project's
development machine hold 13,000+ genome files, and reading every header
line of every file (some drafts have hundreds of contigs) would mean
scanning a real, large fraction of total file content just to classify.
Reading one line per file keeps this fast regardless of folder size.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

_COMPLETE_MARKERS = ("complete genome", "complete sequence")
_WGS_MARKER = "whole genome shotgun sequence"

LEVEL_COMPLETE = "complete"
LEVEL_SCAFFOLD = "scaffold"
LEVEL_CONTIG = "contig"
LEVEL_DRAFT_UNSPECIFIED = "draft_unspecified"
LEVEL_UNCLASSIFIED = "unclassified"

LEVEL_LABELS = {
    LEVEL_COMPLETE: "Complete/Reference",
    LEVEL_SCAFFOLD: "Scaffold",
    LEVEL_CONTIG: "Contig",
    LEVEL_DRAFT_UNSPECIFIED: "Draft (unspecified)",
    LEVEL_UNCLASSIFIED: "Unclassified",
}

# Fixed display order, independent of dict/insertion order.
LEVEL_ORDER = (LEVEL_COMPLETE, LEVEL_SCAFFOLD, LEVEL_CONTIG, LEVEL_DRAFT_UNSPECIFIED, LEVEL_UNCLASSIFIED)


def read_first_header(path: Path) -> str:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                return line[1:].strip()
    return ""


@dataclass(frozen=True)
class AssemblyClassification:
    genome_id: str
    path: Path
    level: str


def classify_assembly(genome_id: str, path: Path) -> AssemblyClassification:
    header = read_first_header(path).lower()

    if any(marker in header for marker in _COMPLETE_MARKERS):
        level = LEVEL_COMPLETE
    elif _WGS_MARKER in header:
        if "scaffold" in header:
            level = LEVEL_SCAFFOLD
        elif "contig" in header:
            level = LEVEL_CONTIG
        else:
            level = LEVEL_DRAFT_UNSPECIFIED
    else:
        level = LEVEL_UNCLASSIFIED

    return AssemblyClassification(genome_id=genome_id, path=path, level=level)


def classify_genomes(genomes) -> tuple[AssemblyClassification, ...]:
    """`genomes` is any iterable of objects with `.genome_id` and `.path`
    (modules.qc.input_manager.GenomeInput satisfies this)."""
    return tuple(classify_assembly(g.genome_id, g.path) for g in genomes)


def summarize_by_level(classifications: tuple[AssemblyClassification, ...]) -> dict[str, int]:
    summary: dict[str, int] = {}
    for c in classifications:
        summary[c.level] = summary.get(c.level, 0) + 1
    return summary


def genome_ids_by_level(classifications: tuple[AssemblyClassification, ...], level: str) -> tuple[str, ...]:
    return tuple(c.genome_id for c in classifications if c.level == level)
