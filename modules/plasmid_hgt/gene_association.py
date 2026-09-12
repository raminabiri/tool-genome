"""Plasmid-borne gene/AMR/virulence association, Genomepipe Phase 13.2/13.3.

Whether a gene, AMR hit, or virulence hit is "plasmid-borne" is decided
purely by whether it sits on a contig Phase 8's PlasmidFinder screen
found a real replicon marker on -- a real, standard heuristic (a contig
carrying a plasmid replication origin IS a plasmid contig), not an
organism-specific assumption. This only ever asserts plasmid-borne
positively: absence of a replicon marker does NOT prove a contig is
chromosomal (novel/untyped plasmid replicons exist), so `plasmid_borne`
here means "confirmed plasmid-borne", not "known chromosomal" when False.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from modules.amr.hits import AMRHit
from modules.annotation.gene_catalog import GeneCatalogEntry
from modules.mobile_elements.plasmid_screen import PlasmidHit
from modules.virulence.hits import VirulenceHit


def identify_plasmid_contigs(plasmid_hits: tuple[PlasmidHit, ...]) -> dict[str, set[str]]:
    contigs: dict[str, set[str]] = {}
    for hit in plasmid_hits:
        contigs.setdefault(hit.genome_id, set()).add(hit.contig)
    return contigs


@dataclass(frozen=True)
class PlasmidAssociation:
    genome_id: str
    category: str  # "gene", "amr", or "virulence"
    identifier: str
    contig: str
    plasmid_borne: bool


def associate_genes_with_plasmids(
    gene_catalog: tuple[GeneCatalogEntry, ...],
    plasmid_contigs: dict[str, set[str]],
) -> tuple[PlasmidAssociation, ...]:
    return tuple(
        PlasmidAssociation(
            genome_id=entry.genome_id,
            category="gene",
            identifier=entry.locus_tag or entry.gene,
            contig=entry.contig,
            plasmid_borne=entry.contig in plasmid_contigs.get(entry.genome_id, set()),
        )
        for entry in gene_catalog
    )


def associate_amr_hits_with_plasmids(
    amr_hits: tuple[AMRHit, ...],
    plasmid_contigs: dict[str, set[str]],
) -> tuple[PlasmidAssociation, ...]:
    return tuple(
        PlasmidAssociation(
            genome_id=hit.genome_id,
            category="amr",
            identifier=hit.gene_symbol or hit.sequence_name,
            contig=hit.contig,
            plasmid_borne=hit.contig in plasmid_contigs.get(hit.genome_id, set()),
        )
        for hit in amr_hits
    )


def associate_virulence_hits_with_plasmids(
    virulence_hits: tuple[VirulenceHit, ...],
    plasmid_contigs: dict[str, set[str]],
) -> tuple[PlasmidAssociation, ...]:
    return tuple(
        PlasmidAssociation(
            genome_id=hit.genome_id,
            category="virulence",
            identifier=hit.gene_symbol,
            contig=hit.contig,
            plasmid_borne=hit.contig in plasmid_contigs.get(hit.genome_id, set()),
        )
        for hit in virulence_hits
    )


def write_plasmid_associations(associations: tuple[PlasmidAssociation, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "category", "identifier", "contig", "plasmid_borne"]
    lines = ["\t".join(header)]
    for a in associations:
        lines.append("\t".join([a.genome_id, a.category, a.identifier, a.contig, str(a.plasmid_borne)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
