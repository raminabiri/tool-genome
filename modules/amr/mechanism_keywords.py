"""Generic resistance-mechanism keyword screening, extending Phase 4.

Flags genes whose annotated product matches known resistance-mechanism
vocabulary (efflux pumps, porins/channels, drug-modifying enzymes,
target-modification enzymes). This complements curated databases
(AMRFinderPlus, CARD): it also catches genes that are simply annotated
with a recognizable product description but aren't in any curated
resistance database -- which matters most for organisms whose resistance
is largely intrinsic/chromosomal (efflux, porin loss) rather than from
acquired genes a database would flag.

The keyword table describes universal molecular *mechanism classes* that
exist across all bacteria (like the COG category names in
functional_category.py) -- it is not organism-specific, and applies
identically to any genome's gene_catalog.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..annotation.gene_catalog import GeneCatalogEntry

MECHANISM_KEYWORDS: dict[str, tuple[str, ...]] = {
    "efflux_pump": (
        "efflux", "rnd family", "rnd transporter", "multidrug transporter",
        "mfs transporter", "abc transporter permease", "abc-type multidrug",
    ),
    "porin_channel": (
        "porin", "outer membrane channel",
    ),
    "beta_lactamase": (
        "beta-lactamase", "betalactamase", "carbapenemase",
    ),
    # Compound phrases only: bare enzyme-class words like "acetyltransferase"
    # or "methyltransferase" match hundreds of ordinary metabolic/housekeeping
    # genes (TCA cycle enzymes, DNA restriction-modification systems, rRNA
    # maturation enzymes) that have nothing to do with drug resistance. Real
    # data from a Bakta run surfaced this: >95% of "modifying_enzyme"/
    # "target_modification" hits under the old bare-keyword version were
    # false positives (e.g. "Dihydrolipoamide acetyltransferase", "23S rRNA
    # (adenine(2503)-C(2))-methyltransferase RlmN" -- both housekeeping).
    "aminoglycoside_modifying_enzyme": (
        "aminoglycoside acetyltransferase", "aminoglycoside phosphotransferase",
        "aminoglycoside adenylyltransferase", "aminoglycoside nucleotidyltransferase",
        "aminoglycoside-modifying",
    ),
    "chloramphenicol_modifying_enzyme": (
        "chloramphenicol acetyltransferase",
    ),
}


@dataclass(frozen=True)
class MechanismHit:
    genome_id: str
    locus_tag: str
    gene: str
    product: str
    mechanism_category: str
    matched_keyword: str


def classify_gene_product(product: str) -> tuple[str, str] | None:
    lowered = product.lower()
    for category, keywords in MECHANISM_KEYWORDS.items():
        for keyword in keywords:
            if keyword in lowered:
                return category, keyword
    return None


def screen_gene_catalog_for_mechanisms(
    entries: tuple[GeneCatalogEntry, ...],
) -> tuple[MechanismHit, ...]:
    hits: list[MechanismHit] = []
    for entry in entries:
        match = classify_gene_product(entry.product)
        if match is None:
            continue
        category, keyword = match
        hits.append(
            MechanismHit(
                genome_id=entry.genome_id,
                locus_tag=entry.locus_tag,
                gene=entry.gene,
                product=entry.product,
                mechanism_category=category,
                matched_keyword=keyword,
            )
        )
    return tuple(hits)


def write_mechanism_hits(hits: tuple[MechanismHit, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "locus_tag", "gene", "product", "mechanism_category", "matched_keyword"]
    lines = ["\t".join(header)]
    for hit in hits:
        lines.append(
            "\t".join(
                [
                    hit.genome_id, hit.locus_tag, hit.gene, hit.product,
                    hit.mechanism_category, hit.matched_keyword,
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
