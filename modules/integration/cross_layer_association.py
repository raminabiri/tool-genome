"""Cross-layer association analysis, Genomepipe Phase 17.5.

Tests whether presence of one integrated layer (e.g. plasmid) is
statistically associated with another (e.g. AMR genes) across the
project's own genomes -- reuses the exact same real, dependency-free
Fisher's-exact test (modules.utils.association) the rest of this
pipeline uses for group association, just with one integrated layer's
boolean flag standing in for "group membership" and another's for
"feature presence". Purely derived from Phase 17.1's real integrated
rows -- no new data collection.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from modules.utils.association import fisher_exact_greater_p

from .data_model import IntegratedGenomeRow

LAYER_FLAGS: dict[str, Callable[[IntegratedGenomeRow], bool]] = {
    "amr": lambda row: row.amr_gene_count > 0,
    "virulence": lambda row: row.virulence_gene_count > 0,
    "toxin_antitoxin": lambda row: row.ta_pair_count > 0,
    "crispr": lambda row: row.crispr_arrays > 0,
    "plasmid": lambda row: bool(row.plasmid_replicons) or row.plasmid_contig_count > 0,
    "is_element": lambda row: row.is_elements > 0,
    "prophage": lambda row: row.prophage_hallmark_genes > 0,
}


@dataclass(frozen=True)
class CrossLayerAssociationResult:
    layer_a: str
    layer_b: str
    both_present: int
    only_a_present: int
    only_b_present: int
    neither_present: int
    p_value: float


def cross_layer_associations(rows: tuple[IntegratedGenomeRow, ...]) -> tuple[CrossLayerAssociationResult, ...]:
    layer_names = tuple(LAYER_FLAGS.keys())
    results = []
    for i, layer_a in enumerate(layer_names):
        for layer_b in layer_names[i + 1:]:
            both = only_a = only_b = neither = 0
            for row in rows:
                flag_a = LAYER_FLAGS[layer_a](row)
                flag_b = LAYER_FLAGS[layer_b](row)
                if flag_a and flag_b:
                    both += 1
                elif flag_a:
                    only_a += 1
                elif flag_b:
                    only_b += 1
                else:
                    neither += 1
            results.append(CrossLayerAssociationResult(
                layer_a=layer_a, layer_b=layer_b,
                both_present=both, only_a_present=only_a, only_b_present=only_b, neither_present=neither,
                p_value=fisher_exact_greater_p(both, only_a, only_b, neither),
            ))
    return tuple(results)


def write_cross_layer_associations(results: tuple[CrossLayerAssociationResult, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "layer_a", "layer_b", "both_present", "only_a_present", "only_b_present", "neither_present", "p_value",
    ]
    lines = ["\t".join(header)]
    for r in results:
        lines.append("\t".join([
            r.layer_a, r.layer_b, str(r.both_present), str(r.only_a_present),
            str(r.only_b_present), str(r.neither_present), f"{r.p_value:.6g}",
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
