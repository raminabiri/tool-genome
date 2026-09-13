"""Integrated biological interpretation report, Genomepipe Phase 17.6.

A short, human-readable plain-text summary generated directly from the
real integrated data model (Phase 17.1-17.4) and cross-layer
association results (Phase 17.5) -- templated real numbers and
statistically-significant real cross-layer associations, not a
generated narrative or anything not directly traceable to a number
this pipeline actually computed.
"""

from __future__ import annotations

from pathlib import Path

from .cross_layer_association import CrossLayerAssociationResult
from .data_model import IntegratedGenomeRow


def build_interpretation_report(
    rows: tuple[IntegratedGenomeRow, ...],
    cross_layer_results: tuple[CrossLayerAssociationResult, ...],
    significance_threshold: float = 0.05,
) -> str:
    n = len(rows)
    lines = [f"Integrated analysis summary: {n} genome(s)", ""]

    if n:
        def count_with(predicate) -> int:
            return sum(1 for row in rows if predicate(row))

        lines.append(f"  AMR genes present in: {count_with(lambda r: r.amr_gene_count > 0)}/{n} genome(s)")
        lines.append(
            f"  Virulence genes present in: {count_with(lambda r: r.virulence_gene_count > 0)}/{n} genome(s)"
        )
        lines.append(
            f"  Toxin-antitoxin pairs present in: {count_with(lambda r: r.ta_pair_count > 0)}/{n} genome(s)"
        )
        lines.append(f"  CRISPR arrays present in: {count_with(lambda r: r.crispr_arrays > 0)}/{n} genome(s)")
        lines.append(
            f"  Plasmid replicon(s) present in: "
            f"{count_with(lambda r: bool(r.plasmid_replicons) or r.plasmid_contig_count > 0)}/{n} genome(s)"
        )
        distinct_lineages = {r.lineage_id for r in rows if r.lineage_id}
        if distinct_lineages:
            lines.append(f"  Distinct phylogenetic lineage(s): {len(distinct_lineages)}")

    lines.append("")
    significant = tuple(r for r in cross_layer_results if r.p_value < significance_threshold)
    if significant:
        lines.append(f"Cross-layer associations significant at p < {significance_threshold}:")
        for r in significant:
            lines.append(
                f"  {r.layer_a} <-> {r.layer_b}: p={r.p_value:.4g} "
                f"(both={r.both_present}, only_{r.layer_a}={r.only_a_present}, "
                f"only_{r.layer_b}={r.only_b_present}, neither={r.neither_present})"
            )
    elif cross_layer_results:
        lines.append(f"No cross-layer associations significant at p < {significance_threshold}.")

    return "\n".join(lines) + "\n"


def write_interpretation_report(text: str, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(text, encoding="utf-8")
