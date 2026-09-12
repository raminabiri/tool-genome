"""Broader resistance-mechanism screening via abricate, extending Phase 4.

AMRFinderPlus's core panel is tuned to acquired resistance genes typical
of Enterobacteriaceae-type organisms. abricate's curated databases (CARD
in particular) have much broader coverage of intrinsic mechanisms --
efflux pump components, porins, etc. -- which matters for organisms whose
resistance is mostly chromosomal/intrinsic rather than from
horizontally-acquired genes. `database` is caller-supplied (any database
abricate has set up, e.g. "card", "vfdb", "resfinder") -- nothing here is
tied to one database or organism.

Hits are parsed into the same AMRHit shape used for AMRFinderPlus results
(modules.amr.hits.AMRHit), so results from both tools merge into one
genotype matrix/report. The abricate execution plumbing itself lives in
modules.utils.abricate (shared with modules.virulence's VFDB screening);
re-exported here so existing callers/imports don't need to change.
"""

from __future__ import annotations

import csv
from pathlib import Path

from modules.utils.abricate import (  # noqa: F401
    AbricateScreenConfig,
    AbricateScreenPlan,
    AbricateScreenResult,
    execute_abricate_screen,
    plan_abricate_screen,
)

from .hits import AMRHit, to_float


def parse_abricate_tsv(genome_id: str, tsv_path: Path | None, database_label: str) -> tuple[AMRHit, ...]:
    if tsv_path is None or not tsv_path.is_file():
        return ()

    hits: list[AMRHit] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            resistance = row.get("RESISTANCE", "") or database_label.upper()
            hits.append(
                AMRHit(
                    genome_id=genome_id,
                    gene_symbol=row.get("GENE", ""),
                    sequence_name=row.get("PRODUCT", ""),
                    element_type="AMR",
                    element_subtype=database_label.upper(),
                    drug_class=resistance,
                    subclass=row.get("RESISTANCE", ""),
                    method=f"ABRICATE:{database_label}",
                    percent_coverage=to_float(row.get("%COVERAGE")),
                    percent_identity=to_float(row.get("%IDENTITY")),
                    contig=row.get("SEQUENCE", ""),
                )
            )
    return tuple(hits)
