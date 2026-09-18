"""Turns Phase 17's already-real per-genome IntegratedGenomeRow data into
a numeric feature matrix suitable for any standard ML classifier --
Genomepipe's own "user-requested" addition (not part of the audited
roadmap Excel): genotype-based phenotype prediction.

Deliberately organism-agnostic and hardcoding-free the same way every
other module here is: which fields are numeric vs categorical is
discovered from IntegratedGenomeRow's own dataclass field *types*, not
a hand-written list of gene/column names -- if a future phase adds a
new field to IntegratedGenomeRow, this picks it up automatically. No
bacterium, gene, or threshold name is hardcoded anywhere below.
"""

from __future__ import annotations

import csv
from dataclasses import fields
from pathlib import Path

import pandas as pd

from modules.integration.data_model import IntegratedGenomeRow

# Multi-value categorical fields Genomepipe's own upstream modules join
# with "," (see e.g. modules.defense's cas_types / modules.plasmid_hgt's
# plasmid_replicons) -- split back out into one present/absent column
# per real distinct value seen in the data, never a fixed vocabulary.
_MULTI_VALUE_SEPARATOR = ","


def _field_names_by_type(type_name: str) -> tuple[str, ...]:
    return tuple(
        f.name for f in fields(IntegratedGenomeRow)
        if f.name != "genome_id" and f.type == type_name
    )


NUMERIC_FEATURE_FIELDS = _field_names_by_type("int")
CATEGORICAL_FEATURE_FIELDS = _field_names_by_type("str")


def build_feature_matrix(rows: tuple[IntegratedGenomeRow, ...]) -> pd.DataFrame:
    """One row per genome_id, one column per real feature. Numeric
    fields (gene/hit/element counts) are used as-is. Categorical fields
    are one-hot encoded: single-value ones (mlst_scheme, lineage_id, ...)
    get one column per distinct real value seen; multi-value ones
    (cas_types, plasmid_replicons, ...) get one column per distinct
    comma-separated token, so a genome with two plasmid replicon types
    correctly gets both columns set rather than being treated as one
    combined category. Empty string ("" -- field not applicable/not
    run for that genome) never produces a column of its own."""
    if not rows:
        return pd.DataFrame()

    index = [row.genome_id for row in rows]
    data: dict[str, list] = {}

    for field_name in NUMERIC_FEATURE_FIELDS:
        data[field_name] = [getattr(row, field_name) for row in rows]

    for field_name in CATEGORICAL_FEATURE_FIELDS:
        values_per_row = [
            tuple(v.strip() for v in getattr(row, field_name).split(_MULTI_VALUE_SEPARATOR) if v.strip())
            for row in rows
        ]
        distinct_values = sorted({v for values in values_per_row for v in values})
        for value in distinct_values:
            column = f"{field_name}={value}"
            data[column] = [1 if value in values else 0 for values in values_per_row]

    return pd.DataFrame(data, index=index)


def load_integrated_rows(path: Path) -> tuple[IntegratedGenomeRow, ...]:
    """Reads a real integrated_genome_data.tsv (Phase 17's own
    write_integrated_rows output, modules.integration.data_model) back
    into IntegratedGenomeRow objects -- avoids re-deriving them from
    every upstream phase's raw output a second time just to build a
    feature matrix."""
    if not path.is_file():
        return ()
    field_names = [f.name for f in fields(IntegratedGenomeRow)]
    numeric_fields = set(NUMERIC_FEATURE_FIELDS)
    rows = []
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for record in reader:
            kwargs = {}
            for name in field_names:
                raw = record.get(name, "")
                if name in numeric_fields:
                    kwargs[name] = int(raw) if raw != "" else 0
                else:
                    kwargs[name] = raw
            rows.append(IntegratedGenomeRow(**kwargs))
    return tuple(rows)
