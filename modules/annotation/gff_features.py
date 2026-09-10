"""Shared, tool-agnostic GFF3 feature parsing.

Both Prokka and Bakta emit standard GFF3: a 9-column feature line per
record, attributes as ';'-separated key=value pairs, and an optional
'##FASTA' directive marking the start of embedded sequence data. This
module reads only that common structure -- nothing tool-specific.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from urllib.parse import unquote


def parse_gff_attributes(raw: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for pair in raw.split(";"):
        if "=" not in pair:
            continue
        key, _, value = pair.partition("=")
        attributes[key.strip()] = unquote(value.strip())
    return attributes


def iter_gff_features(
    gff_path: Path | None,
    feature_types: tuple[str, ...] = ("CDS",),
) -> Iterator[tuple[str, str, int, int, str, dict[str, str]]]:
    """Yield (contig, feature_type, start, end, strand, attributes) tuples."""
    if gff_path is None or not gff_path.is_file():
        return

    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            contig, _source, feature_type, start, end, _score, strand, _frame, raw_attrs = fields
            if feature_type not in feature_types:
                continue
            yield contig, feature_type, int(start), int(end), strand, parse_gff_attributes(raw_attrs)
