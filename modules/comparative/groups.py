"""Unified comparison-group definitions, Genomepipe Phase 16.1.

Every existing per-layer association mechanism (AMR phenotypes in
modules.amr.association, virulence/TA/defense/mobile-element groups)
already takes its own caller-supplied dict[genome_id, bool] -- one
group comparison per call. This module adds a single, reusable,
MULTI-group definition (group_name -> {genome_id: bool}) that can be
tested against every layer from one place instead of specifying the
same grouping separately five times, and supports loading it from a
plain TSV file -- not Excel, same reasoning as modules.core.cli's
genome list file: no extra dependency, easy to version/share.
"""

from __future__ import annotations

from pathlib import Path

# group_name -> {genome_id: present_in_group}
ComparisonGroups = dict[str, dict[str, bool]]

_TRUE_VALUES = {"true", "1", "yes"}


def load_comparison_groups_tsv(path: Path) -> ComparisonGroups:
    """Long format, one row per (genome, group) membership:
    genome_id<TAB>group_name<TAB>value(true/false/1/0/yes/no)
    """
    groups: ComparisonGroups = {}
    if not path.is_file():
        return groups

    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return groups

    header = lines[0].split("\t")
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split("\t")
        row = dict(zip(header, fields))
        genome_id = row.get("genome_id", "").strip()
        group_name = row.get("group_name", "").strip()
        value = row.get("value", "").strip().lower()
        if not genome_id or not group_name:
            continue
        groups.setdefault(group_name, {})[genome_id] = value in _TRUE_VALUES

    return groups


def write_comparison_groups_tsv(groups: ComparisonGroups, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["genome_id\tgroup_name\tvalue"]
    for group_name, membership in groups.items():
        for genome_id, value in membership.items():
            lines.append(f"{genome_id}\t{group_name}\t{value}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
