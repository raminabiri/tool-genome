"""Tree-based lineage assignment, cluster detection, and metadata
integration, Genomepipe Phase 12.3/12.4/12.5.

Lineage assignment and cluster detection are the SAME generic method
here (single-linkage grouping of leaves connected by a chain of
pairwise patristic tree distances at or below a threshold) applied at
two different, both caller-supplied, distance thresholds -- a broader
one for "lineage", a tighter one for "cluster". This is deliberately
not a species-specific lineage-typing scheme (e.g. GPSC for
pneumococcus): it is an honest, organism-agnostic distance-threshold
grouping, real and standard for genomic epidemiology, but the caller
must supply thresholds that make sense for their organism and data --
nothing here invents one.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from Bio import Phylo


def load_tree(tree_path: Path):
    return Phylo.read(str(tree_path), "newick")


def pairwise_patristic_distances(tree) -> dict[tuple[str, str], float]:
    terminals = tree.get_terminals()
    distances: dict[tuple[str, str], float] = {}
    for i, a in enumerate(terminals):
        for b in terminals[i + 1:]:
            distances[(a.name, b.name)] = tree.distance(a, b)
    return distances


def assign_clusters(tree, threshold: float) -> dict[str, str]:
    names = [t.name for t in tree.get_terminals()]
    parent = {name: name for name in names}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: str, y: str) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for (a, b), distance in pairwise_patristic_distances(tree).items():
        if distance <= threshold:
            union(a, b)

    roots = {name: find(name) for name in names}
    distinct_roots = sorted(set(roots.values()))
    root_to_id = {root: f"cluster_{i + 1}" for i, root in enumerate(distinct_roots)}
    return {name: root_to_id[root] for name, root in roots.items()}


@dataclass(frozen=True)
class LineageAssignment:
    genome_id: str
    lineage_id: str | None
    cluster_id: str | None


def build_lineage_assignments(
    tree,
    lineage_threshold: float | None = None,
    cluster_threshold: float | None = None,
) -> tuple[LineageAssignment, ...]:
    lineage_map = assign_clusters(tree, lineage_threshold) if lineage_threshold is not None else {}
    cluster_map = assign_clusters(tree, cluster_threshold) if cluster_threshold is not None else {}
    names = tuple(t.name for t in tree.get_terminals())
    return tuple(
        LineageAssignment(
            genome_id=name,
            lineage_id=lineage_map.get(name),
            cluster_id=cluster_map.get(name),
        )
        for name in names
    )


def write_lineage_assignments(
    assignments: tuple[LineageAssignment, ...],
    output: Path,
    metadata: dict[str, dict[str, str]] | None = None,
) -> None:
    metadata = metadata or {}
    extra_keys = sorted({key for row in metadata.values() for key in row})
    header = ["genome_id", "lineage_id", "cluster_id", *extra_keys]
    lines = ["\t".join(header)]
    for assignment in assignments:
        row = [
            assignment.genome_id,
            assignment.lineage_id or "",
            assignment.cluster_id or "",
            *[metadata.get(assignment.genome_id, {}).get(key, "") for key in extra_keys],
        ]
        lines.append("\t".join(row))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
