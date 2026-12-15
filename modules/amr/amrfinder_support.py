"""Locating AMRFinderPlus's database and mapping a project's organism to
one of AMRFinderPlus's own --organism names, for ANY organism.

Why this exists: amrfinder without --database looks in its conda env's
share/amrfinderplus/data/latest; when that was never downloaded
(`amrfinder -u` needs internet) every call exits non-zero and -- before
this module -- Phase 4 silently recorded zero hits for every genome.
Bakta's database ships its own AMRFinderPlus database, so an offline
machine that can run Bakta can always run AMRFinderPlus too.

--organism enables AMRFinderPlus's point-mutation screening, but only
for names in its own list (amrfinder -l); passing an unsupported name
makes amrfinder exit with an error, so an unsupported organism gets no
flag (acquired-gene screening still runs).
"""

from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

# Checked in order; first one that holds an AMRFinderPlus database wins.
DEFAULT_DATABASE_CANDIDATES = (
    REPO_ROOT.parent / "databases" / "bakta_db_light" / "db-light" / "amrfinderplus-db" / "latest",
    REPO_ROOT / "tools" / "bakta_db" / "extracted" / "db" / "amrfinderplus-db" / "latest",
    Path.home() / "miniforge3" / "envs" / "genomepipe_tools" / "share" / "amrfinderplus" / "data" / "latest",
)


def is_amrfinder_database(path: Path) -> bool:
    return path.is_dir() and (path / "AMRProt.fa").is_file()


def resolve_amrfinder_database(
    explicit: Path | None = None,
    candidates: tuple[Path, ...] = DEFAULT_DATABASE_CANDIDATES,
) -> Path | None:
    """explicit > $GENOMEPIPE_AMRFINDER_DB > known locations. A directory
    holding dated versions plus `latest` is accepted too."""
    env = os.environ.get("GENOMEPIPE_AMRFINDER_DB")
    for path in (explicit, Path(env) if env else None, *candidates):
        if path is None:
            continue
        if is_amrfinder_database(path):
            return path
        if is_amrfinder_database(path / "latest"):
            return path / "latest"
    return None


def supported_organisms(database: Path | None) -> tuple[str, ...]:
    """AMRFinderPlus's own --organism list, read from the database's
    taxgroup.tsv (same list `amrfinder -l` prints)."""
    if database is None or not (database / "taxgroup.tsv").is_file():
        return ()
    names = []
    for line in (database / "taxgroup.tsv").read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            names.append(line.split("\t")[0])
    return tuple(names)


def resolve_amrfinder_organism(organism: str | None, database: Path | None) -> str | None:
    """"Helicobacter pylori" -> "Helicobacter_pylori"; "Escherichia coli"
    -> "Escherichia"; "Campylobacter jejuni" -> "Campylobacter";
    unsupported -> None. Species match wins over genus match."""
    if not organism:
        return None
    supported = supported_organisms(database)
    words = organism.replace("_", " ").split()
    if not words:
        return None
    by_lower = {name.lower(): name for name in supported}
    species = "_".join(words[:2]).lower()
    if species in by_lower:
        return by_lower[species]
    genus = words[0].lower()
    if genus in by_lower:
        return by_lower[genus]
    return None
