import re
from collections import defaultdict
from pathlib import Path

from .input_manager import GenomeInput

# NCBI's own real convention: the same underlying assembly is often
# deposited under BOTH a GenBank accession (GCA_<9 digits>.<version>)
# and a RefSeq accession (GCF_<the SAME 9 digits>.<version>) -- the
# digits after the prefix letter identify the assembly, independent of
# which archive it was submitted through. Genome files downloaded from
# NCBI name themselves "<accession>_<assembly_name>_..." (confirmed
# against every real file in this project's own downloaded collection,
# zero mismatches), so this pattern reliably recovers the accession from
# a real genome_id without needing any per-genome metadata lookup.
_ACCESSION_PATTERN = re.compile(r"^(GC[AF])_(\d{9}\.\d+)_")

# RefSeq (GCF) applies NCBI's own additional annotation/QC pipeline on
# top of the as-submitted GenBank (GCA) record for the same assembly --
# a real, standard reason to prefer it when both exist, not an arbitrary
# pick.
_PREFERRED_ACCESSION_PREFIX = "GCF"


def find_paired_accession_duplicates(
    genomes: tuple[GenomeInput, ...],
) -> tuple[tuple[str, ...], ...]:
    """Real GCA/GCF pairs of the SAME underlying NCBI assembly, grouped by
    their shared accession digits -- distinct from find_duplicate_genome_ids
    above, since a GCA/GCF pair has two different genome_ids (different
    accession prefixes) and would not be caught by an exact-ID check.
    Each returned group is sorted genome_ids that share one real assembly;
    only groups with 2+ members are returned (an unpaired genome is not a
    duplicate of anything)."""
    by_accession_number: dict[str, list[str]] = defaultdict(list)
    for genome in genomes:
        match = _ACCESSION_PATTERN.match(genome.genome_id)
        if match is None:
            continue
        accession_number = match.group(2)
        by_accession_number[accession_number].append(genome.genome_id)
    return tuple(
        tuple(sorted(genome_ids))
        for genome_ids in by_accession_number.values()
        if len(genome_ids) > 1
    )


def select_non_redundant_genome_ids(
    genomes: tuple[GenomeInput, ...],
    prefer_prefix: str = _PREFERRED_ACCESSION_PREFIX,
) -> tuple[str, ...]:
    """Every real genome_id, with only ONE representative kept per real
    GCA/GCF accession pair (prefer_prefix's copy, "GCF" i.e. RefSeq by
    default) -- genomes with no pair are kept unchanged. Does not touch
    or move any file; this is a selection over what is already there,
    same shape as select_genomes_by_ids elsewhere in this package."""
    redundant_ids: set[str] = set()
    for group in find_paired_accession_duplicates(genomes):
        preferred = [gid for gid in group if gid.startswith(f"{prefer_prefix}_")]
        keep = preferred[0] if preferred else sorted(group)[0]
        redundant_ids.update(gid for gid in group if gid != keep)
    return tuple(genome.genome_id for genome in genomes if genome.genome_id not in redundant_ids)


def find_duplicate_genome_ids(genomes: tuple[GenomeInput, ...]) -> tuple[str, ...]:
    """Return duplicate genome IDs without inspecting or modifying sequence data."""
    paths_by_id: dict[str, list[Path]] = defaultdict(list)
    for genome in genomes:
        paths_by_id[genome.genome_id].append(genome.path)
    return tuple(sorted(genome_id for genome_id, paths in paths_by_id.items() if len(paths) > 1))


def find_duplicate_files_by_size(genomes: tuple[GenomeInput, ...]) -> tuple[tuple[Path, ...], ...]:
    """Flag same-sized files as candidates; size equality is not treated as proof of duplication."""
    groups: dict[int, list[Path]] = defaultdict(list)
    for genome in genomes:
        if genome.path.is_file():
            groups[genome.path.stat().st_size].append(genome.path)
    return tuple(tuple(sorted(paths)) for paths in groups.values() if len(paths) > 1)
