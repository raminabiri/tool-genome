from dataclasses import dataclass
from pathlib import Path


SUPPORTED_GENOME_SUFFIXES = {".fa", ".fasta", ".fna"}


@dataclass(frozen=True)
class GenomeInput:
    path: Path
    genome_id: str


class GenomeInputManager:
    """Discover and validate locally available genome sequence files."""

    def __init__(self, genome_root: Path):
        self.genome_root = genome_root

    def discover(self) -> tuple[GenomeInput, ...]:
        if not self.genome_root.exists():
            return ()
        import os
        files = sorted(
            Path(dirpath) / name
            for dirpath, _dirs, names in os.walk(self.genome_root)
            for name in names
            if os.path.splitext(name)[1].lower() in SUPPORTED_GENOME_SUFFIXES
        )
        return tuple(GenomeInput(path=path, genome_id=path.stem) for path in files)

    def validate(self, inputs: tuple[GenomeInput, ...] | None = None) -> tuple[str, ...]:
        genomes = inputs if inputs is not None else self.discover()
        errors: list[str] = []
        seen: set[str] = set()
        for genome in genomes:
            if not genome.path.is_file():
                errors.append(f"Missing genome file: {genome.path}")
            elif genome.path.stat().st_size == 0:
                errors.append(f"Empty genome file: {genome.path}")
            if genome.genome_id in seen:
                errors.append(f"Duplicate genome ID: {genome.genome_id}")
            seen.add(genome.genome_id)
        return tuple(errors)


@dataclass(frozen=True)
class GenomeSelectionResult:
    selected: tuple[GenomeInput, ...]
    missing: tuple[str, ...]


def select_genomes_by_ids(
    genomes: tuple[GenomeInput, ...], requested_ids: tuple[str, ...]
) -> GenomeSelectionResult:
    """Pick specific genomes out of a larger discovered set, e.g. to
    re-run a handful of accessions from a folder of thousands.

    Each requested id is matched, in order, against genome_id first
    exactly (case-insensitive) then as a prefix (so "GCA_000011725.1"
    matches a real file named "GCA_000011725.1_ASM1172v1_genomic.fna"
    without requiring the exact assembly-name suffix). Requested ids
    that match nothing are reported back rather than silently dropped or
    failing the whole selection.
    """
    by_id = {genome.genome_id.lower(): genome for genome in genomes}
    selected: list[GenomeInput] = []
    missing: list[str] = []

    for requested in requested_ids:
        key = requested.strip().lower()
        if not key:
            continue
        exact = by_id.get(key)
        if exact is not None:
            selected.append(exact)
            continue
        prefix_matches = [genome for genome in genomes if genome.genome_id.lower().startswith(key)]
        if prefix_matches:
            selected.extend(prefix_matches)
        else:
            missing.append(requested)

    return GenomeSelectionResult(selected=tuple(selected), missing=tuple(missing))
