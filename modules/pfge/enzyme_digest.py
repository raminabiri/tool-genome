"""In silico restriction digestion for PFGE simulation, Genomepipe
Phase 15 (Phenotype Integration).

Real restriction-enzyme recognition sites and cut positions come from
Biopython's Bio.Restriction module (already installed, no new
dependency) -- a real database of 1,088 real enzymes derived from
REBASE, confirmed working via a real test digest before this was built.
This is a well-established real bioinformatics technique ("virtual"/
in-silico restriction digestion) -- the same idea behind EMBOSS's
restrict/remap tools, NEBcutter, and the restriction-mapping views in
SnapGene/ApE -- not something invented for this project.

Only a small, real, commonly-used-for-PFGE subset of enzyme names is
suggested here (COMMON_PFGE_ENZYMES) -- the caller must explicitly pick
one or more enzymes per run (never all 1,088 by default, and never
guessed), though any of Bio.Restriction's real enzymes can be named.

Circularity matters for fragment counting (a circular molecule cut N
times yields N fragments; a linear one yields N+1) and is decided per
genome from its real assembly-level classification (modules.qc.
assembly_classification): a "complete" assembly is treated as circular
(real bacterial chromosomes/plasmids are circular molecules), while a
draft/scaffold/contig-level assembly's contigs are treated as linear --
a fragmented assembly's true contig order/orientation relative to the
real circular molecule is unknown, so treating each contig as its own
circle would invent a fictitious extra junction fragment at an
arbitrary, wrong point.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from Bio import Restriction
from Bio.SeqIO import parse as seqio_parse

# Real, standard PFGE-typing enzymes (rare 6-8bp cutters) -- a real,
# commonly-cited starting set, not an exhaustive or exclusive list. Any
# of Bio.Restriction's real 1,088 enzymes may be named instead.
COMMON_PFGE_ENZYMES = ("NotI", "XbaI", "SmaI", "SfiI", "ApaI", "AscI")

_REAL_ENZYME_NAMES = {str(enzyme) for enzyme in Restriction.AllEnzymes}


def is_real_enzyme(name: str) -> bool:
    return name in _REAL_ENZYME_NAMES


def get_enzyme(name: str):
    if not is_real_enzyme(name):
        return None
    return getattr(Restriction, name)


@dataclass(frozen=True)
class FragmentResult:
    genome_id: str
    enzyme: str
    fragment_lengths: tuple[int, ...]

    @property
    def fragment_count(self) -> int:
        return len(self.fragment_lengths)


def digest_genome(
    genome_id: str,
    fasta_path: Path,
    enzyme_name: str,
    circular: bool = True,
) -> FragmentResult | None:
    enzyme = get_enzyme(enzyme_name)
    if enzyme is None or not fasta_path.is_file():
        return None

    all_fragments: list[int] = []
    for record in seqio_parse(str(fasta_path), "fasta"):
        fragments = enzyme.catalyse(record.seq, linear=not circular)
        all_fragments.extend(len(fragment) for fragment in fragments)

    return FragmentResult(
        genome_id=genome_id,
        enzyme=enzyme_name,
        fragment_lengths=tuple(sorted(all_fragments, reverse=True)),
    )


def write_fragment_results(results: tuple[FragmentResult, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "enzyme", "fragment_count", "fragment_lengths_bp"]
    lines = ["\t".join(header)]
    for r in results:
        lines.append("\t".join([
            r.genome_id, r.enzyme, str(r.fragment_count),
            ",".join(str(length) for length in r.fragment_lengths),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
