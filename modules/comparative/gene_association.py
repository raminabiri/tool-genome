"""Gene presence/absence association against the pangenome matrix,
Genomepipe Phase 16.2.

Thin reuse of the same dependency-free Fisher's-exact machinery already
used for AMR/virulence/TA/defense/mobile-element group association
(modules.utils.profile_comparison) -- Phase 10's pangenome presence/
absence matrix already has exactly the dict[genome_id, dict[feature,
bool]] shape those functions expect, so no new statistical code is
needed here, just wiring.
"""

from __future__ import annotations

from modules.pangenomics.gene_presence_absence import PresenceAbsenceMatrix
from modules.utils.profile_comparison import GroupAssociationResult, compare_groups


def _as_genome_major_matrix(matrix: PresenceAbsenceMatrix) -> dict[str, dict[str, bool]]:
    genome_major: dict[str, dict[str, bool]] = {genome_id: {} for genome_id in matrix.genome_ids}
    for gene, presence in matrix.genes.items():
        for genome_id, is_present in presence.items():
            genome_major.setdefault(genome_id, {})[gene] = is_present
    return genome_major


def assess_pangenome_group_association(
    matrix: PresenceAbsenceMatrix,
    groups: dict[str, bool],
) -> tuple[GroupAssociationResult, ...]:
    genome_major = _as_genome_major_matrix(matrix)
    return compare_groups(genome_major, groups)
