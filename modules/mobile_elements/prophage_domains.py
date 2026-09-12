"""Curated Pfam domain list for HMM-based prophage hallmark-gene
detection, Genomepipe Phase 8.2.

Important scope note, stated plainly: this is hallmark-*gene* presence
(integrase, terminase, major capsid protein), not prophage *region*
detection. A dedicated tool (Phigaro, PHASTEST) delineates the actual
prophage boundaries by clustering many phage-associated genes together;
that requires either a tool this environment couldn't get installed
(Phigaro's conda package resolved but real installation attempts here
kept failing/timing out) or a paid/web-only API (PHASTEST). Presence of
these hallmark genes is real, useful evidence that phage-derived material
exists somewhere in the genome, but does not by itself define where a
prophage starts and ends -- for that, cross-reference with
modules.virulence.pathogenicity_islands (IslandPath-DIMOB, already run
in Phase 5) via the genomic-island reuse in modules.mobile_elements.

Every name below was verified against the real Pfam-A database (via
hmmfetch + reading each model's actual DESC field). Deliberately
excludes generic "Integrase_*" families (Integrase_1, Integrase_DNA,
Integrase_Zn, Integrase_H2C2) even though they're mobile-element-
associated -- Integrase_DNA in particular is the Tn916 conjugative
*transposon* integrase, not phage-specific, and mixing it in here would
repeat the exact over-broad-domain mistake Phase 7's Cas typing caught
and fixed (a generic domain making a specific-looking call).
"""

from __future__ import annotations

PROPHAGE_PFAM_DOMAINS: tuple[str, ...] = (
    "Phage_integr_3",   # phage-specific integrase (not the generic Tn integrase families)
    "Phage_int_SAM_1",
    "Phage_int_SAM_2",
    "Phage_terminase",  # small subunit
    "Terminase_3",      # large subunit
    "Terminase_6",      # small subunit
    "Phage_Capsid_P3",
    "Capsid_N",
)
