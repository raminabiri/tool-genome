"""Curated Pfam domain list for HMM-based insertion sequence (IS
element) detection, Genomepipe Phase 8.3.

Every name below was verified against the real Pfam-A database (via
hmmfetch + reading each model's actual DESC field). These are all
transposase DDE-domain families (the catalytic core shared across most
bacterial IS element families), the same curation discipline used for
Phase 6/7's TA and Cas/R-M domain lists.
"""

from __future__ import annotations

IS_PFAM_DOMAINS: tuple[str, ...] = (
    "DDE_Tnp_1",
    "DDE_Tnp_1_2",
    "DDE_Tnp_1_3",
    "DDE_Tnp_1_4",
    "DDE_Tnp_1_5",
    "DDE_Tnp_1_6",
    "DDE_Tnp_1_7",       # Transposase IS4 family
    "DDE_Tnp_1_assoc",
    "DDE_Tnp_4",
    "DDE_Tnp_IS1595",    # ISXO2-like
    "DDE_Tnp_IS240",
    "DDE_Tnp_ISAZ013",
    "DDE_Tnp_Tn3",       # Tn3 family
)
