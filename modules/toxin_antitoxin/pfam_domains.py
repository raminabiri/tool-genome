"""Curated Pfam domain list for HMM-based toxin-antitoxin screening,
complementary to the TADB/BLAST screen in database.py/screen.py.

Why this exists: TADB/BLAST can only find systems similar enough to a
literal sequence already catalogued there (TADB's snapshot is from
2017). HMM domain search is inherently more sensitive to divergent/novel
homologs of the same family, since a profile is built from many aligned
sequences rather than compared against one at a time -- this is the same
reasoning TASmania (a newer, HMM-based TA database) is built on. Rather
than reverse-engineer TASmania's own Shiny app (no static bulk download),
this reuses the Pfam-A HMM library already bundled for annotation
(tools/bakta_db) and keeps only families that are genuinely bacterial
toxin-antitoxin systems.

Every name below was verified to exist in that Pfam file (via hmmfetch)
with a description confirming it as a toxin-antitoxin system, not just a
name containing "toxin"/"antitox" -- Pfam also has many unrelated animal
venom, insecticidal (Bt), and virulence-factor "toxins" (e.g.
Scorpion_toxin, Endotoxin_* / Cry, Enterotoxin_a/b, Toxin_2..37 which are
scorpion/spider/cone-snail/botulinum toxins) that were deliberately
excluded after checking their real Pfam DESC field.

Generic DNA-binding domains that TASmania's own paper flags as "too
general" for confident classification (HTH_3, RHH_1) are deliberately
excluded here too, for the same reason Phase 4's mechanism_keywords.py
had to narrow bare "acetyltransferase"/"methyltransferase" to compound
phrases after real testing showed they were mostly false positives.
"""

from __future__ import annotations

TOXIN_PFAM_DOMAINS: tuple[str, ...] = (
    "BrnT_toxin",
    "ParE_toxin",
    "ParE-like_toxin",
    "PemK_toxin",
    "HigB-like_toxin",
    "MqsR_toxin",
    "RnlA_toxin",
    "RnlA_toxin_N",
    "RnlA-toxin_DBD",
    "YafQ_toxin",
    "YoeB_toxin",
    "Zeta_toxin",
    "Toxin_YhaV",
    "SymE_toxin",  # type I
    "Fst_toxin",  # type I
    "RelE",
    "PIN",  # VapC-family toxins
    "CcdB",
    "HipA_C",
)

ANTITOXIN_PFAM_DOMAINS: tuple[str, ...] = (
    "BrnA_antitoxin",
    "CopG_antitoxin",
    "Epsilon_antitox",
    "HicB_lk_antitox",
    "MazE_antitoxin",
    "MqsA_antitoxin",
    "ParD_antitoxin",
    "PhdYeFM_antitox",
    "VapB_antitoxin",
    "Antitox_RHH",
    "CcdA",
    "RelB",
)


def domain_role(domain_name: str) -> str | None:
    if domain_name in TOXIN_PFAM_DOMAINS:
        return "toxin"
    if domain_name in ANTITOXIN_PFAM_DOMAINS:
        return "antitoxin"
    return None


# Type I antitoxins are small regulatory RNA, not protein -- there is no
# protein domain to match, so a type I toxin found here can never be
# HMM-paired the way a type II one can (the BLAST/TADB layer in
# database.py/screen.py, which works on nucleotide sequence, is what can
# actually catch a type I antitoxin).
TYPE_I_TOXIN_DOMAINS: tuple[str, ...] = ("SymE_toxin", "Fst_toxin")


def domain_ta_type(domain_name: str) -> str:
    return "type_I" if domain_name in TYPE_I_TOXIN_DOMAINS else "type_II"
