"""Curated Pfam domain list for HMM-based Cas gene identification and
CRISPR-Cas type classification, Genomepipe Phase 7.3/7.4.

Every name below was verified against the real Pfam-A database (via
hmmfetch + reading each model's actual DESC field, not guessed from the
name alone) -- Pfam also has several unrelated families whose name merely
contains "Cas" (e.g. Casc1_C is a human cancer-susceptibility gene, Cass2
is an integron-associated protein, Cast is a neuronal RIM-binding
protein, CAS_C is a human Crk-associated substrate domain, CSM2 is a
eukaryotic DNA-repair "Shu complex" component unrelated to CRISPR Csm2,
CSN1_C is the COP9 signalosome, unrelated to the older Cas9 synonym
"Csn1"). All of these were checked and excluded.

Because Pfam frequently splits one large multi-domain Cas effector (e.g.
Cas9, Cas3) into several small structural-domain families rather than one
family per gene, classification here is presence-based per CRISPR-Cas
type (any matching domain is evidence for that type), not a strict
one-hit-one-gene count. This mirrors real published nomenclature
(Makarova et al.) but is deliberately simpler than a dedicated tool like
CRISPRCasTyper -- attempted here but blocked by real dependency
resolution issues in this environment (see commit history) -- so treat
type calls as hallmark-gene evidence, not a definitive/exhaustive typing.
"""

from __future__ import annotations

# Universal / shared machinery (pre-crRNA processing, present across
# several types) and generic/unclassified CRISPR-associated proteins.
GENERIC_CAS_DOMAINS: tuple[str, ...] = (
    "CRISPR_assoc",
    "Cas_CXXC_CXXC",
    "Cas_VVA1548",
    "CAS_CSE1",
    "Csx12",
    "Cas5fv_helical",
    "Cas6_N",
    "Cas6b_N",
    "Cas6b_C",
    "Cas_Cas6_C",
    "CRISPR_Cas6_N",
)

# Type I (Class 1): Cas3 nuclease-helicase is the type-defining enzyme.
TYPE_I_CAS_DOMAINS: tuple[str, ...] = (
    "Cas3-like_C",
    "Cas3-like_C_2",
    "Cas3_C",
    "Cas3_HD",
    "Cas3_I-F_Cas2",
    "Cas6_I-A",
    "Cse1",  # Type I-E
    "Cas8b_N",  # Type I-B
    "Cas8b_C",
)

# Type II (Class 2): Cas9 is the type-defining single effector.
TYPE_II_CAS_DOMAINS: tuple[str, ...] = (
    "Cas9_a",
    "Cas9_b_hairpin",
    "Cas9_C",
    "Cas9_C_2",
    "Cas9_PI",
    "Cas9_PI2",
    "Cas9_PI_C",
    "Cas9_RuvC",
    "Cas9_Topo",
    "CRISPR_Cas9_WED",
    "Cas_St_Csn2",  # Type II-A accessory
)

# Type III (Class 1): Cas10 + Csm (III-A) / Cmr (III-B) complexes, plus
# the Csm6/Csx1 accessory ribonucleases often found alongside them.
TYPE_III_CAS_DOMAINS: tuple[str, ...] = (
    "Cas10-Cmr2_palm2",
    "Csm1_B",
    "Csm1_N",
    "Csm4_C",
    "Csm6_6H",
    "Cas_Csm6_6H",
    "Cas_Csm6_CARF",
    "Cas_Csm6_HEPN",
    "Cas_Cas02710",  # Csm6 HEPN domain
    "Csx1_CARF",
    "Csx1_HEPN",
    "Cmr1_C",
    "Cmr1_like_C",
    "Cmr2_hel_dom1",
    "Cmr2_hel_dom2",
    "Cmr2_N",
    "Cmr2_Zn-bd",
    "Cmr7b-like",
)

# Type V (Class 2): Cas12/Cpf1.
TYPE_V_CAS_DOMAINS: tuple[str, ...] = (
    "Cas12f1-like_TNB",
    "cas_Cpf1_2nd",
    "Cpf1_PI-like",
)

CAS_TYPE_DOMAINS: dict[str, tuple[str, ...]] = {
    "type_I": TYPE_I_CAS_DOMAINS,
    "type_II": TYPE_II_CAS_DOMAINS,
    "type_III": TYPE_III_CAS_DOMAINS,
    "type_V": TYPE_V_CAS_DOMAINS,
}

CAS_PFAM_DOMAINS: tuple[str, ...] = tuple(
    domain
    for domains in (GENERIC_CAS_DOMAINS, *CAS_TYPE_DOMAINS.values())
    for domain in domains
)


def cas_types_for_domains(domain_names: frozenset[str]) -> tuple[str, ...]:
    """Which CRISPR-Cas types have at least one hallmark domain present,
    in a genome's set of Cas-domain hit names."""
    return tuple(
        cas_type
        for cas_type, domains in CAS_TYPE_DOMAINS.items()
        if domain_names & set(domains)
    )
