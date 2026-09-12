from modules.toxin_antitoxin.pfam_domains import (
    ANTITOXIN_PFAM_DOMAINS,
    TOXIN_PFAM_DOMAINS,
    domain_role,
    domain_ta_type,
)


def test_no_domain_listed_in_both_roles():
    # A domain name accidentally listed as both a toxin and an antitoxin
    # would silently make domain_role's toxin-first check hide the bug.
    assert set(TOXIN_PFAM_DOMAINS).isdisjoint(ANTITOXIN_PFAM_DOMAINS)


def test_domain_role_classifies_known_domains():
    assert domain_role("YafQ_toxin") == "toxin"
    assert domain_role("PhdYeFM_antitox") == "antitoxin"


def test_domain_role_unknown_domain_returns_none():
    assert domain_role("zf-C2H2") is None


def test_domain_ta_type_flags_type_i_toxins():
    assert domain_ta_type("SymE_toxin") == "type_I"
    assert domain_ta_type("Fst_toxin") == "type_I"


def test_domain_ta_type_defaults_to_type_ii():
    assert domain_ta_type("YafQ_toxin") == "type_II"
    assert domain_ta_type("PhdYeFM_antitox") == "type_II"
