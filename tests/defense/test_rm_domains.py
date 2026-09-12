from modules.defense.rm_domains import (
    RM_MECHANISM_DOMAINS,
    RM_PFAM_DOMAINS,
    rm_mechanisms_for_domains,
)


def test_tp_methylase_excluded_as_false_positive():
    # Real Pfam DESC for TP_methylase is "Tetrapyrrole (Corrin/Porphyrin)
    # Methylases" -- a heme/B12 biosynthesis enzyme, not DNA R-M. Only
    # matched a naive name search; must stay excluded.
    assert "TP_methylase" not in RM_PFAM_DOMAINS


def test_rm_mechanisms_for_domains_detects_type_i():
    result = rm_mechanisms_for_domains(frozenset({"HsdM_N", "Methylase_S"}))
    assert result == ("type_I",)


def test_rm_mechanisms_for_domains_detects_type_ii():
    result = rm_mechanisms_for_domains(frozenset({"Eco57I"}))
    assert result == ("type_II",)


def test_rm_mechanisms_for_domains_empty_when_no_match():
    assert rm_mechanisms_for_domains(frozenset({"zf-C2H2"})) == ()


def test_mechanism_domains_are_subset_of_curated_list():
    for domains in RM_MECHANISM_DOMAINS.values():
        for domain in domains:
            assert domain in RM_PFAM_DOMAINS
