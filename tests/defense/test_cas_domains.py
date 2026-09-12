from modules.defense.cas_domains import (
    CAS_PFAM_DOMAINS,
    CAS_TYPE_DOMAINS,
    cas_types_for_domains,
)


def test_no_duplicate_domains_across_types():
    seen = set()
    for domains in CAS_TYPE_DOMAINS.values():
        for domain in domains:
            assert domain not in seen, f"{domain} listed under more than one type"
            seen.add(domain)


def test_cas_pfam_domains_has_no_duplicates():
    assert len(CAS_PFAM_DOMAINS) == len(set(CAS_PFAM_DOMAINS))


def test_cas_types_for_domains_detects_type_ii():
    result = cas_types_for_domains(frozenset({"Cas9_RuvC", "Cas9_PI"}))
    assert result == ("type_II",)


def test_cas_types_for_domains_detects_multiple_types():
    result = cas_types_for_domains(frozenset({"Cas9_RuvC", "Cas3_HD"}))
    assert set(result) == {"type_I", "type_II"}


def test_cas_types_for_domains_empty_when_no_match():
    assert cas_types_for_domains(frozenset({"zf-C2H2"})) == ()
