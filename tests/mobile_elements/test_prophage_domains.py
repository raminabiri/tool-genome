from modules.mobile_elements.prophage_domains import PROPHAGE_PFAM_DOMAINS


def test_prophage_pfam_domains_no_duplicates():
    assert len(PROPHAGE_PFAM_DOMAINS) == len(set(PROPHAGE_PFAM_DOMAINS))


def test_generic_integrase_families_deliberately_excluded():
    # Integrase_1/Integrase_DNA/Integrase_Zn/Integrase_H2C2 are generic
    # (Integrase_DNA is specifically the Tn916 *conjugative transposon*
    # integrase, not phage-specific) -- mixing them in would repeat the
    # over-broad-domain mistake Phase 7's Cas typing caught and fixed.
    excluded = {"Integrase_1", "Integrase_DNA", "Integrase_Zn", "Integrase_H2C2"}
    assert excluded.isdisjoint(PROPHAGE_PFAM_DOMAINS)
