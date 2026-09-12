from modules.mobile_elements.is_domains import IS_PFAM_DOMAINS


def test_is_pfam_domains_no_duplicates():
    assert len(IS_PFAM_DOMAINS) == len(set(IS_PFAM_DOMAINS))


def test_is_pfam_domains_all_dde_transposase_family():
    # Every curated IS domain should be a DDE_Tnp_* transposase family --
    # a sanity check that nothing unrelated slipped into this list.
    assert all(name.startswith("DDE_Tnp") for name in IS_PFAM_DOMAINS)
