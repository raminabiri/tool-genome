from pathlib import Path

import pytest

from modules.amr.point_mutations import (
    HSP,
    call_sites,
    calls_to_hits,
    catalog_dir_for,
    first_frameshift,
    load_catalog,
    parse_blast_tabular,
    read_site_calls,
    reverse_complement,
    translate,
    write_site_calls,
)

RNA = "ACGTACGTAAGGCCTTACGT"           # 20 nt; position 10 = 'A'
CDS = "ATGAACGATAAATGGTTTCCCGGGTAA"    # M N D K W F P G * (9 codons)

HEADER = "gene\tmolecule\teffect\tposition\tref\talt\tlabel\tdrug\tdrug_class\tevidence\tnote\n"
ROWS = [
    "rna1\trna\tsubstitution\t10\tA\tG\tA10G\tdrugA\tMACROLIDE\testablished\t",
    "cds1\tcds\tsubstitution\t2\tN\tK,T\t\tdrugB\tQUINOLONE\testablished\t",
    "cds1\tcds\tregion\t4-5\t\t*\tR4-5\tdrugC\tRIFAMYCIN\tcandidate\t",
    "cds1\tcds\tloss_of_function\t\t\t\t\tdrugD\tNITROIMIDAZOLE\tcandidate\t",
]


def make_catalog(root: Path, rows=ROWS) -> Path:
    directory = root / "Test_organism"
    directory.mkdir(parents=True)
    (directory / "reference_genes.fna").write_text(f">rna1\n{RNA}\n>cds1\n{CDS}\n")
    (directory / "catalog.tsv").write_text("# comment\n" + HEADER + "\n".join(rows) + "\n")
    return directory


def hsp(gene, ref, subject, qstart=1):
    qlen = len(RNA) if gene == "rna1" else len(CDS)
    qend = qstart - 1 + sum(1 for c in ref if c != "-")
    return HSP(gene, "contig1", 99.0, qstart, qend, qlen, ref, subject)


def by_site(calls):
    return {c.site_id: c for c in calls}


def test_sequence_helpers():
    assert reverse_complement("AACG") == "CGTT"
    assert translate(CDS) == "MNDKWFPG*"


def test_catalog_loads_and_lookup_by_species_or_genus(tmp_path):
    make_catalog(tmp_path)
    assert catalog_dir_for("Test organism", tmp_path).name == "Test_organism"
    assert catalog_dir_for("Test_organism", tmp_path).name == "Test_organism"
    assert catalog_dir_for("Other thing", tmp_path) is None
    assert catalog_dir_for(None, tmp_path) is None
    catalog = load_catalog(tmp_path / "Test_organism")
    assert [e.site_id for e in catalog.entries] == ["rna1_A10G", "cds1_N2", "cds1_R4-5", "cds1_LoF"]


def test_catalog_rejects_wrong_reference_base(tmp_path):
    bad = ["rna1\trna\tsubstitution\t10\tC\tG\tC10G\td\tX\testablished\t"]
    with pytest.raises(ValueError, match="reference has 'A'"):
        load_catalog(make_catalog(tmp_path, bad))


def test_wild_type_genome(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    calls = by_site(call_sites("g1", catalog, (hsp("rna1", RNA, RNA), hsp("cds1", CDS, CDS))))
    assert {c.status for c in calls.values()} == {"wild_type"}
    assert calls_to_hits(tuple(calls.values())) == ()


def test_substitutions_multicopy_and_missing(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    mutant_rna = RNA[:9] + "G" + RNA[10:]
    mutant_cds = CDS[:3] + "AAA" + CDS[6:]          # N2K
    calls = by_site(call_sites("g1", catalog, (
        hsp("rna1", RNA, RNA), hsp("rna1", RNA, mutant_rna),   # 1 of 2 copies mutant
        hsp("cds1", CDS, mutant_cds),
    )))
    assert calls["rna1_A10G"].status == "resistant"
    assert (calls["rna1_A10G"].copies_resistant, calls["rna1_A10G"].copies_total) == (1, 2)
    assert calls["cds1_N2"].status == "resistant" and calls["cds1_N2"].observed == "K"
    hits = {h.gene_symbol: h for h in calls_to_hits(tuple(calls.values()))}
    assert set(hits) == {"rna1_A10G", "cds1_N2K"}
    assert hits["cds1_N2K"].drug_class == "QUINOLONE" and hits["cds1_N2K"].method == "POINT_CATALOG"

    missing = by_site(call_sites("g2", catalog, ()))
    assert missing["rna1_A10G"].status == "missing"
    assert missing["cds1_LoF"].observed == "absent"


def test_non_listed_change_is_other_change(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    cds = CDS[:3] + "GAT" + CDS[6:]                    # N2D, not in K,T
    assert by_site(call_sites("g", catalog, (hsp("cds1", CDS, cds),)))["cds1_N2"].status == "other_change"


def test_region_any_change(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    cds = CDS[:12] + "TGC" + CDS[15:]                  # W5C
    call = by_site(call_sites("g", catalog, (hsp("cds1", CDS, cds),)))["cds1_R4-5"]
    assert call.status == "resistant" and call.observed == "W5C"


def test_loss_of_function_stop_and_frameshift(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    stop = CDS[:6] + "TAA" + CDS[9:]                    # D3*
    assert by_site(call_sites("g", catalog, (hsp("cds1", CDS, stop),)))["cds1_LoF"].observed == "D3*"
    # 1-nt deletion at reference position 8 -> frameshift
    ref_aln, sub_aln = CDS, CDS[:7] + "-" + CDS[8:]
    shifted = hsp("cds1", ref_aln, sub_aln)
    assert first_frameshift(shifted) == 8
    # a 3-nt (one codon) deletion keeps the reading frame
    in_frame = CDS[:6] + "---" + CDS[9:]
    assert first_frameshift(hsp("cds1", CDS, in_frame)) is None


def test_codon_with_insertion_is_indel(tmp_path):
    catalog = load_catalog(make_catalog(tmp_path))
    ref_aln = CDS[:4] + "-" + CDS[4:]
    sub_aln = CDS[:4] + "T" + CDS[4:]                   # insertion inside codon 2
    assert hsp("cds1", ref_aln, sub_aln).codon_at(2) == "ATAC"
    call = by_site(call_sites("g", catalog, (hsp("cds1", ref_aln, sub_aln),)))["cds1_N2"]
    assert call.observed == "indel"


def test_parse_blast_and_call_file_roundtrip(tmp_path):
    line = "\t".join(["rna1", "c1", "100.0", "20", "1", "20", "5", "24", "20", "1e-5", "40", RNA, RNA])
    (parsed,) = parse_blast_tabular(line + "\nshort\tline\n")
    assert parsed.coverage == 1.0 and parsed.subject_at(10) == "A"

    catalog = load_catalog(make_catalog(tmp_path))
    calls = call_sites("g1", catalog, (parsed,))
    out = tmp_path / "calls" / "g1.tsv"
    write_site_calls(calls, out)
    again = read_site_calls(out, catalog)
    assert [(c.site_id, c.status) for c in again] == [(c.site_id, c.status) for c in calls]
    assert read_site_calls(tmp_path / "nope.tsv", catalog) is None
