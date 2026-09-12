from pathlib import Path

from modules.mobile_elements.plasmid_screen import PlasmidHit
from modules.mobile_elements.profile import (
    build_mobile_element_matrix,
    build_mobile_element_profile,
    write_mobile_element_matrix,
    write_mobile_element_report,
)
from modules.utils.pfam_hmm import DomtbloutHit


def _plasmid_hit(replicon: str) -> PlasmidHit:
    return PlasmidHit(
        genome_id="G001", replicon=replicon, product="", contig="c1",
        start=1, end=100, percent_coverage=100.0, percent_identity=99.0,
    )


def _domain_hit(domain: str) -> DomtbloutHit:
    return DomtbloutHit(genome_id="G001", locus_tag="loc1", domain=domain, evalue=1e-15, score=50.0)


def test_build_profile_combines_all_sources():
    profile = build_mobile_element_profile(
        "G001",
        plasmid_hits=(_plasmid_hit("IncFIB"),),
        is_hits=(_domain_hit("DDE_Tnp_1"),),
        prophage_hits=(_domain_hit("Terminase_3"),),
        genomic_island_count=2,
    )
    assert profile.plasmid_replicons == ("IncFIB",)
    assert profile.is_elements == 1
    assert profile.prophage_hallmark_genes == 1
    assert profile.genomic_islands == 2


def test_build_profile_with_no_evidence():
    profile = build_mobile_element_profile("G001", (), (), ())
    assert profile.plasmid_replicons == ()
    assert profile.is_elements == 0
    assert profile.prophage_hallmark_genes == 0
    assert profile.genomic_islands == 0


def test_build_matrix_and_write(tmp_path: Path):
    profile = build_mobile_element_profile("G001", (_plasmid_hit("IncFIB"),), (), ())
    matrix = build_mobile_element_matrix((profile,))
    assert matrix == {"G001": {"plasmid": True}}

    output = tmp_path / "matrix.tsv"
    write_mobile_element_matrix(matrix, ("G001", "G002"), output)
    lines = output.read_text(encoding="utf-8").splitlines()
    g2_row = next(line for line in lines[1:] if line.startswith("G002"))
    assert set(g2_row.split("\t")[1:]) == {"0"}


def test_write_report(tmp_path: Path):
    profile = build_mobile_element_profile(
        "G001", (_plasmid_hit("IncFIB"),), (_domain_hit("DDE_Tnp_1"),), (), genomic_island_count=1
    )
    output = tmp_path / "report.tsv"
    write_mobile_element_report((profile,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "plasmid_replicons", "is_elements", "prophage_hallmark_genes", "genomic_islands",
    ]
    assert lines[1] == "G001\tIncFIB\t1\t0\t1"
