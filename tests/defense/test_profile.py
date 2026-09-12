from pathlib import Path

from modules.defense.profile import (
    build_defense_matrix,
    build_defense_profile,
    write_defense_matrix,
    write_defense_report,
)
from modules.utils.pfam_hmm import DomtbloutHit


def _hit(domain: str) -> DomtbloutHit:
    return DomtbloutHit(genome_id="G001", locus_tag="loc1", domain=domain, evalue=1e-10, score=50.0)


def test_build_defense_profile_combines_all_three_sources():
    profile = build_defense_profile(
        genome_id="G001",
        crispr_array_count=1,
        cas_hits=(_hit("Cas9_RuvC"),),
        rm_hits=(_hit("HsdM_N"),),
    )
    assert profile.crispr_arrays == 1
    assert profile.cas_types == ("type_II",)
    assert profile.rm_mechanisms == ("type_I",)


def test_build_defense_profile_with_no_evidence():
    profile = build_defense_profile("G001", 0, (), ())
    assert profile.crispr_arrays == 0
    assert profile.cas_types == ()
    assert profile.rm_mechanisms == ()


def test_build_defense_matrix_and_write(tmp_path: Path):
    profile = build_defense_profile("G001", 1, (_hit("Cas9_RuvC"),), ())
    matrix = build_defense_matrix((profile,))

    assert matrix == {"G001": {"crispr_array": True, "cas_type_II": True}}

    output = tmp_path / "matrix.tsv"
    write_defense_matrix(matrix, ("G001", "G002"), output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "genome_id"
    assert "cas_type_II" in lines[0]
    g2_row = next(line for line in lines[1:] if line.startswith("G002"))
    assert set(g2_row.split("\t")[1:]) == {"0"}


def test_write_defense_report(tmp_path: Path):
    profile = build_defense_profile("G001", 2, (_hit("Cas3_HD"),), (_hit("Eco57I"),))
    output = tmp_path / "report.tsv"
    write_defense_report((profile,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "crispr_arrays", "cas_types", "rm_mechanisms"]
    assert lines[1] == "G001\t2\ttype_I\ttype_II"
