from pathlib import Path

from modules.toxin_antitoxin.hits import TAHit
from modules.toxin_antitoxin.pairing import (
    build_ta_matrix,
    build_ta_report,
    merge_overlapping_hits,
    pair_toxin_antitoxin,
    write_ta_matrix,
    write_ta_pairs,
    write_ta_report,
)


def _hit(genome_id, contig, role, ta_type, start, end, identity=95.0, description="x"):
    return TAHit(
        genome_id=genome_id,
        contig=contig,
        role=role,
        ta_type=ta_type,
        reference_id=f"{role}|{ta_type}|1|{description}",
        description=description,
        start=start,
        end=end,
        percent_identity=identity,
        evalue=1e-50,
    )


def test_merge_overlapping_hits_collapses_same_locus():
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200, identity=90),
        _hit("G001", "contig1", "toxin", "type_II", 105, 210, identity=98),  # better identity, near-identical locus
    )
    merged = merge_overlapping_hits(hits)
    assert len(merged) == 1
    assert merged[0].percent_identity == 98
    assert merged[0].start == 100 and merged[0].end == 210


def test_merge_overlapping_hits_keeps_distant_loci_separate():
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200),
        _hit("G001", "contig1", "toxin", "type_II", 5000, 5100),
    )
    merged = merge_overlapping_hits(hits, merge_gap=30)
    assert len(merged) == 2


def test_pair_toxin_antitoxin_adjacent_genes():
    # Real TA operons: toxin and antitoxin adjacent, small gap.
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 400, description="toxin_x"),
        _hit("G001", "contig1", "antitoxin", "type_II", 410, 600, description="antitoxin_x"),
    )
    pairs = pair_toxin_antitoxin(hits, max_distance=300)
    assert len(pairs) == 1
    assert pairs[0].toxin.description == "toxin_x"
    assert pairs[0].antitoxin.description == "antitoxin_x"
    assert pairs[0].distance == 10


def test_pair_toxin_antitoxin_respects_max_distance():
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200),
        _hit("G001", "contig1", "antitoxin", "type_II", 10000, 10100),
    )
    pairs = pair_toxin_antitoxin(hits, max_distance=300)
    assert pairs == ()


def test_pair_toxin_antitoxin_ignores_different_contigs():
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200),
        _hit("G001", "contig2", "antitoxin", "type_II", 250, 350),
    )
    pairs = pair_toxin_antitoxin(hits, max_distance=300)
    assert pairs == ()


def test_pair_toxin_antitoxin_picks_nearest_antitoxin():
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 1000, 1100, description="toxin"),
        _hit("G001", "contig1", "antitoxin", "type_II", 1110, 1200, description="near"),
        _hit("G001", "contig1", "antitoxin", "type_II", 2000, 2100, description="far"),
    )
    pairs = pair_toxin_antitoxin(hits, max_distance=1000)
    assert len(pairs) == 1
    assert pairs[0].antitoxin.description == "near"


def test_build_ta_matrix_and_write(tmp_path: Path):
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200),
        _hit("G001", "contig1", "antitoxin", "type_II", 210, 300),
    )
    pairs = pair_toxin_antitoxin(hits)
    matrix = build_ta_matrix(pairs)
    assert matrix == {"G001": {"type_II": True}}

    output = tmp_path / "matrix.tsv"
    write_ta_matrix(matrix, ("G001", "G002"), output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "genome_id\ttype_II"
    assert lines[1] == "G001\t1"
    assert lines[2] == "G002\t0"


def test_build_ta_report_and_write(tmp_path: Path):
    hits = (
        _hit("G001", "contig1", "toxin", "type_II", 100, 200),
        _hit("G001", "contig1", "antitoxin", "type_II", 210, 300),
    )
    pairs = pair_toxin_antitoxin(hits)

    report = build_ta_report(pairs, ("G001", "G002"))
    assert len(report) == 2
    g1 = next(r for r in report if r.genome_id == "G001")
    assert g1.total_pairs == 1
    assert g1.ta_types == ("type_II",)
    g2 = next(r for r in report if r.genome_id == "G002")
    assert g2.total_pairs == 0

    write_ta_pairs(pairs, tmp_path / "pairs.tsv")
    write_ta_report(report, tmp_path / "report.tsv")
    assert (tmp_path / "pairs.tsv").exists()
    assert "type_II" in (tmp_path / "report.tsv").read_text(encoding="utf-8")
