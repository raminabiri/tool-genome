from pathlib import Path

from modules.toxin_antitoxin.hits import parse_ta_blast_tsv, write_ta_hits


def _row(qseqid, sseqid, pident, qstart, qend, evalue="1e-50"):
    return "\t".join(
        [qseqid, sseqid, str(pident), "100", "0", "0", str(qstart), str(qend), "1", "100", evalue, "200"]
    )


def test_parse_ta_blast_tsv_extracts_role_and_type(tmp_path: Path):
    tsv = tmp_path / "G001.tadb.tsv"
    tsv.write_text(
        _row("contig1", "toxin|type_II|1|hypothetical_toxin_protein", 95.0, 100, 200) + "\n",
        encoding="utf-8",
    )

    hits = parse_ta_blast_tsv("G001", tsv)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.role == "toxin"
    assert hit.ta_type == "type_II"
    assert hit.description == "hypothetical toxin protein"
    assert hit.start == 100 and hit.end == 200
    assert hit.percent_identity == 95.0


def test_parse_ta_blast_tsv_normalizes_reversed_coordinates(tmp_path: Path):
    # blastn reports qstart > qend for minus-strand hits.
    tsv = tmp_path / "G001.tadb.tsv"
    tsv.write_text(_row("contig1", "toxin|type_II|1|x", 90.0, 500, 300) + "\n", encoding="utf-8")

    hits = parse_ta_blast_tsv("G001", tsv)
    assert hits[0].start == 300 and hits[0].end == 500


def test_parse_ta_blast_tsv_filters_by_min_identity(tmp_path: Path):
    tsv = tmp_path / "G001.tadb.tsv"
    tsv.write_text(
        _row("contig1", "toxin|type_II|1|x", 50.0, 1, 100) + "\n",
        encoding="utf-8",
    )

    hits = parse_ta_blast_tsv("G001", tsv, min_identity=70.0)
    assert hits == ()


def test_parse_ta_blast_tsv_missing_file_returns_empty():
    assert parse_ta_blast_tsv("G001", None) == ()


def test_write_ta_hits(tmp_path: Path):
    tsv = tmp_path / "G001.tadb.tsv"
    tsv.write_text(_row("contig1", "toxin|type_II|1|x", 95.0, 1, 100) + "\n", encoding="utf-8")
    hits = parse_ta_blast_tsv("G001", tsv)

    output = tmp_path / "hits.tsv"
    write_ta_hits(hits, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "genome_id"
    assert "toxin" in lines[1]
