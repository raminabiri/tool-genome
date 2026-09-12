from pathlib import Path

from modules.mobile_elements.plasmid_screen import (
    parse_plasmidfinder_tsv,
    write_plasmid_hits,
)

# Real abricate/PlasmidFinder TSV format, captured from an actual run
# against a real E. coli genome (a real plasmid-positive control).
HEADER = "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE"
REAL_ROW = (
    "g.fna\tNZ_CP007265.1\t1438419\t1439100\t-\tIncFIB(AP001918)_1\t1-682/682\t===\t0/0"
    "\t100.00\t98.39\tplasmidfinder\tAP001918\tIncFIB(AP001918)_1__AP001918\t"
)


def test_parse_plasmidfinder_tsv_real_format(tmp_path: Path):
    tsv = tmp_path / "G001.plasmidfinder.tsv"
    tsv.write_text(HEADER + "\n" + REAL_ROW + "\n", encoding="utf-8")

    hits = parse_plasmidfinder_tsv("G001", tsv)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.replicon == "IncFIB(AP001918)_1"
    assert hit.contig == "NZ_CP007265.1"
    assert hit.start == 1438419 and hit.end == 1439100
    assert hit.percent_identity == 98.39


def test_parse_plasmidfinder_tsv_missing_file_returns_empty():
    assert parse_plasmidfinder_tsv("G001", None) == ()


def test_write_plasmid_hits(tmp_path: Path):
    tsv = tmp_path / "G001.plasmidfinder.tsv"
    tsv.write_text(HEADER + "\n" + REAL_ROW + "\n", encoding="utf-8")
    hits = parse_plasmidfinder_tsv("G001", tsv)

    output = tmp_path / "plasmid_hits.tsv"
    write_plasmid_hits(hits, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[:2] == ["genome_id", "replicon"]
    assert "IncFIB(AP001918)_1" in lines[1]
