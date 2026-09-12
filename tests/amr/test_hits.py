from pathlib import Path

from modules.amr.hits import (
    build_amr_genotype_matrix,
    build_amr_report,
    parse_amrfinder_tsv,
    write_amr_genotype_matrix,
    write_amr_hits,
    write_amr_report,
)

# Older AMRFinderPlus column names (pre-4.x), used to check the
# backward-compatibility fallback path.
HEADER = (
    "Protein identifier\tContig id\tStart\tStop\tStrand\tGene symbol\tSequence name\t"
    "Scope\tElement type\tElement subtype\tClass\tSubclass\tMethod\tTarget length\t"
    "Reference sequence length\t% Coverage of reference sequence\t% Identity to reference sequence\t"
    "Alignment length\tAccession of closest sequence\tName of closest sequence"
)

# Actual AMRFinderPlus 4.2.7 column names, confirmed against a real run.
CURRENT_HEADER = (
    "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\t"
    "Scope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\t"
    "Reference sequence length\t% Coverage of reference\t% Identity to reference\t"
    "Alignment length\tClosest reference accession\tClosest reference name"
)


def _row(gene: str, drug_class: str, coverage: str = "100.0", identity: str = "99.5") -> str:
    return (
        f"prot1\tcontig1\t1\t100\t+\t{gene}\t{gene} protein\tcore\tAMR\tAMR\t"
        f"{drug_class}\t{drug_class}\tALLELEX\t100\t100\t{coverage}\t{identity}\t100\tACC1\tref name"
    )


def _write_tsv(path: Path, genes: list[tuple[str, str]], header: str = HEADER) -> None:
    lines = [header, *[_row(gene, drug_class) for gene, drug_class in genes]]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_parse_amrfinder_tsv_reads_by_column_name(tmp_path: Path):
    tsv = tmp_path / "G001.tsv"
    _write_tsv(tsv, [("blaTEM-1", "BETA-LACTAM")])

    hits = parse_amrfinder_tsv("G001", tsv)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.genome_id == "G001"
    assert hit.gene_symbol == "blaTEM-1"
    assert hit.drug_class == "BETA-LACTAM"
    assert hit.percent_identity == 99.5
    assert hit.contig == "contig1"


def test_parse_amrfinder_tsv_reads_current_4x_column_names(tmp_path: Path):
    tsv = tmp_path / "G001.tsv"
    _write_tsv(tsv, [("copP", "COPPER")], header=CURRENT_HEADER)

    hits = parse_amrfinder_tsv("G001", tsv)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.gene_symbol == "copP"
    assert hit.sequence_name == "copP protein"
    assert hit.element_type == "AMR"
    assert hit.drug_class == "COPPER"
    assert hit.percent_identity == 99.5


def test_parse_missing_file_returns_empty():
    assert parse_amrfinder_tsv("G001", None) == ()
    assert parse_amrfinder_tsv("G001", Path("/nonexistent.tsv")) == ()


def test_genotype_matrix_and_writer(tmp_path: Path):
    tsv_a = tmp_path / "a.tsv"
    tsv_b = tmp_path / "b.tsv"
    _write_tsv(tsv_a, [("blaTEM-1", "BETA-LACTAM")])
    _write_tsv(tsv_b, [("tet(A)", "TETRACYCLINE")])

    hits = parse_amrfinder_tsv("G001", tsv_a) + parse_amrfinder_tsv("G002", tsv_b)
    matrix = build_amr_genotype_matrix(hits)

    assert matrix["G001"] == {"blaTEM-1": True}
    assert matrix["G002"] == {"tet(A)": True}

    output = tmp_path / "matrix.tsv"
    write_amr_genotype_matrix(matrix, ("G001", "G002"), output)
    lines = output.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert header[0] == "genome_id"
    assert "blaTEM-1" in header and "tet(A)" in header


def test_amr_report_summarizes_per_genome(tmp_path: Path):
    tsv_a = tmp_path / "a.tsv"
    _write_tsv(tsv_a, [("blaTEM-1", "BETA-LACTAM"), ("tet(A)", "TETRACYCLINE")])
    hits = parse_amrfinder_tsv("G001", tsv_a)

    summaries = build_amr_report(hits, ("G001", "G002"))
    by_id = {s.genome_id: s for s in summaries}

    assert by_id["G001"].total_genes == 2
    assert set(by_id["G001"].drug_classes) == {"BETA-LACTAM", "TETRACYCLINE"}
    assert by_id["G002"].total_genes == 0

    output = tmp_path / "report.tsv"
    write_amr_report(summaries, output)
    assert output.exists()


def test_write_amr_hits(tmp_path: Path):
    tsv = tmp_path / "a.tsv"
    _write_tsv(tsv, [("blaTEM-1", "BETA-LACTAM")])
    hits = parse_amrfinder_tsv("G001", tsv)

    output = tmp_path / "hits.tsv"
    write_amr_hits(hits, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "genome_id"
    assert "blaTEM-1" in lines[1]
