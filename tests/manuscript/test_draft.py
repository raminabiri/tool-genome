import csv
from pathlib import Path

from modules.manuscript.draft import (
    CHECKLIST_FILE,
    MANUSCRIPT_FILE,
    MARK,
    NUMBERS_FILE,
    island_contig_breaks,
    loss_of_function_profile,
    run_manuscript_draft,
    sampling_years,
    singleton_length_profile,
)


def _tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _minimal_project(tmp_path: Path) -> Path:
    root = tmp_path / "pseudomonas_aeruginosa"
    (root / "config").mkdir(parents=True)
    (root / "config" / "project.yaml").write_text("organism: Pseudomonas_aeruginosa\n", encoding="utf-8")
    _tsv(root / "output" / "qc" / "qc_report.tsv",
         ["genome_id", "status", "N50"],
         [["g1", "PASS", "100000"], ["g2", "PASS", "200000"], ["g3", "FAIL", "1000"]])
    _tsv(root / "output" / "amr" / "amr_report.tsv",
         ["genome_id", "total_amr_genes", "drug_classes"], [["g1", "2", "MACROLIDE"], ["g2", "0", ""]])
    return root


def test_draft_names_the_organism_and_marks_what_it_cannot_support(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Pseudomonas aeruginosa" in text
    # The framing of the study and "resistance was never measured" are the
    # two claims no pipeline can settle on its own.
    assert summary.marks_by_level[3] >= 2
    assert MARK * 3 in text
    # QC singular/plural must read as English, since this goes to a journal.
    assert "1 assembly failed quality control and was excluded" in text


def test_sections_appear_only_when_their_input_exists(tmp_path):
    root = _minimal_project(tmp_path)
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Genome selection and quality control" in text
    assert "Population-aware association study" not in text
    assert "Pangenome" not in text

    _tsv(root / "output" / "gwas" / "gwas_summary.tsv",
         ["phenotype", "cases", "controls", "patterns", "threshold", "hits", "note"],
         [["MACROLIDE", "40", "60", "5000", "1e-05", "7", ""],
          ["PHENICOL", "2", "98", "0", "", "0", "skipped: < 20 cases or controls"]])
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Population-aware association study" in text
    assert "1 drug classes had enough cases and controls to test; PHENICOL did not" in text


def test_every_number_is_written_with_its_source_file(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    rows = list(csv.DictReader((summary.output_dir / NUMBERS_FILE).open(encoding="utf-8"), delimiter="\t"))
    assert rows and all(row["source"] for row in rows)
    assert {"genomes_screened": "3", "genomes_failed": "1"}.items() <= {
        row["key"]: row["value"] for row in rows}.items()
    assert summary.numbers == len(rows)


def test_checklist_lists_one_row_per_mark_hardest_first(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    rows = list(csv.DictReader((summary.output_dir / CHECKLIST_FILE).open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) == sum(summary.marks_by_level.values())
    levels = [int(row["level"]) for row in rows]
    assert levels == sorted(levels, reverse=True)
    assert all(row["what_to_check"] and row["marks"] == MARK * int(row["level"]) for row in rows)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert all(f"[{row['marker_id']}]" in text for row in rows)


def test_prevalence_uses_the_aggregate_rows_so_genomes_are_not_counted_twice(tmp_path):
    root = _minimal_project(tmp_path)
    _tsv(root / "output" / "resistance_trends" / "prevalence_by_year.tsv",
         ["drug_class", "country", "year", "n", "resistant", "prevalence"],
         [["MACROLIDE", "ALL", "2020", "10", "4", "0.4"],
          ["MACROLIDE", "Iran", "2020", "6", "3", "0.5"],
          ["MACROLIDE", "Japan", "2020", "4", "1", "0.25"]])
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "40.0% (4/10 genomes)" in text


def test_empty_lineage_columns_are_flagged_instead_of_reported_as_zero(tmp_path):
    root = _minimal_project(tmp_path)
    _tsv(root / "output" / "phylogeny" / "lineage_assignments.tsv",
         ["genome_id", "lineage_id", "cluster_id"], [["g1", "", ""], ["g2", "", ""]])
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "No lineage or cluster assignment is available" in text
    assert "0 lineages" not in text


def test_singleton_length_profile_separates_fragments_from_core_genes(tmp_path):
    matrix = tmp_path / "gene_presence_absence.csv"
    header = ["Gene", "Annotation", "No. isolates", "Avg group size nuc"]
    rows = [["core1", "DNA gyrase subunit A", "10", "2400"],
            ["core2", "elongation factor Tu", "10", "1200"],
            ["frag1", "hypothetical protein", "1", "150"],
            ["frag2", "hypothetical protein", "1", "180"],
            ["real1", "flagellar hook protein", "1", "900"]]
    with matrix.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    profile = singleton_length_profile(matrix)
    assert profile["singletons"] == 3
    assert profile["median_nt"] == 180 and profile["core_median_nt"] == 1800
    assert profile["short_fraction"] == 2 / 3 and profile["hypothetical_fraction"] == 2 / 3
    assert singleton_length_profile(tmp_path / "missing.csv") is None


def test_island_contig_breaks_counts_only_islands_crossing_a_junction(tmp_path):
    path = tmp_path / "pathogenicity_islands.tsv"
    _tsv(path, ["genome_id", "island_id", "contig", "start", "end", "end_contig", "length"],
         [["g1", "i1", "c1", "1", "100", "c1", "100"],
          ["g1", "i2", "c1", "1", "100", "c2", "100"],
          ["g2", "i3", "c3", "1", "100", "", "100"]])
    assert island_contig_breaks(path) == (3, 1)


def test_loss_of_function_profile_ranks_sites_by_resistant_calls(tmp_path):
    path = tmp_path / "point_mutation_calls.tsv"
    _tsv(path, ["genome_id", "site_id", "status", "observed"],
         [["g1", "frxA_LoF", "resistant", "L39*"],
          ["g2", "frxA_LoF", "resistant", "L74*"],
          ["g3", "frxA_LoF", "missing", "absent"],
          ["g4", "rdxA_LoF", "resistant", "Q50*"],
          ["g5", "gyrA_N87", "resistant", "K"]])
    assert loss_of_function_profile(path) == [("frxA_LoF", 2, 1), ("rdxA_LoF", 1, 0)]


def test_sampling_years_reads_whichever_date_column_exists():
    assert sampling_years([{"collection_date": "2014-05-02"}, {"decimal_year": "1998.5"},
                           {"year": "2001"}, {"collection_date": ""}]) == ["1998", "2001", "2014"]
