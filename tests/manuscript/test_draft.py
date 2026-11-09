import csv
from pathlib import Path

import pytest

from modules.manuscript.draft import (
    CHECKLIST_FILE,
    DESCRIPTIVE_SECTIONS,
    Draft,
    FIGURE_FOR_SECTION,
    KIND_ORDER,
    _STATISTIC,
    enforce_results_rigour,
    results_subsections,
    esm_cutoff_sensitivity,
    MANUSCRIPT_FILE,
    MARK,
    NUMBERS_FILE,
    island_contig_breaks,
    lof_assembly_quality,
    measured_by_determinant_count,
    measured_vs_genotypic,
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


def test_checklist_groups_by_kind_then_hardest_first(tmp_path):
    """The checklist is a work list, so it is ordered by what each mark needs
    first and by urgency only within that -- an unsupported claim before a
    missing citation, and the hardest of each kind at the top."""
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    rows = list(csv.DictReader((summary.output_dir / CHECKLIST_FILE).open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) == sum(summary.marks_by_level.values())

    kinds = [row["kind"] for row in rows]
    assert kinds == sorted(kinds, key=KIND_ORDER.index)
    for kind in set(kinds):
        levels = [int(row["level"]) for row in rows if row["kind"] == kind]
        assert levels == sorted(levels, reverse=True)

    assert all(row["what_to_check"] and row["marks"] == MARK * int(row["level"]) for row in rows)
    assert all(row["tag"] == f"[{row['kind']}{row['level']}]" for row in rows)
    assert all(row["kind_meaning"] and row["who_acts"] for row in rows)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert all(f"[{row['marker_id']}]" in text for row in rows)


def test_every_mark_carries_a_known_kind(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    assert set(summary.marks_by_kind) == set(KIND_ORDER)
    assert sum(summary.marks_by_kind.values()) == sum(summary.marks_by_level.values())


def test_an_unknown_kind_is_refused():
    """A typo in a kind must fail loudly rather than quietly produce a mark
    nobody can act on."""
    draft = Draft()
    draft.heading("Results")
    with pytest.raises(ValueError, match="unknown mark kind"):
        draft.mark(2, "claim", "what to check", kind="Z")


def test_the_review_summary_splits_the_pipelines_work_from_the_authors(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Still the pipeline's to do" in text
    assert "The author's to do" in text
    pipeline_section = text.split("Still the pipeline's to do")[1].split("The author's to do")[0]
    # nothing the author alone can do may appear in the pipeline's list
    assert "[W" not in pipeline_section
    assert "[X" not in pipeline_section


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


def _esm_project(tmp_path: Path, damaging: int, total: int) -> Path:
    """A project whose ESM scores put `damaging` of `total` intact genomes
    below the -7 cut-off, all of them between -10 and -7."""
    root = _minimal_project(tmp_path)
    rows = []
    for index in range(total):
        worst = "-8.5" if index < damaging else "-2.0"
        rows.append([f"g{index}", "rdxA", "intact", "intact", "1", "False", "T58A", worst, worst, "T58A",
                     "missense" if index < damaging else "no"])
    _tsv(root / "output" / "protein_lm" / "genome_gene_scores.tsv",
         ["genome_id", "gene", "status", "detail", "n_substitutions", "has_indel", "substitutions",
          "llr_sum", "llr_min", "worst", "predicted_lof"], rows)
    _tsv(root / "output" / "protein_lm" / "gene_summary.tsv",
         ["gene", "genomes", "missing", "truncation", "missense_lof", "no_lof"],
         [["rdxA", str(total), "0", "0", str(damaging), str(total - damaging)]])
    return root


def test_esm_cutoff_sensitivity_counts_each_cutoff_per_gene(tmp_path):
    root = _esm_project(tmp_path, damaging=6, total=10)
    sensitivity = esm_cutoff_sensitivity(root / "output" / "protein_lm" / "genome_gene_scores.tsv")
    assert len(sensitivity) == 1
    gene, intact, counts = sensitivity[0]
    # Every damaging score is -8.5: below -7, above -10 and -14.
    assert (gene, intact) == ("rdxA", 10)
    assert counts == [(-7.0, 6), (-10.0, 0), (-14.0, 0)]
    assert esm_cutoff_sensitivity(tmp_path / "missing.tsv") == []


def test_a_cutoff_that_calls_most_genomes_damaging_is_flagged_as_critical(tmp_path):
    root = _esm_project(tmp_path, damaging=6, total=10)
    summary = run_manuscript_draft(root)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "60% of intact genomes are called damaging at LLR < -7" in text
    assert "only 0% at LLR < -10" in text
    assert any(note["claim"].startswith("rdxA: most intact genomes")
               for note in csv.DictReader((summary.output_dir / CHECKLIST_FILE).open(encoding="utf-8"),
                                          delimiter="\t"))


def test_a_cutoff_that_calls_a_minority_damaging_is_not_flagged(tmp_path):
    root = _esm_project(tmp_path, damaging=3, total=10)
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "called damaging at LLR < -7" not in text
    assert "3 at LLR < -7 (30%)" in text


def _lof_project(tmp_path: Path, called_contigs: int) -> Path:
    """40 genomes: 20 with a frxA truncation (whose assemblies have
    `called_contigs` contigs), 20 intact with 50 contigs."""
    root = _minimal_project(tmp_path)
    qc, calls = [], []
    for index in range(40):
        truncated = index < 20
        contigs = called_contigs if truncated else 50
        qc.append([f"g{index}", "PASS", "300000", str(contigs)])
        calls.append([f"g{index}", "frxA_LoF", "resistant" if truncated else "wild_type",
                      "L39*" if truncated else "intact"])
    _tsv(root / "output" / "qc" / "qc_report.tsv",
         ["genome_id", "status", "N50", "sequence_count"], qc)
    _tsv(root / "output" / "amr" / "point_mutation_calls.tsv",
         ["genome_id", "site_id", "status", "observed"], calls)
    _tsv(root / "output" / "amr" / "amr_report.tsv",
         ["genome_id", "total_amr_genes", "drug_classes"], [[f"g{i}", "1", "MACROLIDE"] for i in range(40)])
    return root


def test_lof_assembly_quality_reports_each_group(tmp_path):
    root = _lof_project(tmp_path, called_contigs=400)
    quality = lof_assembly_quality(root / "output" / "amr" / "point_mutation_calls.tsv",
                                   root / "output" / "qc" / "qc_report.tsv")
    assert quality["frxA_LoF"]["resistant"] == (20, 400, 300000, 400)
    assert quality["frxA_LoF"]["wild_type"] == (20, 50, 300000, 50)


def test_a_truncation_tracking_fragmentation_is_critical_but_an_even_one_is_not(tmp_path):
    fragmented = _lof_project(tmp_path / "bad", called_contigs=400)
    text = (run_manuscript_draft(fragmented).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "assembly fragmentation explains much of it" in text
    assert f"{MARK * 3} [" in text.split("frxA_LoF loss of function")[1][:400]

    even = _lof_project(tmp_path / "good", called_contigs=52)
    text = (run_manuscript_draft(even).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "assembly fragmentation does not explain it" in text
    # Still worth a look, but it is no longer a question of data quality.
    assert f"{MARK * 2} [" in text.split("frxA_LoF loss of function")[1][:400]


def _measured_project(tmp_path: Path) -> Path:
    """4 genomes with measured macrolide results; the pipeline calls a
    determinant in g1 (measured resistant), g2 (measured susceptible) and
    g4 (measured resistant), and misses g3 (measured resistant)."""
    root = _minimal_project(tmp_path)
    _tsv(root / "output" / "amr" / "amr_hits.tsv",
         ["genome_id", "method", "element_type", "drug_class", "gene_symbol"], [])
    _tsv(root / "output" / "amr" / "point_mutation_calls.tsv",
         ["genome_id", "site_id", "status", "drug_class", "evidence", "observed"],
         [[g, "rrl_A2143G", "resistant", "MACROLIDE", "established", "G"] for g in ("g1", "g2", "g4")])
    (root / "input").mkdir(exist_ok=True)
    _tsv(root / "input" / "measured_phenotypes.tsv",
         ["genome_id", "drug_class", "phenotype", "source"],
         [["g1", "MACROLIDE", "resistant", "agar dilution"],
          ["g2", "MACROLIDE", "susceptible", "agar dilution"],
          ["g3", "MACROLIDE", "Resistant", "agar dilution"],
          ["g4", "MACROLIDE", "resistant", "agar dilution"],
          ["g5", "MACROLIDE", "not tested", "agar dilution"]])
    return root


def test_measured_vs_genotypic_scores_each_drug_class(tmp_path):
    root = _measured_project(tmp_path)
    agreements = measured_vs_genotypic(root)
    assert len(agreements) == 1
    row = agreements[0]
    # g5's "not tested" is not a phenotype and is dropped.
    assert (row.drug_class, row.genomes, row.measured_resistant) == ("MACROLIDE", 4, 3)
    assert (row.true_positive, row.false_positive, row.false_negative) == (2, 1, 1)
    assert row.sensitivity == 2 / 3 and row.specificity == 0.0
    assert measured_vs_genotypic(_minimal_project(tmp_path / "bare")) == []


def test_a_measured_subset_turns_the_critical_caveat_into_a_number(tmp_path):
    bare = run_manuscript_draft(_minimal_project(tmp_path / "bare"))
    text = (bare.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "never measured" in text

    scored = run_manuscript_draft(_measured_project(tmp_path / "scored"))
    text = (scored.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Genotypic calls against measured susceptibility" in text
    assert "sensitivity 67%, specificity 0%" in text
    assert "never measured" not in text


def test_measured_by_determinant_count_buckets_genomes_and_tests_carriers(tmp_path):
    root = _minimal_project(tmp_path)
    _tsv(root / "output" / "amr" / "amr_hits.tsv",
         ["genome_id", "method", "element_type", "drug_class", "gene_symbol"], [])
    # g1 one determinant, g2 two, g3-g6 none.
    calls = [["g1", "rrs_A926N", "resistant", "TETRACYCLINE", "established", "T"],
             ["g2", "rrs_A926N", "resistant", "TETRACYCLINE", "established", "T"],
             ["g2", "rrs_A928N", "resistant", "TETRACYCLINE", "established", "T"]]
    _tsv(root / "output" / "amr" / "point_mutation_calls.tsv",
         ["genome_id", "site_id", "status", "drug_class", "evidence", "observed"], calls)
    (root / "input").mkdir(exist_ok=True)
    _tsv(root / "input" / "measured_phenotypes.tsv",
         ["genome_id", "drug_class", "phenotype"],
         [["g1", "TETRACYCLINE", "resistant"], ["g2", "TETRACYCLINE", "resistant"],
          ["g3", "TETRACYCLINE", "susceptible"], ["g4", "TETRACYCLINE", "susceptible"],
          ["g5", "TETRACYCLINE", "susceptible"], ["g6", "TETRACYCLINE", "susceptible"]])
    counted = measured_by_determinant_count(root, "Test organism")
    rows, p_value = counted["TETRACYCLINE"]
    assert [(r.determinants, r.genomes, r.measured_resistant) for r in rows] == [
        ("0", 4, 0), ("1", 1, 1), ("2 or more", 1, 1)]
    assert p_value is not None and p_value < 0.1
    text = (run_manuscript_draft(root).output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "How much resistance one determinant buys" in text
    assert "1: 1/1 resistant (100.0%)" in text


def test_determinant_levels_reads_the_grade_from_the_catalogue():
    from modules.manuscript.draft import determinant_levels
    levels = determinant_levels("Helicobacter pylori")
    # A single 16S 926-928 change only shifts the MIC; a 23S change crosses
    # the breakpoint on its own.
    assert levels["rrs_A926N"] == "low" and levels["rrl_A2143G"] == "high"
    assert determinant_levels("Organism with no catalogue") == {}


def test_results_subsections_are_found_inside_results_only():
    lines = ["# Title", "", "## Methods", "", "### Annotation", "text",
             "## Results", "", "### Dataset", "a", "b", "### Pangenome", "c",
             "## Discussion", "", "### Not a result"]
    spans = results_subsections(lines)
    assert [title for title, _start, _stop in spans] == ["Dataset", "Pangenome"]
    title, start, stop = spans[0]
    assert lines[start] == "### Dataset"
    assert lines[start + 1:stop] == ["a", "b"]


def test_results_subsections_tolerate_a_draft_with_no_results():
    assert results_subsections(["# Title", "## Methods"]) == []


def test_a_subsection_without_a_statistic_is_marked(tmp_path):
    draft = Draft()
    draft.heading("Results")
    draft.heading("Antibiotic consumption and resistance", 3)
    draft.para("Consumption was higher in some countries than others.")
    enforce_results_rigour(draft)
    text = "\n".join(draft.lines)
    assert "reports no test statistic" in text
    assert any(n.claim == "No test statistic in this subsection" for n in draft.notes)


def test_a_subsection_with_a_statistic_is_left_alone():
    for statistic in ("p = 0.004", "p 0.004", "R2 0.31", "Spearman rho 0.4",
                      "odds ratio 67.5", "significance threshold of 8e-09",
                      "adjusted Rand index 0.36", "silhouette 0.30"):
        draft = Draft()
        draft.heading("Results")
        draft.heading("Antibiotic consumption and resistance", 3)
        draft.para(f"Resistance tracked consumption ({statistic}).")
        enforce_results_rigour(draft)
        assert "reports no test statistic" not in "\n".join(draft.lines), statistic


def test_counts_alone_do_not_pass_as_a_statistic():
    """The whole point of the rule: 300 of 900 genomes carried X is a
    description, not a test."""
    draft = Draft()
    draft.heading("Results")
    draft.heading("Antibiotic consumption and resistance", 3)
    draft.para("300 of 900 genomes (33 per cent) carried the determinant.")
    enforce_results_rigour(draft)
    assert "reports no test statistic" in "\n".join(draft.lines)


def test_a_registered_figure_is_referenced_with_its_panel():
    draft = Draft()
    draft.heading("Results")
    draft.heading("How much resistance one determinant buys", 3)
    draft.para("Carrying two determinants raised resistance (p = 0.001).")
    enforce_results_rigour(draft)
    text = "\n".join(draft.lines)
    assert "Figure 3b" in text
    assert "figure5_validation.svg" in text


def test_an_existing_figure_reference_is_not_duplicated():
    draft = Draft()
    draft.heading("Results")
    draft.heading("Dataset", 3)
    draft.para("The collection is shown in Figure 1.")
    enforce_results_rigour(draft)
    assert "\n".join(draft.lines).count("Figure 1") == 1


def test_a_subsection_with_no_figure_at_all_is_marked():
    """Uses a heading that is in neither registry, so the test keeps testing
    the rule rather than the current contents of FIGURE_FOR_SECTION."""
    title = "A subsection nothing is registered for"
    assert title not in FIGURE_FOR_SECTION and title not in DESCRIPTIVE_SECTIONS

    draft = Draft()
    draft.heading("Results")
    draft.heading(title, 3)
    draft.para("Scores were low for many genomes (p = 0.01).")
    enforce_results_rigour(draft)
    assert any(n.claim == "No figure supports this subsection" for n in draft.notes)


def test_a_declared_descriptive_subsection_says_so_instead_of_being_failed():
    """A descriptive passage is allowed, but the reader must not have to guess
    whether it is a claim -- so it states it, and the author confirms."""
    draft = Draft()
    draft.heading("Results")
    draft.heading("Sequence typing", 3)
    draft.para("Most genomes carried novel alleles.")
    enforce_results_rigour(draft)
    text = "\n".join(draft.lines)
    assert "makes no statistical claim" in text
    assert "reports no test statistic" not in text
    assert any(n.claim == "Subsection declared descriptive" for n in draft.notes)
    assert all(n.kind == "W" for n in draft.notes if n.claim == "Subsection declared descriptive")


def test_every_declared_descriptive_section_is_a_real_subsection_name(tmp_path):
    """A typo in DESCRIPTIVE_SECTIONS would silently fail to exempt anything,
    or worse, exempt a section that was renamed."""
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    lines = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8").splitlines()
    titles = {title for title, _s, _e in results_subsections(lines)}
    assert DESCRIPTIVE_SECTIONS <= titles or not titles


def test_every_registered_figure_section_is_a_real_subsection_name(tmp_path):
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    lines = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8").splitlines()
    titles = {title for title, _s, _e in results_subsections(lines)}
    unknown = set(FIGURE_FOR_SECTION) - titles
    assert not unknown or not titles, f"registered for sections that do not exist: {unknown}"


def test_the_real_project_results_all_carry_a_figure_and_a_statistic_or_are_marked(tmp_path):
    """Nothing may slip through silently: a subsection either satisfies the
    rule or appears in the checklist."""
    root = _minimal_project(tmp_path)
    summary = run_manuscript_draft(root)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    lines = text.splitlines()
    for title, start, stop in results_subsections(lines):
        body = "\n".join(lines[start + 1:stop])
        has_figure = "Figure" in body or "No figure accompanies" in body
        has_claim = ("no test statistic" in body or "makes no statistical claim" in body
                     or _STATISTIC.search(body))
        assert has_figure, title
        assert has_claim, title


def test_methods_quote_the_model_iqtree_actually_used(tmp_path):
    """The Methods used to state a hardcoded GTR+G4 while the run reported
    GTR+F+G4. The model must be read off IQ-TREE's own report."""
    root = _minimal_project(tmp_path)
    phylo = root / "output" / "phylogeny"
    phylo.mkdir(parents=True, exist_ok=True)
    (phylo / "tree.treefile").write_text("((a:0.1,b:0.1):0.1,c:0.1);\n")
    (phylo / "tree.iqtree").write_text(
        "Type of analysis: tree reconstruction + ultrafast bootstrap (1000 replicates)\n"
        "Input data: 1526 sequences with 1138553 nucleotide sites\n"
        "Model of substitution: GTR+F+G4\n")
    summary = run_manuscript_draft(root)
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "GTR+F+G4" in text
    assert "1000 replicates" in text
    assert "GTR+G4," not in text


def test_a_missing_iqtree_report_is_marked_not_guessed(tmp_path):
    root = _minimal_project(tmp_path)
    phylo = root / "output" / "phylogeny"
    phylo.mkdir(parents=True, exist_ok=True)
    (phylo / "tree.treefile").write_text("((a:0.1,b:0.1):0.1,c:0.1);\n")
    summary = run_manuscript_draft(root)
    assert any("substitution model" in n.claim.lower() for n in _notes(summary))


def _notes(summary):
    import csv as _csv
    with (summary.output_dir / CHECKLIST_FILE).open(encoding="utf-8") as handle:
        rows = list(_csv.DictReader(handle, delimiter="\t"))

    class _Note:
        def __init__(self, row):
            self.claim = row["claim"]
            self.kind = row["kind"]
    return [_Note(r) for r in rows]


def test_a_cited_figure_that_was_never_written_is_marked(tmp_path, monkeypatch):
    """A Results section pointing at a figure file that does not exist is a
    broken reference the author would otherwise find at submission."""
    import modules.manuscript.draft as draft_module

    root = _minimal_project(tmp_path)
    figures = root / "output" / "manuscript" / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    (figures / "figure1_dataset.svg").write_text("<svg/>", encoding="utf-8")
    monkeypatch.setitem(draft_module.FIGURE_FOR_SECTION, "Dataset",
                        ("figure_that_does_not_exist.svg", 1, ""))
    summary = run_manuscript_draft(root)
    claims = {n.claim for n in _notes(summary)}
    assert "A figure the Results cites is not on disk" in claims


def test_a_figure_nobody_cites_is_marked(tmp_path):
    root = _minimal_project(tmp_path)
    figures = root / "output" / "manuscript" / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    (figures / "figure99_stray.svg").write_text("<svg/>", encoding="utf-8")
    summary = run_manuscript_draft(root)
    claims = {n.claim for n in _notes(summary)}
    assert "A figure exists that no Results section cites" in claims


def test_a_review_finding_becomes_a_mark_and_never_text(tmp_path):
    """A review is a reading, not a measurement. It may raise a mark; it may
    not write a sentence into the paper."""
    from modules.manuscript.review_packet import FINDINGS_FILE, PACKET_DIR, build_packet

    root = _minimal_project(tmp_path)
    run_manuscript_draft(root)
    packet = root / "output" / "manuscript" / PACKET_DIR
    build_packet(root, force=True)
    (packet / FINDINGS_FILE).write_text(
        "section\tseverity\tclaim\twhat_to_check\tsource\tquote\n"
        "Dataset\t3\tThe denominator is wrong\tRecount it.\tout/qc.tsv\tsome sentence\n",
        encoding="utf-8")

    summary = run_manuscript_draft(root)
    assert summary.marks_by_kind["S"] == 1
    notes = _notes(summary)
    finding = next(n for n in notes if n.kind == "S")
    assert finding.claim == "The denominator is wrong"
    text = (summary.output_dir / MANUSCRIPT_FILE).read_text(encoding="utf-8")
    assert "Raised by review" in text
    # the finding appears as a mark, not as a claim of the paper's own
    assert "not reproducible" in text


def test_unverified_marks_sort_after_everything_the_pipeline_measured(tmp_path):
    """A suggestion from a review, and prose nobody has checked, must never
    appear above a defect the pipeline measured."""
    from modules.manuscript.draft import KIND_ORDER

    measured = {"X", "A", "K", "C", "W"}
    unverified = {"S", "D"}
    assert set(KIND_ORDER) == measured | unverified
    assert max(KIND_ORDER.index(k) for k in measured) < min(KIND_ORDER.index(k) for k in unverified)
