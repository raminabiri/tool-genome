import csv
from pathlib import Path

from modules.manuscript import figures as fig
from modules.manuscript.svg import Figure, Panel, nice_ticks, scale


def _tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def test_scale_maps_the_domain_onto_the_canvas_and_survives_a_flat_domain():
    to_x = scale((0, 10), (100, 200))
    assert (to_x(0), to_x(5), to_x(10)) == (100, 150, 200)
    flat = scale((7, 7), (100, 200))
    assert flat(7) == 150


def test_nice_ticks_are_round_numbers_covering_the_range():
    assert nice_ticks(0, 100, 5) == [0, 20, 40, 60, 80, 100]
    assert nice_ticks(0, 100, 3) == [0, 50, 100]
    assert nice_ticks(0, 1, 4)[0] == 0
    assert nice_ticks(5, 5) == [5]


def test_figure_escapes_text_and_writes_a_surface(tmp_path):
    figure = Figure(100, 50)
    figure.text(5, 10, 'gene <A> & "B"')
    path = figure.save(tmp_path / "f.svg", "title")
    body = path.read_text()
    assert body.startswith("<svg") and body.rstrip().endswith("</svg>")
    assert "&lt;A&gt; &amp;" in body and "&quot;B&quot;" in body
    assert 'fill="#fcfcfb"' in body


def test_bar_value_sits_inside_a_bar_that_reaches_the_top():
    figure = Figure(200, 200)
    panel = Panel(20, 20, 160, 160)
    figure.bar_value(100, panel.top + 2, panel, "100")   # full-height bar
    figure.bar_value(100, panel.top + 90, panel, "50")   # half-height bar
    inside, above = figure.parts
    assert 'fill="#fcfcfb"' in inside      # drawn on the bar, in surface ink
    assert 'fill="#52514e"' in above       # drawn above the bar, in soft ink


def _project(tmp_path: Path) -> Path:
    root = tmp_path / "project"
    _tsv(root / "output" / "epidemiology" / "epi_metadata.tsv",
         ["genome_id", "collection_date", "decimal_year", "geo_location", "country"],
         [[f"g{i}", f"20{10 + i % 9}-01-01", "", "", "Iran" if i % 2 else "Japan"] for i in range(20)])
    return root


def test_each_figure_is_skipped_when_its_input_is_missing(tmp_path):
    """Every builder must return None on a bare project rather than raise or
    write an empty figure. The count comes from the builder list itself, so
    adding a figure cannot leave this test asserting a stale number."""
    root = tmp_path / "bare"
    out = root / "figures"
    builders = [name for name in dir(fig)
                if name.startswith("figure_") and callable(getattr(fig, name))]
    assert len(builders) >= 7
    for name in builders:
        assert getattr(fig, name)(root, out) is None, name
    summary = fig.run_figures(root)
    assert summary.written == ()
    assert len(summary.skipped) == len(builders)


def test_dataset_figure_is_drawn_from_the_metadata(tmp_path):
    root = _project(tmp_path)
    path = fig.figure_dataset(root, root / "figures")
    assert path is not None
    body = path.read_text()
    assert "Genomes per country" in body and "Iran" in body and "Japan" in body
    assert "Genomes per collection year" in body


def test_gwas_figure_marks_catalogued_sites_and_flags_underflowed_p(tmp_path):
    root = _project(tmp_path)
    _tsv(root / "output" / "gwas" / "hits_annotated.tsv",
         ["phenotype", "unitig", "af", "lrt_pvalue", "beta", "gene_product", "cds_position",
          "known_site", "catalog_gene"],
         [["MACROLIDE", "AAA", "0.1", "0", "0.9", "23S ribosomal RNA", "1-30", "rrl A2143G", "rrl"],
          ["MACROLIDE", "CCC", "0.1", "1e-20", "0.5", "hypothetical protein", "1-30", "", ""]])
    path = fig.figure_gwas(root, root / "figures")
    body = path.read_text()
    assert "p below double precision" in body
    assert "on a catalogued resistance site" in body


def test_tree_figure_needs_both_a_tree_and_determinants(tmp_path):
    root = _project(tmp_path)
    names = [f"g{i}" for i in range(8)]
    level = [f"{n}:1" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):1" for i in range(0, len(level), 2)]
    (root / "output" / "phylogeny").mkdir(parents=True)
    (root / "output" / "phylogeny" / "tree.treefile").write_text(level[0].rsplit(":", 1)[0] + ";")
    # No AMR output yet: nothing to mark beside the tree.
    assert fig.figure_tree(root, root / "figures") is None
    _tsv(root / "output" / "amr" / "amr_hits.tsv",
         ["genome_id", "method", "element_type", "drug_class", "gene_symbol"], [])
    _tsv(root / "output" / "amr" / "point_mutation_calls.tsv",
         ["genome_id", "site_id", "status", "drug_class", "evidence", "observed"],
         [[f"g{i}", "rrl_A2143G", "resistant", "MACROLIDE", "established", "G"] for i in (0, 1, 5)])
    path = fig.figure_tree(root, root / "figures")
    assert path is not None and "rrl_A2143G" in path.read_text()


def test_recombination_figure_compares_branch_signal_and_origins(tmp_path):
    root = _project(tmp_path)
    _tsv(
        root / "output" / "recombination" / "recombination_summary.tsv",
        ["recombinant_fraction", "branch_fraction_median", "branch_fraction_max", "r_over_m", "branches"],
        [["0.80", "0.0013", "0.15", "0.024", "797"]],
    )
    _tsv(
        root / "output" / "recombination" / "origins_vs_recombination.tsv",
        ["determinant", "carriers_raw", "gains_raw", "gains_filtered", "survives"],
        [["gyrA_D91G", "14", "13", "13", "survives the correction"]],
    )

    path = fig.figure_recombination(root, root / "figures")

    assert path is not None
    body = path.read_text()
    assert "r/m 0.024" in body
    assert "gyrA_D91G" in body
    assert "recombination-filtered tree" in body


def test_pangenome_figure_shows_occupancy_and_singleton_diagnostics(tmp_path):
    root = _project(tmp_path)
    _tsv(
        root / "output" / "pangenomics" / "pangenome_stats.tsv",
        ["core_genes", "soft_core_genes", "shell_genes", "cloud_genes"],
        [["10", "2", "3", "20"]],
    )
    _tsv(
        root / "output" / "manuscript" / "numbers.tsv",
        ["key", "value", "source"],
        [
            ["singleton_median_nt", "254", "gene_presence_absence.csv"],
            ["core_median_nt", "856", "gene_presence_absence.csv"],
            ["singleton_short_pct", "58.6%", "gene_presence_absence.csv"],
            ["singleton_hypothetical_pct", "81.2%", "gene_presence_absence.csv"],
        ],
    )

    path = fig.figure_pangenome(root, root / "figures")

    assert path is not None
    body = path.read_text()
    assert "Cloud" in body
    assert "58.6%" in body
    assert "81.2%" in body


def test_sequence_typing_figure_distinguishes_assigned_and_unresolved(tmp_path):
    root = _project(tmp_path)
    _tsv(
        root / "output" / "typing" / "mlst_calls.tsv",
        ["genome_id", "st"],
        [["g1", "123"], ["g2", "-"], ["g3", "456"]],
    )

    path = fig.figure_sequence_typing(root, root / "figures")

    assert path is not None
    body = path.read_text()
    assert "ST assigned" in body and "Unresolved" in body
    assert ">2<" in body and ">1<" in body
