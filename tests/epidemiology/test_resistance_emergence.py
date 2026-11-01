from pathlib import Path

from modules.epidemiology.resistance_emergence import (
    consumption_tables,
    emergence_tables,
    fitch,
    midpoint_root,
    parse_newick,
    run_resistance_emergence,
)


def _balanced(names: list[str]) -> str:
    level = [f"{n}:1" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):1" for i in range(0, len(level), 2)]
    return level[0].rsplit(":", 1)[0] + ";"


def test_parse_newick_keeps_tips_lengths_and_drops_support_labels():
    tree = parse_newick("((A:1,B:2)95:0.5,(C:1,D:1)80:1,E:3);")
    assert sorted(tree.tips()) == ["A", "B", "C", "D", "E"]
    b = tree.tips()["B"]
    assert tree.length[b] == 2 and tree.length[tree.parent[b]] == 0.5


def test_midpoint_root_splits_longest_path_in_half():
    # Longest path A..E = 1 + 0.5 + 3 = 4.5 -> root 2.25 from both ends.
    tree = midpoint_root(parse_newick("((A:1,B:1):0.5,C:1,E:3);"))
    assert len(tree.children[0]) == 2 and sorted(tree.tips()) == ["A", "B", "C", "E"]

    def depth(node):
        d = 0.0
        while node != 0:
            d, node = d + tree.length[node], tree.parent[node]
        return d
    assert abs(depth(tree.tips()["A"]) - 2.25) < 1e-9 and abs(depth(tree.tips()["E"]) - 2.25) < 1e-9


def test_fitch_counts_one_gain_for_a_clade_and_two_for_scattered_tips():
    tree = parse_newick("((A,B),(C,D));")
    tips = tree.tips()
    assert fitch(tree, {tips["A"], tips["B"]})[1:] == (1, 0)
    assert fitch(tree, {tips["A"], tips["C"]})[1:] == (2, 0)


def test_emergence_separates_clonal_spread_from_repeated_emergence():
    names = [f"g{i:02d}" for i in range(64)]
    tree = parse_newick(_balanced(names))
    clonal = set(names[:16])                # one clade
    scattered = set(names[::4])             # one tip in every 4-tip clade
    resistance = {g: {} for g in names}
    for g in clonal:
        resistance[g].setdefault("MACROLIDE", set()).add("rrl_A2143G")
    for g in scattered:
        resistance[g].setdefault("QUINOLONE", set()).add("gyrA_N87K")
    epi = {g: ("Iran" if i < 32 else "Japan", str(2000 + i % 20)) for i, g in enumerate(names)}

    origins, clusters = emergence_tables(tree, resistance, epi, min_carriers=5, permutations=50)
    by = {o.determinant: o for o in origins}
    assert by["rrl_A2143G"].gains == 1 and by["rrl_A2143G"].pattern == "clonal spread"
    assert by["rrl_A2143G"].largest_clade == 16 and by["rrl_A2143G"].largest_clade_countries == "Iran:16"
    assert by["gyrA_N87K"].gains == 16 and by["gyrA_N87K"].pattern == "repeated emergence"
    assert sum(c.size for c in clusters if c.determinant == "rrl_A2143G") == 16


def test_consumption_association_ranks_countries():
    countries = ["A", "B", "C", "D", "E"]
    screened, resistance, epi, consumption = set(), {}, {}, {}
    for k, country in enumerate(countries):
        consumption[(country, "MACROLIDE")] = float(k + 1)
        for i in range(20):
            g = f"{country}{i}"
            screened.add(g)
            epi[g] = (country, "2020")
            if i < 2 + 3 * k:
                resistance[g] = {"MACROLIDE": {"rrl_A2143G"}}
    rows, assoc = consumption_tables(resistance, epi, screened, consumption, min_genomes=20)
    assert len(rows) == 5
    assert assoc[0].drug_class == "MACROLIDE" and float(assoc[0].spearman_rho) == 1.0
    assert float(assoc[0].odds_ratio_per_log_consumption) > 1


def test_run_writes_tables_and_consumption_template(tmp_path: Path):
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    names = [f"g{i:02d}" for i in range(32)]
    (out / "phylogeny" / "tree.treefile").write_text(_balanced(names))
    (out / "amr").mkdir()
    (out / "amr" / "amr_report.tsv").write_text("genome_id\n" + "".join(f"{g}\n" for g in names))
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\n"
        + "".join(f"{g}\trrl_A2143G\tresistant\tMACROLIDE\testablished\n" for g in names[:8])
    )
    (out / "epidemiology").mkdir()
    (out / "epidemiology" / "epi_metadata.tsv").write_text(
        "genome_id\tdecimal_year\tcountry\n" + "".join(f"{g}\t2010.5\tIran\n" for g in names)
    )
    summary = run_resistance_emergence(tmp_path, permutations=20)
    assert summary.determinants == 1 and summary.clonal == 1
    assert (out / "resistance_emergence" / "determinant_origins.tsv").is_file()
    assert "Iran\tMACROLIDE" in (out / "resistance_emergence" / "consumption_template.tsv").read_text()


def test_consumption_class_without_resistance_is_reported_as_no_variation():
    from modules.epidemiology.resistance_emergence import consumption_tables
    genomes = {f"{c}{i}": (c, "2020") for c in "ABCD" for i in range(3)}
    consumption = {(c, "RIFAMYCIN"): float(n) for n, c in enumerate("ABCD", 1)}
    _, assoc = consumption_tables({}, genomes, set(genomes), consumption, min_genomes=3)
    row = next(r for r in assoc if r.drug_class == "RIFAMYCIN")
    assert row.countries == 4 and row.spearman_rho == "" and row.note.startswith("no variation")


def test_sensitivity_country_is_excluded_and_reported_alone():
    from modules.epidemiology.resistance_emergence import consumption_tables, single_country_rows
    genomes = {f"{c}{i}": (c, "2020") for c in "ABCDE" for i in range(4)}
    resistance = {g: {"MACROLIDE": {"rrl_A2143G"}} for g in genomes if int(g[1]) < "ABCDE".index(g[0])}
    consumption = {(c, "MACROLIDE"): float(n) for n, c in enumerate("ABCDE", 1)}
    rows, all_assoc = consumption_tables(resistance, genomes, set(genomes), consumption, min_genomes=3)
    _, rest = consumption_tables(resistance, genomes, set(genomes), consumption, min_genomes=3,
                                 exclude=frozenset({"E"}), subset="excluding E")
    assert (all_assoc[0].subset, all_assoc[0].countries) == ("all", 5)
    assert (rest[0].subset, rest[0].countries, rest[0].genomes) == ("excluding E", 4, 16)
    alone = single_country_rows(rows, "E")
    assert alone[0].subset == "E only" and alone[0].note.startswith("prevalence 1 (4/4)")


def test_excluded_determinants_leave_both_tables_and_are_listed():
    from modules.epidemiology.resistance_emergence import drop_determinants
    resistance = {
        "g1": {"BETA-LACTAM": {"pbp1a_S543R", "pbp1a_T556S"}},
        "g2": {"BETA-LACTAM": {"pbp1a_S543R"}, "MACROLIDE": {"rrl_A2143G"}},
    }
    kept, rows = drop_determinants(resistance, {"pbp1a_S543R": "lineage marker", "absent": "never seen"})
    assert kept == {"g1": {"BETA-LACTAM": {"pbp1a_T556S"}}, "g2": {"MACROLIDE": {"rrl_A2143G"}}}
    assert [(r.determinant, r.drug_class, r.carriers, r.reason) for r in rows] == [
        ("pbp1a_S543R", "BETA-LACTAM", 2, "lineage marker"),
        ("absent", "", 0, "never seen"),
    ]
