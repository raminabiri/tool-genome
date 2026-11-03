from pathlib import Path

from modules.amr.point_mutations import CatalogEntry, MutationCatalog
from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick
from modules.gwas import annotate_hits as ann


def _catalog(reference: Path | None = None) -> MutationCatalog:
    entries = (
        CatalogEntry("gyrA", "cds", "substitution", 87, None, "N", ("K", "I"), "", "levofloxacin",
                     "QUINOLONE", "established"),
        CatalogEntry("rrl", "rna", "substitution", 2059, None, "A", ("G",), "A2143G", "clarithromycin",
                     "MACROLIDE", "established"),
        CatalogEntry("frxA", "cds", "loss_of_function", None, None, "", (), "", "metronidazole",
                     "NITROIMIDAZOLE", "candidate"),
    )
    return MutationCatalog("Test organism", entries, {}, reference or Path("reference_genes.fna"))


def test_catalog_site_ranges_turns_a_codon_into_its_three_nucleotides():
    ranges = ann.catalog_site_ranges(_catalog())
    assert ranges["gyrA"] == [(259, 261, "N87")]
    assert ranges["rrl"] == [(2059, 2059, "A2143G")]
    # A loss-of-function entry is not a point on the gene.
    assert "frxA" not in ranges


def test_known_site_for_matches_only_an_overlapping_hit():
    ranges = ann.catalog_site_ranges(_catalog())
    assert ann.known_site_for("gyrA", 240, 270, ranges) == "gyrA N87"
    assert ann.known_site_for("gyrA", 262, 300, ranges) == ""
    assert ann.known_site_for("rrl", 2030, 2065, ranges) == "rrl A2143G"
    assert ann.known_site_for("unknown", 1, 100, ranges) == ""


def test_parse_best_hits_keeps_the_first_alignment_per_query():
    output = ("h0\tg1__L1 DNA gyrase subunit A\t270\t240\t99.1\n"
              "h0\tg2__L2 DNA gyrase subunit A\t240\t270\t97.0\n"
              "h1\tg1__L3 hypothetical protein\t5\t40\t100.0\n"
              "malformed line\n")
    best = ann.parse_best_hits(output)
    assert best["h0"] == ("g1__L1 DNA gyrase subunit A", 240, 270, 99.1)
    assert best["h1"][1:3] == (5, 40)
    assert len(best) == 2


def test_cds_sample_spreads_over_the_annotated_genomes(tmp_path):
    root = tmp_path / "annotation"
    for index in range(10):
        d = root / f"g{index:02d}"
        d.mkdir(parents=True)
        (d / f"genome_g{index:02d}.ffn").write_text(">l1 product\nACGT\n")
    sampled = ann.cds_sample(root, genomes=3)
    assert [p.parent.name for p in sampled] == ["g00", "g03", "g06"]
    assert ann.cds_sample(tmp_path / "missing", genomes=3) == []


def test_write_cds_fasta_prefixes_every_header_with_its_genome(tmp_path):
    d = tmp_path / "annotation" / "g1"
    d.mkdir(parents=True)
    (d / "genome_g1.ffn").write_text(">L1 gyrase\nACGT\n>L2 hypothetical protein\nTTTT\n")
    target = tmp_path / "cds.fna"
    assert ann.write_cds_fasta([d / "genome_g1.ffn"], target) == 2
    assert target.read_text().splitlines()[0] == ">g1__L1 gyrase"


def _hit(phenotype, unitig, p, beta, product="", site=""):
    return ann.AnnotatedHit(phenotype, unitig, "0.1", p, beta, product, "1-30", site, "")


def test_select_top_hits_keeps_the_best_positive_hit_per_gene():
    hits = [
        _hit("QUINOLONE", "AAA", "1e-50", "0.8", "DNA gyrase subunit A", "gyrA N87"),
        _hit("QUINOLONE", "CCC", "1e-70", "0.9", "DNA gyrase subunit A", "gyrA N87"),
        # Same site, wild-type side: same information, opposite sign.
        _hit("QUINOLONE", "GGG", "1e-90", "-0.9", "DNA gyrase subunit A", "gyrA N87"),
        _hit("QUINOLONE", "TTT", "1e-12", "0.5", "Hop family adhesin BabA"),
        _hit("MACROLIDE", "ACA", "1e-30", "0.9", "23S ribosomal RNA", "rrl A2143G"),
        _hit("MACROLIDE", "AGA", "1e-20", "0.4"),  # no gene at all
    ]
    selected = ann.select_top_hits(hits)
    assert [hit.unitig for hit in selected.values()] == ["CCC", "ACA", "TTT"]
    assert list(selected) == ["QUINOLONE|gyrA N87", "MACROLIDE|rrl A2143G", "QUINOLONE|Hop family adhesin BabA"]
    assert len(ann.select_top_hits(hits, limit=1)) == 1


def test_select_top_hits_tests_one_pattern_once_even_under_two_gene_names():
    # The same unitig pattern reached by two product names for one gene
    # (an annotation inconsistency) plus the catalogue's own name.
    hits = [
        _hit("BETA-LACTAM", "AAA", "1e-77", "0.9", "peptidoglycan glycosyltransferase"),
        _hit("BETA-LACTAM", "AAA", "1e-77", "0.9", "transglycosylase domain-containing protein"),
        _hit("MACROLIDE", "CCC", "1e-99", "0.9", "23S ribosomal RNA", "rrl A2143G"),
        _hit("MACROLIDE", "GGG", "1e-99", "0.9", "23S ribosomal RNA"),
    ]
    selected = ann.select_top_hits(hits)
    assert len(selected) == 2
    # Of the two macrolide hits with the same pattern, the catalogue-named one.
    assert selected["MACROLIDE|rrl A2143G"].unitig == "CCC"


def test_unitig_members_reads_only_the_wanted_unitigs(tmp_path):
    calls = tmp_path / "unitigs.pyseer"
    calls.write_text("AAA | g0:1 g1:1\nCCC | g2:1\nGGG | g0:1 g3:1\n")
    members = ann.unitig_members(calls, {"AAA", "GGG"})
    assert members == {"AAA": {"g0", "g1"}, "GGG": {"g0", "g3"}}
    assert ann.unitig_members(calls, set()) == {}
    assert ann.unitig_members(tmp_path / "missing", {"AAA"}) == {}


def test_lineage_rows_separate_a_convergent_hit_from_a_single_clade():
    names = [f"g{i}" for i in range(16)]
    level = [f"{n}:1" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):1" for i in range(0, len(level), 2)]
    tree = midpoint_root(parse_newick(level[0].rsplit(":", 1)[0] + ";"))
    selected = {
        "QUINOLONE|spread": _hit("QUINOLONE", "AAA", "1e-50", "0.8", "gyrase", "gyrA N87"),
        "QUINOLONE|clade": _hit("QUINOLONE", "CCC", "1e-40", "0.8", "adhesin"),
    }
    members = {
        # One carrier per distant tip: every carriage is its own origin.
        "AAA": {"g0", "g2", "g4", "g6", "g8", "g10"},
        # One block of neighbours: a single origin.
        "CCC": {"g0", "g1", "g2", "g3", "g4", "g5"},
    }
    rows = {row.label: row for row in ann.lineage_rows(tree, selected, members, {}, permutations=50)}
    assert rows["spread"].gains > rows["clade"].gains
    assert rows["spread"].verdict == "repeated emergence"
    assert rows["clade"].verdict == "clonal spread" and rows["clade"].gains == 1
    assert rows["clade"].largest_clade == 6


def test_run_hit_analysis_writes_both_tables(tmp_path, monkeypatch):
    out = tmp_path / "output" / "gwas"
    out.mkdir(parents=True)
    (out / "significant_hits.tsv").write_text(
        "phenotype\tgene\taf\tlrt_pvalue\tbeta\tannotation\n"
        "QUINOLONE\tAAACCCGGG\t0.05\t1e-50\t0.8\t\n"
        "QUINOLONE\tTTTGGGAAA\t0.90\t1e-40\t-0.8\t\n")
    (out / "unitigs.pyseer").write_text(
        "AAACCCGGG | " + " ".join(f"g{i}:1" for i in (0, 2, 4, 6, 8, 10)) + "\n")
    (tmp_path / "output" / "phylogeny").mkdir()
    names = [f"g{i}" for i in range(16)]
    level = [f"{n}:1" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):1" for i in range(0, len(level), 2)]
    (tmp_path / "output" / "phylogeny" / "tree.treefile").write_text(level[0].rsplit(":", 1)[0] + ";")

    def fake_run(command, **kwargs):
        class Done:
            returncode = 0
            stderr = ""
            stdout = ""
        if command[0] == "blastn":
            Done.stdout = ("h0\tg1__L1 DNA gyrase subunit A\t240\t270\t99.0\n"
                           if "cds" in command[command.index("-db") + 1]
                           else "h0\tgyrA gyrA:1:1:2:+\t240\t270\t99.0\n")
        return Done
    monkeypatch.setattr(ann.subprocess, "run", fake_run)

    annotated = tmp_path / "output" / "annotation" / "g1"
    annotated.mkdir(parents=True)
    (annotated / "genome_g1.ffn").write_text(">L1 DNA gyrase subunit A\nACGT\n")
    reference = tmp_path / "reference_genes.fna"
    reference.write_text(">gyrA gyrA:1:1:2:+\nACGT\n")
    summary = ann.run_hit_analysis(tmp_path, _catalog(reference), conda_env=None, permutations=50)
    assert (summary.hits, summary.known_site_hits, summary.lineage_tested) == (2, 1, 1)
    annotated = (out / "hits_annotated.tsv").read_text()
    assert "DNA gyrase subunit A" in annotated and "gyrA N87" in annotated
    lineage = (out / "top_hits_lineage_test.tsv").read_text()
    assert "repeated emergence" in lineage and "gyrA N87" in lineage
