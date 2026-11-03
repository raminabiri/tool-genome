from pathlib import Path

import numpy as np

import modules.gwas.pyseer_screen as gwas
from modules.epidemiology.resistance_emergence import parse_newick


def test_similarity_is_root_to_mrca_distance():
    # Rooted: ((A:1,B:2):3,C:4) -> A,B share 3; A,C share 0; diag = root-to-tip.
    names, matrix = gwas.similarity_matrix(parse_newick("((A:1,B:2):3,C:4);"))
    assert names == ["A", "B", "C"]
    assert np.allclose(matrix, [[4, 3, 0], [3, 5, 0], [0, 0, 4]])


def test_rename_rtab_strips_panaroo_prefix_and_keeps_tree_samples(tmp_path: Path):
    source = tmp_path / "in.Rtab"
    source.write_text("Gene\tgenome_A\tgenome_B\tgenome_X\ng1\t1\t0\t1\n")
    kept = gwas.rename_rtab(source, tmp_path / "out.Rtab", {"A", "B"})
    assert kept == ["A", "B"]
    assert (tmp_path / "out.Rtab").read_text() == "Gene\tA\tB\ng1\t1\t0\n"


def test_bonferroni_counts_unique_patterns(tmp_path: Path):
    patterns = tmp_path / "p.txt"
    patterns.write_text("aa\nbb\naa\ncc\n")
    assert gwas.bonferroni_threshold(patterns) == (3, 0.05 / 3)


def test_run_reports_hits_below_threshold(tmp_path: Path, monkeypatch):
    names = [f"g{i}" for i in range(8)]
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    (out / "phylogeny" / "tree.treefile").write_text(
        "(((g0:1,g1:1):1,(g2:1,g3:1):1):1,((g4:1,g5:1):1,(g6:1,g7:1):1):1);")
    (out / "pangenomics").mkdir()
    (out / "pangenomics" / "gene_presence_absence.Rtab").write_text(
        "Gene\t" + "\t".join(f"genome_{n}" for n in names) + "\ngeneX\t1\t1\t1\t1\t0\t0\t0\t0\n")
    (out / "pangenomics" / "gene_presence_absence.csv").write_text("Gene,Non-unique Gene name,Annotation\ngeneX,,efflux pump\n")
    (out / "amr").mkdir()
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\n"
        + "".join(f"{n}\trrl_A2143G\tresistant\tMACROLIDE\testablished\n" for n in names[:4]))
    fake = tmp_path / "fake_pyseer.sh"
    fake.write_text('#!/bin/sh\nfor a; do case "$prev" in --output-patterns) echo p1 > "$a";; esac; prev=$a; done\n'
                    'printf "variant\\taf\\tfilter-pvalue\\tlrt-pvalue\\tbeta\\ngeneX\\t0.5\\t1e-5\\t1e-6\\t2.1\\n"\n')
    fake.chmod(0o755)
    # args: phenotypes, column, rtab, similarity, patterns, cpus, conda_env
    monkeypatch.setattr(gwas, "pyseer_command", lambda *args, **kw: [str(fake), "--output-patterns", str(args[4])])

    summary = gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=2, variants="genes")
    assert summary.hits == 1
    hits = (out / "gwas" / "significant_hits.tsv").read_text()
    assert "MACROLIDE\tgeneX" in hits and "efflux pump" in hits
    assert (out / "gwas" / "similarity.tsv").read_text().startswith("\tg0\tg1")


def test_rename_unitigs_reduces_sample_paths_to_genome_ids(tmp_path: Path):
    source = tmp_path / "raw.pyseer"
    source.write_text("ACGT | /x/y/g1.fna:1 g2.fasta:1\nTTGA | g3:1\n")
    gwas.rename_unitigs(source, tmp_path / "out.pyseer")
    assert (tmp_path / "out.pyseer").read_text() == "ACGT | g1:1 g2:1\nTTGA | g3:1\n"


def test_unitig_mode_calls_assemblies_of_tree_genomes_and_passes_kmers(tmp_path: Path, monkeypatch):
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    (out / "phylogeny" / "tree.treefile").write_text("((g0:1,g1:1):1,(g2:1,g3:1):1);")
    (out / "standardized").mkdir()
    for n in ("g0", "g1", "g2"):  # g3 has no assembly -> left out
        (out / "standardized" / f"{n}.fna").write_text(">c\nACGT\n")
    (out / "amr").mkdir()
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\ng0\trrl_A2143G\tresistant\tMACROLIDE\testablished\n")

    def fake_caller(refs, prefix, cpus, env):
        listed = refs.read_text().split()
        assert [Path(p).name for p in listed] == ["g0.fna", "g1.fna", "g2.fna"]
        line = "ACGT | " + " ".join(f"{p}:1" for p in listed[:2])
        return ["sh", "-c", f"echo '{line}' > {prefix}.pyseer"]
    monkeypatch.setattr(gwas, "unitig_caller_command", fake_caller)
    seen = {}

    def fake_pyseer(*args, **kw):
        seen.update(variants=args[2], kmers=kw.get("kmers"))
        return ["true"]
    real_command = gwas.pyseer_command
    assert "--kmers" in real_command(Path("p"), "c", Path("u"), Path("s"), Path("x"), 1, None, kmers=True)
    monkeypatch.setattr(gwas, "pyseer_command", fake_pyseer)

    gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=1)
    assert (out / "gwas" / "unitigs.pyseer").read_text() == "ACGT | g0:1 g1:1\n"
    assert seen == {"variants": out / "gwas" / "unitigs.pyseer", "kmers": True}


def test_finished_class_is_not_rerun_but_still_summarised(tmp_path: Path, monkeypatch):
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    (out / "phylogeny" / "tree.treefile").write_text("((g0:1,g1:1):1,(g2:1,g3:1):1);")
    (out / "standardized").mkdir()
    for n in ("g0", "g1", "g2", "g3"):
        (out / "standardized" / f"{n}.fna").write_text(">c\nACGT\n")
    (out / "amr").mkdir()
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\n"
        + "".join(f"{n}\trrl_A2143G\tresistant\tMACROLIDE\testablished\n" for n in ("g0", "g1")))
    gwas_dir = out / "gwas"
    gwas_dir.mkdir()
    (gwas_dir / "unitigs.pyseer").write_text("ACGT | g0:1 g1:1\n")
    (gwas_dir / "MACROLIDE.patterns.txt").write_text("p1\n")
    (gwas_dir / "MACROLIDE.pyseer.tsv").write_text(
        "variant\taf\tfilter-pvalue\tlrt-pvalue\tbeta\nACGT\t0.5\t1e-5\t1e-6\t2.1\n")
    resistance = {"g0": {"MACROLIDE": {"rrl_A2143G"}}, "g1": {"MACROLIDE": {"rrl_A2143G"}}}
    fingerprint = gwas.phenotype_fingerprint(["g0", "g1", "g2", "g3"], resistance, "MACROLIDE")
    (gwas_dir / f"MACROLIDE{gwas.CLASS_DONE}").write_text(fingerprint)

    def refuse(*args, **kwargs):
        raise AssertionError("pyseer must not rerun a finished class")
    monkeypatch.setattr(gwas, "pyseer_command", refuse)

    lines = []
    summary = gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=2, log=lines.append)
    assert summary.hits == 1
    assert "MACROLIDE\tACGT" in (gwas_dir / "significant_hits.tsv").read_text()
    assert lines == ["GWAS: 1/1 MACROLIDE already done, reusing"]

    # A marker from before fingerprints existed is still honoured, but the
    # log says it could not be verified.
    (gwas_dir / f"MACROLIDE{gwas.CLASS_DONE}").write_text("")
    lines = []
    gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=2, log=lines.append)
    assert lines == ["GWAS: 1/1 MACROLIDE already done, reusing "
                     "(marker predates phenotype fingerprints -- not verified)"]


def test_a_changed_phenotype_invalidates_the_finished_marker(tmp_path: Path, monkeypatch):
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    (out / "phylogeny" / "tree.treefile").write_text("((g0:1,g1:1):1,(g2:1,g3:1):1);")
    (out / "standardized").mkdir()
    for n in ("g0", "g1", "g2", "g3"):
        (out / "standardized" / f"{n}.fna").write_text(">c\nACGT\n")
    (out / "amr").mkdir()
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\n"
        + "".join(f"{n}\trrl_A2143G\tresistant\tMACROLIDE\testablished\n" for n in ("g0", "g1"))
        + "".join(f"{n}\trrl_A2142G\tresistant\tMACROLIDE\testablished\n" for n in ("g2",)))
    gwas_dir = out / "gwas"
    gwas_dir.mkdir()
    (gwas_dir / "unitigs.pyseer").write_text("ACGT | g0:1 g1:1\n")
    (gwas_dir / "MACROLIDE.patterns.txt").write_text("p1\n")
    (gwas_dir / "MACROLIDE.pyseer.tsv").write_text(
        "variant\taf\tfilter-pvalue\tlrt-pvalue\tbeta\nACGT\t0.5\t1e-5\t1e-6\t2.1\n")
    # Marker from a run where only g0/g1 were cases; g2 is a case now.
    stale = gwas.phenotype_fingerprint(
        ["g0", "g1", "g2", "g3"],
        {"g0": {"MACROLIDE": {"rrl_A2143G"}}, "g1": {"MACROLIDE": {"rrl_A2143G"}}}, "MACROLIDE")
    (gwas_dir / f"MACROLIDE{gwas.CLASS_DONE}").write_text(stale)
    monkeypatch.setattr(gwas, "pyseer_command", lambda *a, **k: ["true"])

    lines = []
    gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=1, log=lines.append)
    assert lines[0] == "GWAS: 1/1 MACROLIDE phenotype changed since it was run -- redoing"
    assert (gwas_dir / f"MACROLIDE{gwas.CLASS_DONE}").read_text() != stale


def test_excluded_determinants_are_dropped_from_every_phenotype(tmp_path: Path, monkeypatch):
    out = tmp_path / "output"
    (out / "phylogeny").mkdir(parents=True)
    (out / "phylogeny" / "tree.treefile").write_text("((g0:1,g1:1):1,(g2:1,g3:1):1);")
    (out / "standardized").mkdir()
    for n in ("g0", "g1", "g2", "g3"):
        (out / "standardized" / f"{n}.fna").write_text(">c\nACGT\n")
    (out / "amr").mkdir()
    (out / "amr" / "amr_hits.tsv").write_text("genome_id\tmethod\telement_type\tdrug_class\tgene_symbol\n")
    (out / "amr" / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tstatus\tdrug_class\tevidence\n"
        + "".join(f"{n}\tpbp1a_S543R\tresistant\tBETA-LACTAM\testablished\n" for n in ("g0", "g1", "g2"))
        + "g3\trrl_A2143G\tresistant\tMACROLIDE\testablished\n")
    (out / "gwas").mkdir()
    (out / "gwas" / "unitigs.pyseer").write_text("ACGT | g0:1 g1:1\n")
    (tmp_path / "input").mkdir()
    (tmp_path / "input" / "excluded_determinants.tsv").write_text(
        "determinant\treason\npbp1a_S543R\tlineage polymorphism\n")
    monkeypatch.setattr(gwas, "pyseer_command", lambda *a, **k: ["true"])

    lines = []
    gwas.run_pyseer_gwas(tmp_path, conda_env=None, min_cases=1, log=lines.append)
    header = (out / "gwas" / "phenotypes.tsv").read_text().splitlines()[0]
    assert "BETA-LACTAM" not in header and "MACROLIDE" in header
    assert lines[0] == "GWAS: excluded from every phenotype: pbp1a_S543R"
