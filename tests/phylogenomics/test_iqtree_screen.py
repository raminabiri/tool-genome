from pathlib import Path

from modules.phylogenomics.iqtree_screen import (
    IQTreeConfig,
    execute_iqtree,
    parse_best_fit_model,
    plan_iqtree,
)

# Real IQ-TREE output, captured from an actual run on a real core-genome
# alignment built by snippy-core from 4 real H. pylori genomes -- not
# hand-typed.
REAL_IQTREE_REPORT_EXCERPT = (
    "IQ-TREE 3.1.3 built Jul 26 2026\n\n"
    "Input data: 4 sequences with 105891 nucleotide sites\n\n"
    "ModelFinder\n-----------\n\n"
    "Best-fit model according to BIC: TVM+ASC\n\n"
    "List of models sorted by BIC scores: \n"
)

REAL_TREEFILE = (
    "(GCA_000008785.1_ASM878v1_genomic:0.2705426792,"
    "(GCA_000011725.1_ASM1172v1_genomic:0.2017379658,"
    "GCA_000013245.1_ASM1324v1_genomic:0.1182172035)96:0.0315573246,"
    "Reference:0.1068591493);"
)


def test_plan_iqtree_builds_command(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", threads=2, bootstrap_replicates=1000, seed=42)
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert "-s" in plan.command and str(tmp_path / "core.aln") in plan.command
    assert "-B" in plan.command and "1000" in plan.command
    assert "--seed" in plan.command and "42" in plan.command
    assert plan.output_dir == tmp_path / "tree"


def test_plan_iqtree_without_bootstrap(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", bootstrap_replicates=None)
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert "-B" not in plan.command


def test_plan_iqtree_adds_memory_limit(tmp_path: Path):
    plan = plan_iqtree(tmp_path / "core.aln", IQTreeConfig(output_root=tmp_path / "tree", memory_limit="24G"))

    index = plan.command.index("-mem")
    assert plan.command[index + 1] == "24G"


def test_plan_iqtree_adds_fixed_model(tmp_path: Path):
    plan = plan_iqtree(tmp_path / "core.aln", IQTreeConfig(output_root=tmp_path / "tree", model="GTR+G4"))

    index = plan.command.index("-m")
    assert plan.command[index + 1] == "GTR+G4"


def test_parse_best_fit_model_falls_back_to_fixed_model(tmp_path: Path):
    report = tmp_path / "tree.iqtree"
    report.write_text("SUBSTITUTION PROCESS\n\nModel of substitution: GTR+G4\n", encoding="utf-8")

    assert parse_best_fit_model(report) == "GTR+G4"


def test_plan_iqtree_omits_memory_limit_by_default(tmp_path: Path):
    plan = plan_iqtree(tmp_path / "core.aln", IQTreeConfig(output_root=tmp_path / "tree"))

    assert "-mem" not in plan.command


def test_plan_iqtree_adds_fconst_for_snp_only_alignment(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", constant_site_pattern="123,456,456,123")
    plan = plan_iqtree(tmp_path / "core.snp_sites.aln", config)

    assert "-fconst" in plan.command
    index = plan.command.index("-fconst")
    assert plan.command[index + 1] == "123,456,456,123"


def test_plan_iqtree_omits_fconst_by_default(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree")
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert "-fconst" not in plan.command


def test_plan_iqtree_wraps_conda_env(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", conda_env="iqtree_env")
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "iqtree_env", "--no-capture-output")


def test_execute_iqtree_runs_command(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree")
    plan = plan_iqtree(tmp_path / "core.aln", config)
    fake_plan = plan.__class__(
        alignment=plan.alignment, output_dir=plan.output_dir, prefix=plan.prefix, command=("true",),
    )

    result = execute_iqtree(fake_plan)

    assert result.executed is True
    assert result.returncode == 0


def _fake_iqtree_plan(tmp_path: Path, script: str):
    import os

    alignment = tmp_path / "core.aln"
    alignment.write_text(">a\nACGT\n")
    os.utime(alignment, (1000, 1000))
    tool = tmp_path / "fake_iqtree.sh"
    # Records its own arguments, then behaves as `script` says.
    tool.write_text("#!/bin/sh\necho \"$@\" > args.txt\n" + script)
    tool.chmod(0o755)
    plan = plan_iqtree(alignment, IQTreeConfig(output_root=tmp_path / "tree"))
    command = (str(tool),) + plan.command[1:]
    return plan.__class__(alignment=alignment, output_dir=plan.output_dir, prefix=plan.prefix, command=command)


def test_execute_iqtree_resumes_from_newer_checkpoint(tmp_path: Path):
    plan = _fake_iqtree_plan(tmp_path, "exit 0\n")
    plan.output_dir.mkdir(parents=True)
    (plan.output_dir / f"{plan.prefix}.ckp.gz").write_text("x")

    assert execute_iqtree(plan).returncode == 0
    assert "-redo" not in (plan.output_dir / "args.txt").read_text().split()


def test_execute_iqtree_resumes_with_the_checkpoints_own_arguments(tmp_path: Path):
    """A changed command line (here a newer -bcor default) makes IQ-TREE drop
    the checkpoint's search and bootstrap state, so a resume must rerun the
    logged command, not the newly planned one."""
    plan = _fake_iqtree_plan(tmp_path, "exit 0\n")
    # The fake tool stands in for a wrapper (like `conda run`) before "iqtree".
    plan = plan.__class__(
        alignment=plan.alignment, output_dir=plan.output_dir, prefix=plan.prefix,
        command=(plan.command[0], "iqtree", *plan.command[1:], "-bcor", "0.95"),
    )
    plan.output_dir.mkdir(parents=True)
    (plan.output_dir / f"{plan.prefix}.ckp.gz").write_text("x")
    (plan.output_dir / f"{plan.prefix}.log").write_text(
        "Command: iqtree -s old.aln --prefix tree -T 4 -B 1000\nIteration 10\n"
    )

    execute_iqtree(plan)
    assert (plan.output_dir / "args.txt").read_text().split() == [
        "iqtree", "-s", "old.aln", "--prefix", "tree", "-T", "4", "-B", "1000",
    ]


def test_execute_iqtree_redoes_when_alignment_is_newer(tmp_path: Path):
    import os

    plan = _fake_iqtree_plan(tmp_path, "exit 0\n")
    plan.output_dir.mkdir(parents=True)
    checkpoint = plan.output_dir / f"{plan.prefix}.ckp.gz"
    checkpoint.write_text("x")
    os.utime(checkpoint, (500, 500))

    execute_iqtree(plan)
    assert "-redo" in (plan.output_dir / "args.txt").read_text().split()


def test_execute_iqtree_reuses_finished_run(tmp_path: Path):
    plan = _fake_iqtree_plan(
        tmp_path,
        'echo "Checkpoint (x.ckp.gz) indicates that a previous run successfully finished"\nexit 2\n',
    )
    plan.output_dir.mkdir(parents=True)
    (plan.output_dir / f"{plan.prefix}.ckp.gz").write_text("x")
    (plan.output_dir / f"{plan.prefix}.treefile").write_text("(a,b);")

    assert execute_iqtree(plan).returncode == 0


def test_parse_best_fit_model_real_report(tmp_path: Path):
    report = tmp_path / "tree.iqtree"
    report.write_text(REAL_IQTREE_REPORT_EXCERPT, encoding="utf-8")

    model = parse_best_fit_model(report)

    assert model == "TVM+ASC"


def test_parse_best_fit_model_missing_file_returns_none():
    assert parse_best_fit_model(None) is None


def test_plan_iqtree_adds_bootstrap_convergence_and_iteration_cap(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", bootstrap_convergence=0.95, max_iterations=510)
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert plan.command[plan.command.index("-bcor") + 1] == "0.95"
    assert plan.command[plan.command.index("-nm") + 1] == "510"


def test_plan_iqtree_omits_bcor_without_bootstrap(tmp_path: Path):
    config = IQTreeConfig(output_root=tmp_path / "tree", bootstrap_replicates=None, bootstrap_convergence=0.95)
    plan = plan_iqtree(tmp_path / "core.aln", config)

    assert "-bcor" not in plan.command and "-nm" not in plan.command
