from pathlib import Path

from modules.genome_comparison.snp_sites import (
    SnpSitesConfig,
    execute_snp_sites,
    parse_constant_sites,
    plan_snp_sites,
)

# Real snp-sites 2.5.1 output, captured from an actual run on this
# machine against a tiny 3-sequence alignment (`snp-sites -c -o out.aln
# in.aln` and `snp-sites -c -C -o out.txt in.aln`) -- not hand-typed.
REAL_CONSTANT_SITES_LINE = "3,2,2,1\n"


def test_plan_snp_sites_builds_both_commands(tmp_path: Path):
    config = SnpSitesConfig(output_root=tmp_path / "core")
    plan = plan_snp_sites(tmp_path / "core.aln", config)

    assert plan.snp_command[:2] == ("snp-sites", "-c")
    assert "-o" in plan.snp_command
    assert str(plan.snp_alignment_file) in plan.snp_command
    assert str(tmp_path / "core.aln") in plan.snp_command

    assert plan.constant_sites_command[:2] == ("snp-sites", "-c")
    assert "-C" in plan.constant_sites_command
    assert str(plan.constant_sites_file) in plan.constant_sites_command

    assert plan.snp_alignment_file == tmp_path / "core" / "core.snp_sites.aln"
    assert plan.constant_sites_file == tmp_path / "core" / "core.constant_sites.txt"


def test_plan_snp_sites_wraps_conda_env(tmp_path: Path):
    config = SnpSitesConfig(output_root=tmp_path / "core", conda_env="snippy_env")
    plan = plan_snp_sites(tmp_path / "core.aln", config)

    assert plan.snp_command[0].endswith("conda")
    assert plan.snp_command[1:5] == ("run", "-n", "snippy_env", "--no-capture-output")
    assert plan.constant_sites_command[0].endswith("conda")
    assert plan.constant_sites_command[1:5] == ("run", "-n", "snippy_env", "--no-capture-output")


def test_execute_snp_sites_runs_both_commands(tmp_path: Path):
    config = SnpSitesConfig(output_root=tmp_path / "core")
    plan = plan_snp_sites(tmp_path / "core.aln", config)
    fake_plan = plan.__class__(
        alignment=plan.alignment,
        snp_alignment_file=plan.snp_alignment_file,
        constant_sites_file=plan.constant_sites_file,
        snp_command=("true",),
        constant_sites_command=("true",),
    )

    result = execute_snp_sites(fake_plan)

    assert result.executed is True
    assert result.snp_returncode == 0
    assert result.constant_sites_returncode == 0


def test_parse_constant_sites_real_format(tmp_path: Path):
    path = tmp_path / "core.constant_sites.txt"
    path.write_text(REAL_CONSTANT_SITES_LINE, encoding="utf-8")

    pattern = parse_constant_sites(path)

    assert pattern == "3,2,2,1"


def test_parse_constant_sites_missing_file_returns_none(tmp_path: Path):
    assert parse_constant_sites(tmp_path / "does_not_exist.txt") is None
