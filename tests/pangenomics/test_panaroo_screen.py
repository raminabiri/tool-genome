from pathlib import Path

from modules.pangenomics.panaroo_screen import PanarooConfig, execute_panaroo, plan_panaroo


def test_plan_panaroo_builds_command(tmp_path: Path):
    gffs = (tmp_path / "g1.gff3", tmp_path / "g2.gff3")
    config = PanarooConfig(output_root=tmp_path / "pan", clean_mode="strict", threads=4)

    plan = plan_panaroo(gffs, config)

    assert plan.command[0] == "panaroo"
    assert "-i" in plan.command
    assert str(gffs[0]) in plan.command
    assert str(gffs[1]) in plan.command
    assert "--clean-mode" in plan.command and "strict" in plan.command
    assert "-t" in plan.command and "4" in plan.command
    assert plan.output_dir == tmp_path / "pan"


def test_plan_panaroo_wraps_conda_env(tmp_path: Path):
    config = PanarooConfig(output_root=tmp_path / "pan", conda_env="panaroo_env")
    plan = plan_panaroo((tmp_path / "g1.gff3",), config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "panaroo_env", "--no-capture-output")


def test_execute_panaroo_runs_command(tmp_path: Path):
    config = PanarooConfig(output_root=tmp_path / "pan")
    plan = plan_panaroo((tmp_path / "g1.gff3",), config)
    fake_plan = plan.__class__(gff_paths=plan.gff_paths, output_dir=plan.output_dir, command=("true",))

    result = execute_panaroo(fake_plan)

    assert result.executed is True
    assert result.returncode == 0
