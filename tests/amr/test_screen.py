from pathlib import Path

from modules.amr.screen import AMRScreenConfig, execute_amr_screen, plan_amr_screen


def test_plan_builds_basic_amrfinder_command(tmp_path: Path):
    config = AMRScreenConfig(output_root=tmp_path / "amr")
    plan = plan_amr_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command[0] == "amrfinder"
    assert "--plus" in plan.command
    assert "-n" in plan.command
    assert str(tmp_path / "G001.fna") in plan.command
    assert plan.output_file == tmp_path / "amr" / "G001.tsv"
    assert "--organism" not in plan.command


def test_plan_includes_organism_and_database_only_when_configured(tmp_path: Path):
    config = AMRScreenConfig(
        output_root=tmp_path / "amr",
        organism="Escherichia",
        database=tmp_path / "amr_db",
        conda_env="genomepipe_tools",
    )
    plan = plan_amr_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")
    assert "--organism" in plan.command
    assert "Escherichia" in plan.command
    assert "--database" in plan.command
    assert str(tmp_path / "amr_db") in plan.command


def test_execute_amr_screen_runs_command(tmp_path: Path):
    config = AMRScreenConfig(output_root=tmp_path / "amr")
    plan = plan_amr_screen("G001", tmp_path / "G001.fna", config)
    # replace with a harmless command for the test
    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        input_fasta=plan.input_fasta,
        output_file=plan.output_file,
        command=("true",),
    )

    result = execute_amr_screen(fake_plan)

    assert result.executed is True
    assert result.returncode == 0
