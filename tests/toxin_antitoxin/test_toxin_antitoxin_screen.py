from pathlib import Path

from modules.toxin_antitoxin.screen import (
    TAScreenConfig,
    execute_ta_screen,
    plan_ta_screen,
)


def test_plan_ta_screen_builds_blastn_command(tmp_path: Path):
    config = TAScreenConfig(output_root=tmp_path / "ta", blast_db=tmp_path / "db" / "tadb_reference")
    plan = plan_ta_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command[0] == "blastn"
    assert "-query" in plan.command
    assert str(tmp_path / "G001.fna") in plan.command
    assert "-perc_identity" in plan.command
    assert plan.output_file == tmp_path / "ta" / "G001.tadb.tsv"


def test_plan_ta_screen_wraps_conda_env(tmp_path: Path):
    config = TAScreenConfig(
        output_root=tmp_path / "ta", blast_db=tmp_path / "db", conda_env="genomepipe_tools"
    )
    plan = plan_ta_screen("G001", tmp_path / "G001.fna", config)
    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")


def test_execute_ta_screen_runs_command(tmp_path: Path):
    config = TAScreenConfig(output_root=tmp_path / "ta", blast_db=tmp_path / "db")
    plan = plan_ta_screen("G001", tmp_path / "G001.fna", config)
    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        input_fasta=plan.input_fasta,
        output_file=plan.output_file,
        command=("true",),
    )

    result = execute_ta_screen(fake_plan)
    assert result.executed is True
    assert result.returncode == 0
