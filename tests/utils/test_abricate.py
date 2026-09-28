from pathlib import Path

from modules.utils.abricate import (
    AbricateScreenConfig,
    execute_abricate_screen,
    plan_abricate_screen,
)


def test_plan_builds_abricate_command_for_any_database(tmp_path: Path):
    config = AbricateScreenConfig(output_root=tmp_path / "out", database="vfdb")
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command == ("abricate", "--db", "vfdb", str(tmp_path / "G001.fna"))
    assert plan.output_file == tmp_path / "out" / "G001.vfdb.tsv"


def test_plan_includes_thresholds_and_conda_env(tmp_path: Path):
    config = AbricateScreenConfig(
        output_root=tmp_path / "out",
        database="card",
        conda_env="genomepipe_tools",
        min_coverage=80.0,
        min_identity=90.0,
    )
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")
    assert "--mincov" in plan.command
    assert "--minid" in plan.command


def test_execute_abricate_screen_saves_stdout_to_file(tmp_path: Path):
    config = AbricateScreenConfig(output_root=tmp_path / "out", database="vfdb")
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    source = tmp_path / "fake_output.tsv"
    source.write_text("GENE\nvfdbGene1\n", encoding="utf-8")

    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        input_fasta=plan.input_fasta,
        output_file=plan.output_file,
        command=("cat", str(source)),
    )

    result = execute_abricate_screen(fake_plan)

    assert result.executed is True
    assert result.returncode == 0
    assert "vfdbGene1" in plan.output_file.read_text(encoding="utf-8")
