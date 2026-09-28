from pathlib import Path

from modules.virulence.pathogenicity_islands import (
    IslandPathConfig,
    execute_islandpath,
    parse_islandpath_output,
    plan_islandpath,
    write_pathogenicity_islands,
)


def test_plan_islandpath_builds_command(tmp_path: Path):
    config = IslandPathConfig(output_root=tmp_path / "islands")
    plan = plan_islandpath("G001", tmp_path / "G001.gbff", config)

    assert plan.command == ("islandpath", str(tmp_path / "G001.gbff"), str(plan.output_file))
    assert plan.output_file == tmp_path / "islands" / "G001.islands.txt"


def test_plan_islandpath_wraps_conda_env(tmp_path: Path):
    config = IslandPathConfig(output_root=tmp_path / "islands", conda_env="islandpath_env")
    plan = plan_islandpath("G001", tmp_path / "G001.gbff", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "islandpath_env", "--no-capture-output")


def test_execute_islandpath_runs_command(tmp_path: Path):
    config = IslandPathConfig(output_root=tmp_path / "islands")
    plan = plan_islandpath("G001", tmp_path / "G001.gbff", config)
    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        genbank_file=plan.genbank_file,
        output_file=plan.output_file,
        command=("true",),
    )

    result = execute_islandpath(fake_plan)

    assert result.executed is True
    assert result.returncode == 0


def test_parse_islandpath_output(tmp_path: Path):
    output_file = tmp_path / "G001.islands.txt"
    output_file.write_text(
        "contig1\t1000\t5000\nGI_2\t8000\t9500\n",
        encoding="utf-8",
    )

    islands = parse_islandpath_output("G001", output_file)

    assert len(islands) == 2
    first = islands[0]
    assert first.genome_id == "G001"
    assert first.start == 1000 and first.end == 5000
    assert first.length == 4001


def test_parse_islandpath_output_missing_file_returns_empty():
    assert parse_islandpath_output("G001", None) == ()


def test_write_pathogenicity_islands(tmp_path: Path):
    output_file = tmp_path / "raw.txt"
    output_file.write_text("contig1\t100\t200\n", encoding="utf-8")
    islands = parse_islandpath_output("G001", output_file)

    output = tmp_path / "islands.tsv"
    write_pathogenicity_islands(islands, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "island_id", "start", "end", "length"]
    assert lines[1].split("\t")[0] == "G001"
