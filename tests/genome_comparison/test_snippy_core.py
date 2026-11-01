from pathlib import Path

from modules.genome_comparison.snippy_core import (
    SnippyCoreConfig,
    execute_snippy_core,
    parse_core_txt,
    plan_snippy_core,
    write_core_genome_stats,
)

# Real `snippy-core` output, captured from an actual run over two real
# H. pylori snippy directories against a shared real reference -- not
# hand-typed.
REAL_CORE_TXT = (
    "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
    "out2\t1667867\t1361977\t213328\t66907\t206\t0\t92356\n"
    "out3\t1667867\t1354532\t233837\t54947\t79\t0\t79419\n"
    "Reference\t1667867\t1667825\t0\t0\t0\t0\t42\n"
)


def test_plan_snippy_core_builds_command(tmp_path: Path):
    config = SnippyCoreConfig(output_root=tmp_path / "core")
    dirs = (tmp_path / "snippy" / "G001", tmp_path / "snippy" / "G002")
    plan = plan_snippy_core(tmp_path / "ref.fna", dirs, config)

    assert plan.command[0] == "snippy-core"
    assert "--prefix" in plan.command and "core" in plan.command
    assert str(dirs[0]) in plan.command
    assert str(dirs[1]) in plan.command


def test_plan_snippy_core_uses_absolute_paths(tmp_path: Path, monkeypatch):
    # snippy-core runs with cwd=output_dir, so relative paths broke it (rc 2).
    monkeypatch.chdir(tmp_path)
    config = SnippyCoreConfig(output_root=Path("core"))
    plan = plan_snippy_core(Path("ref.gbff"), (Path("snippy/G001"),), config)

    assert str(tmp_path / "ref.gbff") in plan.command
    assert str(tmp_path / "snippy" / "G001") in plan.command


def test_plan_snippy_core_wraps_conda_env(tmp_path: Path):
    config = SnippyCoreConfig(output_root=tmp_path / "core", conda_env="snippy_env")
    plan = plan_snippy_core(tmp_path / "ref.fna", (tmp_path / "G001",), config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "snippy_env", "--no-capture-output")


def test_execute_snippy_core_runs_command(tmp_path: Path):
    config = SnippyCoreConfig(output_root=tmp_path / "core")
    plan = plan_snippy_core(tmp_path / "ref.fna", (tmp_path / "G001",), config)
    fake_plan = plan.__class__(
        reference=plan.reference, genome_dirs=plan.genome_dirs,
        output_dir=plan.output_dir, prefix=plan.prefix, command=("true",),
    )

    result = execute_snippy_core(fake_plan)

    assert result.executed is True
    assert result.returncode == 0


def test_parse_core_txt_real_format(tmp_path: Path):
    txt = tmp_path / "core.txt"
    txt.write_text(REAL_CORE_TXT, encoding="utf-8")

    stats = parse_core_txt(txt)

    assert len(stats) == 3
    out2 = next(s for s in stats if s.genome_id == "out2")
    assert out2.length == 1667867
    assert out2.aligned == 1361977
    assert out2.unaligned == 213328
    assert out2.het == 206
    assert round(out2.unaligned_fraction, 4) == round(213328 / 1667867, 4)


def test_parse_core_txt_missing_file_returns_empty():
    assert parse_core_txt(None) == ()


def test_write_core_genome_stats(tmp_path: Path):
    txt = tmp_path / "core.txt"
    txt.write_text(REAL_CORE_TXT, encoding="utf-8")
    stats = parse_core_txt(txt)

    output = tmp_path / "core_genome_stats.tsv"
    write_core_genome_stats(stats, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "length", "aligned", "unaligned", "variant", "het", "masked", "lowcov",
    ]
    assert len(lines) == 4  # header + 3 real rows
