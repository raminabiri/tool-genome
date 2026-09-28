from pathlib import Path

from modules.typing.mlst_screen import (
    MLSTConfig,
    execute_mlst,
    parse_mlst_tsv,
    plan_mlst,
    write_mlst_calls,
)

# Real `mlst` stdout format, captured from an actual run against a real
# H. pylori genome (auto-detected the "helicobacter" scheme), not
# hand-typed.
REAL_MLST_LINE = (
    "genome.fna\thelicobacter\t3033\tatpA(2568)\tefp(53)\tmutY(2594)"
    "\tppa(2451)\ttrpC(2644)\tureI(2644)\typhC(2665)"
)


def test_plan_mlst_builds_command(tmp_path: Path):
    config = MLSTConfig(output_root=tmp_path / "mlst")
    plan = plan_mlst("G001", tmp_path / "G001.fna", config)

    assert plan.command == ("mlst", "--nopath", str(tmp_path / "G001.fna"))
    assert plan.output_file == tmp_path / "mlst" / "G001.mlst.tsv"


def test_plan_mlst_includes_scheme_override_and_conda_env(tmp_path: Path):
    config = MLSTConfig(output_root=tmp_path / "mlst", conda_env="mlst_env", scheme="campylobacter_nonjejuni_2")
    plan = plan_mlst("G001", tmp_path / "G001.fna", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "mlst_env", "--no-capture-output")
    assert "--scheme" in plan.command
    assert "campylobacter_nonjejuni_2" in plan.command


def test_execute_mlst_saves_stdout_to_file(tmp_path: Path):
    config = MLSTConfig(output_root=tmp_path / "mlst")
    plan = plan_mlst("G001", tmp_path / "G001.fna", config)

    source = tmp_path / "fake_mlst_output.tsv"
    source.write_text(REAL_MLST_LINE + "\n", encoding="utf-8")
    fake_plan = plan.__class__(
        genome_id=plan.genome_id, fasta=plan.fasta, output_file=plan.output_file,
        command=("cat", str(source)),
    )

    result = execute_mlst(fake_plan)

    assert result.executed is True
    assert result.returncode == 0
    assert "helicobacter" in plan.output_file.read_text(encoding="utf-8")


def test_parse_mlst_tsv_real_line(tmp_path: Path):
    tsv = tmp_path / "G001.mlst.tsv"
    tsv.write_text(REAL_MLST_LINE + "\n", encoding="utf-8")

    call = parse_mlst_tsv("G001", tsv)

    assert call is not None
    assert call.scheme == "helicobacter"
    assert call.sequence_type == "3033"
    assert call.alleles == {
        "atpA": "2568", "efp": "53", "mutY": "2594", "ppa": "2451",
        "trpC": "2644", "ureI": "2644", "yphC": "2665",
    }


def test_parse_mlst_tsv_missing_file_returns_none():
    assert parse_mlst_tsv("G001", None) is None


def test_parse_mlst_tsv_no_scheme_match():
    # mlst's real output when no scheme matches: just file + "-" + "-"
    tsv_content = "genome.fna\t-\t-\n"
    import tempfile
    with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as f:
        f.write(tsv_content)
        path = Path(f.name)
    try:
        call = parse_mlst_tsv("G001", path)
        assert call is not None
        assert call.scheme == "-"
        assert call.sequence_type == "-"
        assert call.alleles == {}
    finally:
        path.unlink()


def test_write_mlst_calls(tmp_path: Path):
    tsv = tmp_path / "in.tsv"
    tsv.write_text(REAL_MLST_LINE + "\n", encoding="utf-8")
    call = parse_mlst_tsv("G001", tsv)

    output = tmp_path / "calls.tsv"
    write_mlst_calls((call,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "scheme", "st", "alleles"]
    assert lines[1].split("\t")[:3] == ["G001", "helicobacter", "3033"]
    assert "atpA=2568" in lines[1]
