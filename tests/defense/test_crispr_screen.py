from pathlib import Path

from modules.defense.crispr_screen import (
    MincedConfig,
    execute_minced,
    parse_minced_gff,
    plan_minced,
    write_crispr_arrays,
)

# Real minced -gffFull output format, captured from an actual run against
# a real Streptococcus pyogenes genome (a known real CRISPR-positive
# control), not hand-typed.
REAL_MINCED_GFF = """##gff-version 3
NZ_LS483338.1\tminced:0.4.2\trepeat_region\t981627\t981992\t6\t.\t.\tID=CRISPR1;rpt_type=direct;rpt_family=CRISPR;rpt_unit_seq=GTTTTGGGACCATTCAAAACAGCATAGCTCTAAAAC
NZ_LS483338.1\tminced:0.4.2\trepeat_unit\t981627\t981662\t1\t.\t.\tParent=CRISPR1;ID=DR.CRISPR1.1
NZ_LS483338.1\tminced:0.4.2\trepeat_unit\t981693\t981728\t1\t.\t.\tParent=CRISPR1;ID=DR.CRISPR1.2
"""


def test_plan_minced_builds_command(tmp_path: Path):
    config = MincedConfig(output_root=tmp_path / "crispr")
    plan = plan_minced("G001", tmp_path / "G001.fna", config)

    assert plan.command[0] == "minced"
    assert plan.text_output == tmp_path / "crispr" / "G001.crisprs.txt"
    assert plan.gff_output == tmp_path / "crispr" / "G001.crisprs.gff"


def test_plan_minced_wraps_conda_env(tmp_path: Path):
    config = MincedConfig(output_root=tmp_path / "crispr", conda_env="genomepipe_tools")
    plan = plan_minced("G001", tmp_path / "G001.fna", config)
    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")


def test_execute_minced_runs_command(tmp_path: Path):
    config = MincedConfig(output_root=tmp_path / "crispr")
    plan = plan_minced("G001", tmp_path / "G001.fna", config)
    fake_plan = plan.__class__(
        genome_id=plan.genome_id, fasta=plan.fasta,
        text_output=plan.text_output, gff_output=plan.gff_output,
        command=("true",),
    )
    result = execute_minced(fake_plan)
    assert result.executed is True
    assert result.returncode == 0


def test_parse_minced_gff_real_format(tmp_path: Path):
    gff = tmp_path / "real.gff"
    gff.write_text(REAL_MINCED_GFF, encoding="utf-8")

    arrays = parse_minced_gff("G001", gff)

    assert len(arrays) == 1
    array = arrays[0]
    assert array.contig == "NZ_LS483338.1"
    assert array.array_id == "CRISPR1"
    assert array.start == 981627 and array.end == 981992
    assert array.repeat_count == 6
    assert array.repeat_consensus == "GTTTTGGGACCATTCAAAACAGCATAGCTCTAAAAC"


def test_parse_minced_gff_empty_result(tmp_path: Path):
    gff = tmp_path / "empty.gff"
    gff.write_text("##gff-version 3\n", encoding="utf-8")
    assert parse_minced_gff("G001", gff) == ()


def test_parse_minced_gff_missing_file_returns_empty():
    assert parse_minced_gff("G001", None) == ()


def test_write_crispr_arrays(tmp_path: Path):
    gff = tmp_path / "real.gff"
    gff.write_text(REAL_MINCED_GFF, encoding="utf-8")
    arrays = parse_minced_gff("G001", gff)

    output = tmp_path / "arrays.tsv"
    write_crispr_arrays(arrays, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "contig", "array_id", "start", "end", "repeat_count", "repeat_consensus",
    ]
    assert len(lines) == 2
