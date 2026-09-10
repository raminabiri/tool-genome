from pathlib import Path

from modules.annotation.engine import AnnotationJobPlan
from modules.annotation.executor import execute_plan
from modules.annotation.qc_gate import AnnotationGateResult
from modules.annotation.tool_profiles import get_tool_profile


def _plan(tmp_path: Path, command: tuple[str, ...], allowed: bool = True) -> AnnotationJobPlan:
    return AnnotationJobPlan(
        genome_id="G001",
        fasta=tmp_path / "G001.fasta",
        tool=get_tool_profile("prokka"),
        output_dir=tmp_path / "out" / "G001",
        command=command,
        gate=AnnotationGateResult("G001", allowed, "QC passed" if allowed else "blocked"),
    )


def test_execute_plan_skips_when_gate_blocks(tmp_path: Path):
    plan = _plan(tmp_path, command=("true",), allowed=False)
    result = execute_plan(plan)

    assert result.executed is False
    assert result.returncode is None
    assert result.validation is None


def test_execute_plan_runs_command_and_validates_output(tmp_path: Path):
    output_dir = tmp_path / "out" / "G001"
    touch_script = (
        "import pathlib, sys; "
        f"d = pathlib.Path(sys.argv[1]); "
        "d.mkdir(parents=True); "
        "[d.joinpath(f'genome_G001.{ext}').write_text('x') for ext in ('gff', 'gbk', 'faa', 'fna')]"
    )
    plan = _plan(
        tmp_path,
        command=("python3", "-c", touch_script, str(output_dir)),
        allowed=True,
    )

    result = execute_plan(plan)

    assert result.executed is True
    assert result.returncode == 0
    assert result.validation is not None
    assert result.validation.valid is True


def test_execute_plan_reports_missing_output(tmp_path: Path):
    plan = _plan(tmp_path, command=("true",), allowed=True)
    result = execute_plan(plan)

    assert result.executed is True
    assert result.validation is not None
    assert result.validation.valid is False
    assert result.validation.missing_files
