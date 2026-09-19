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


def test_execute_plan_cleans_up_a_stale_output_dir_before_retrying(tmp_path: Path):
    """Real bug reproduced and fixed: a genome interrupted mid-run once
    (leaving a partial output_dir, e.g. Bakta's own partial .log file)
    used to fail every future retry with a real "output path already
    exists" error from the tool itself, forever, without this cleanup --
    confirmed against this project's own real projects/helicobacter_pylori
    run. A leftover file from a stale attempt must be gone before the
    real command runs, and the command's own directory creation
    (tools like Prokka/Bakta create their own --outdir) must still work."""
    output_dir = tmp_path / "out" / "G001"
    output_dir.mkdir(parents=True)
    (output_dir / "genome_G001.log").write_text("partial run from a crash")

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
    assert not (output_dir / "genome_G001.log").is_file()  # the stale leftover is gone


def test_execute_plan_does_not_touch_output_dir_when_it_does_not_exist_yet(tmp_path: Path):
    """No stale state -> no rmtree call needed; a genome that has simply
    never been attempted before must work exactly as before."""
    plan = _plan(tmp_path, command=("true",), allowed=True)
    assert not plan.output_dir.exists()

    result = execute_plan(plan)  # must not raise

    assert result.executed is True
