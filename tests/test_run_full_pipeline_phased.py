from pathlib import Path

import yaml

from run_full_pipeline_phased import regenerate_project_report


def _make_project(tmp_path: Path) -> Path:
    project_root = tmp_path / "demo"
    (project_root / "input" / "genomes").mkdir(parents=True)
    (project_root / "config").mkdir(parents=True)
    (project_root / "config" / "project.yaml").write_text(
        yaml.safe_dump({"project": {"name": "demo", "organism": "Test organism"}}), encoding="utf-8"
    )
    return project_root


def test_regenerate_project_report_writes_real_txt_and_docx(tmp_path: Path):
    project_root = _make_project(tmp_path)

    regenerate_project_report(project_root)

    report_dir = project_root / "output" / "report"
    assert (report_dir / "demo_report.txt").is_file()
    assert (report_dir / "demo_report.docx").is_file()
    assert "Test organism" in (report_dir / "demo_report.txt").read_text(encoding="utf-8")


def test_regenerate_project_report_overwrites_the_same_file_on_rerun(tmp_path: Path):
    """The same-named file should be rebuilt in place -- not accumulate
    a second file -- so a project's report is one growing file, not a
    new one per phase."""
    project_root = _make_project(tmp_path)

    regenerate_project_report(project_root)
    first_mtime = (project_root / "output" / "report" / "demo_report.txt").stat().st_mtime_ns

    # Add a real completed phase's output, then regenerate again.
    amr_dir = project_root / "output" / "amr"
    amr_dir.mkdir(parents=True)
    (amr_dir / "amr_report.tsv").write_text("genome_id\tgene\ng1\tblaTEM\n")
    regenerate_project_report(project_root)

    report_files = list((project_root / "output" / "report").glob("demo_report.*"))
    assert len(report_files) == 2  # exactly one .txt + one .docx, still no duplicates
    text = (project_root / "output" / "report" / "demo_report.txt").read_text(encoding="utf-8")
    assert "Phase 2. AMR -- DONE" in text


def test_regenerate_project_report_is_best_effort_on_a_broken_project(tmp_path: Path, capsys):
    """A real failure mode (here: malformed YAML) inside collect_report_data
    must not propagate -- regenerating the report is never allowed to
    take down a real phase run that already succeeded."""
    project_root = tmp_path / "broken"
    (project_root / "config").mkdir(parents=True)
    (project_root / "config" / "project.yaml").write_text("{not: valid: yaml:", encoding="utf-8")

    regenerate_project_report(project_root)  # must not raise

    assert "could not regenerate the project report" in capsys.readouterr().out
