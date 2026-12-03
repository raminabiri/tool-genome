from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

import run_full_pipeline_phased as pipeline_module
from run_full_pipeline_phased import regenerate_project_report, run_selected_phases_noninteractive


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


def _prepare(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    project_root = _make_project(tmp_path)
    monkeypatch.setattr(pipeline_module, "PROJECTS_ROOT", tmp_path)
    monkeypatch.setattr(pipeline_module, "find_running_pipeline_pid", lambda: None)
    return project_root


def test_runtime_phase_labels_distinguish_recombination_manuscript_and_amp():
    assert pipeline_module.PHASE_LABELS[17] == "Recombination (Gubbins)"
    assert pipeline_module.PHASE_LABELS[18] == "Manuscript Draft"
    assert pipeline_module.PHASE_LABELS[19] == "Antimicrobial Peptide Candidates (Macrel)"


def test_run_selected_phases_rejects_an_empty_selection(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    _prepare(tmp_path, monkeypatch)
    with pytest.raises(SystemExit, match="No phases selected"):
        run_selected_phases_noninteractive("demo", [], None)


def test_run_selected_phases_rejects_an_unknown_phase_number(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    _prepare(tmp_path, monkeypatch)
    with pytest.raises(SystemExit, match="Unknown phase"):
        run_selected_phases_noninteractive("demo", [1, 99], None)


def test_run_selected_phases_requires_a_reference_for_variant_calling(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    _prepare(tmp_path, monkeypatch)
    with pytest.raises(SystemExit, match="Variant Calling requires a reference"):
        run_selected_phases_noninteractive("demo", [8], None)


def test_run_selected_phases_runs_each_selected_phase_in_order_and_regenerates_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Real check: given a checked subset out of order (e.g. [5, 1]),
    each real phase function runs exactly once, in ascending phase
    order (not selection order), and the project report is rebuilt
    after each -- not just once at the very end."""
    project_root = _prepare(tmp_path, monkeypatch)
    monkeypatch.setattr(pipeline_module, "compute_or_load_genome_selection", lambda root: ((), ()))

    call_order: list[int] = []
    regen_calls: list[Path] = []

    def fake_build_phase_functions(config, full_ids, complete_ids, reference_genome_id):
        return {n: (lambda n=n: call_order.append(n)) for n in range(1, 14)}

    monkeypatch.setattr(pipeline_module, "_build_phase_functions", fake_build_phase_functions)
    monkeypatch.setattr(pipeline_module, "regenerate_project_report", lambda root: regen_calls.append(root))

    run_selected_phases_noninteractive("demo", [5, 1], None)

    assert call_order == [1, 5]
    assert regen_calls == [project_root, project_root]


def test_run_selected_phases_refuses_when_another_instance_is_running(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    _make_project(tmp_path)
    monkeypatch.setattr(pipeline_module, "PROJECTS_ROOT", tmp_path)
    monkeypatch.setattr(pipeline_module, "find_running_pipeline_pid", lambda: 12345)

    with pytest.raises(SystemExit, match="already running"):
        run_selected_phases_noninteractive("demo", [1], None)


def test_stage_phylogeny_runs_snp_sites_inside_snippy_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # Regression: snp-sites is installed only in snippy_env; without this kwarg
    # phase 9 crashed with FileNotFoundError: 'snp-sites'.
    calls = []
    monkeypatch.setattr(pipeline_module, "run_existing_project", lambda config, **kw: calls.append(kw))
    monkeypatch.setattr(pipeline_module, "_print_result", lambda *a, **k: None)
    pipeline_module.stage_phylogeny(tmp_path / "config.yaml", ("g1", "g2"))
    assert calls[0]["variants_conda_env"] == "snippy_env"
    assert calls[0]["phylogeny_use_snp_sites"] is True
    assert calls[0]["phylogeny_memory_limit"] == "6G"
    assert calls[0]["phylogeny_model"] == "GTR+G4"


def test_stage_antimicrobial_peptides_runs_resumably_on_selected_genomes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    calls = []
    monkeypatch.setattr(
        pipeline_module,
        "run_existing_project",
        lambda config, **kwargs: (
            calls.append((config, kwargs))
            or SimpleNamespace(
                antimicrobial_peptides_screened=2,
                antimicrobial_peptide_candidates_found=3,
                antimicrobial_peptides_failed=0,
            )
        ),
    )

    pipeline_module.stage_antimicrobial_peptides(tmp_path / "config" / "project.yaml", ("g1", "g2"))

    assert calls[0][1]["genome_ids"] == ("g1", "g2")
    assert calls[0][1]["execute_antimicrobial_peptides"] is True
    assert calls[0][1]["amp_conda_env"] == "macrel_env"
    assert calls[0][1]["reuse_existing_outputs"] is True


def test_pipeline_pid_from_argv_handles_spaces_and_rejects_shell_mentions():
    path = "/media/ubuntu/Local Disk/Genoms/genomepipe"
    assert pipeline_module.pipeline_pid_from_argv(
        4001,
        ["/bin/bash", "-c", f"cd {path} && python run_full_pipeline_phased.py --phase 17"],
        current_pid=1,
    ) is None
    assert pipeline_module.pipeline_pid_from_argv(
        4002,
        ["/media/ubuntu/Local Disk/Genoms/genomepipe/.venv/bin/python",
         f"{path}/run_full_pipeline_phased.py", "--phase", "19"],
        current_pid=1,
    ) == 4002
    assert pipeline_module.pipeline_pid_from_argv(
        4002,
        ["/usr/bin/python3", "/data/1/genomepipe/get_genomes.py", "--project", "hp"],
        current_pid=1,
    ) is None
    assert pipeline_module.pipeline_pid_from_argv(
        4002, ["/usr/bin/python3", "run_full_pipeline_phased.py"], current_pid=4002
    ) is None


def test_pipeline_pid_from_argv_can_match_a_different_script_name():
    assert pipeline_module.pipeline_pid_from_argv(
        5001,
        ["/usr/bin/python3", "/data/1/genomepipe/get_genomes.py", "--project", "hp", "ncbi"],
        current_pid=1,
        script="get_genomes.py",
    ) == 5001
    assert pipeline_module.pipeline_pid_from_argv(
        5001,
        ["/usr/bin/python3", "/data/1/genomepipe/get_genomes.py", "--project", "hp", "ncbi"],
        current_pid=1,
    ) is None
