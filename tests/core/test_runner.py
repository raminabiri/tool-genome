from pathlib import Path

from modules.core.runner import run_existing_project


def test_runner_processes_limited_existing_genomes(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    for name in ("g1.fasta", "g2.fasta"):
        (genomes / name).write_text(f">{name}\nATGCGC\n", encoding="utf-8")

    result = run_existing_project(config, limit=1)
    assert result.discovered == 1
    assert result.valid == 1
    assert result.qc_pass == 1
    assert result.filtered_pass == 1
    assert result.standardized == 1
    assert result.annotation_plans == 1
    assert result.provenance == 1

    output = project / "output"
    assert (output / "qc" / "qc_report.tsv").exists()
    assert (output / "qc" / "pipeline_summary.tsv").exists()
    assert list((output / "standardized").glob("*.fna"))
    assert list((output / "standardized").glob("*.headers.tsv"))
    assert list((output / "provenance").glob("*.provenance.json"))
    assert list((output / "annotation_plans").glob("*.txt"))


def test_runner_annotation_plan_targets_configured_tool(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1.fasta\nATGCGC\n", encoding="utf-8")

    result = run_existing_project(config, annotation_tool="bakta")
    assert result.annotation_plans == 1

    plan_files = list((project / "output" / "annotation_plans").glob("*.txt"))
    assert len(plan_files) == 1
    assert "bakta" in plan_files[0].read_text(encoding="utf-8").lower()
