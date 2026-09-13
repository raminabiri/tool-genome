from __future__ import annotations

import time
from pathlib import Path

from modules.core.runner import run_existing_project
from modules.validation.benchmarking import StageTiming, timed_stage, write_benchmark_report


def test_timed_stage_records_real_elapsed_time():
    timings: list[StageTiming] = []
    with timed_stage("sleep_stage", timings, item_count=2):
        time.sleep(0.01)
    assert len(timings) == 1
    assert timings[0].stage == "sleep_stage"
    assert timings[0].elapsed_seconds >= 0.01
    assert timings[0].item_count == 2


def test_stage_timing_seconds_per_item():
    timing = StageTiming(stage="qc", elapsed_seconds=2.0, item_count=4)
    assert timing.seconds_per_item == 0.5


def test_stage_timing_seconds_per_item_none_when_no_items():
    timing = StageTiming(stage="qc", elapsed_seconds=2.0, item_count=0)
    assert timing.seconds_per_item is None


def test_write_benchmark_report(tmp_path: Path):
    timings = (
        StageTiming(stage="qc", elapsed_seconds=1.5, item_count=3),
        StageTiming(stage="annotation", elapsed_seconds=0.5, item_count=0),
    )
    output = write_benchmark_report(timings, tmp_path / "benchmark.tsv")
    text = output.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert lines[0] == "stage\telapsed_seconds\titem_count\tseconds_per_item"
    assert lines[1] == "qc\t1.500000\t3\t0.500000"
    assert lines[2] == "annotation\t0.500000\t0\t"


def test_run_existing_project_writes_real_stage_timing_report(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: bench\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1\nATGCGCATGCGCATGC\n", encoding="utf-8")

    run_existing_project(config)

    report = (project / "output" / "benchmark" / "stage_timings.tsv").read_text(encoding="utf-8")
    lines = report.splitlines()
    assert lines[0] == "stage\telapsed_seconds\titem_count\tseconds_per_item"
    assert lines[1].startswith("total_pipeline\t")
    fields = lines[1].split("\t")
    assert fields[0] == "total_pipeline"
    assert float(fields[1]) >= 0.0
    assert fields[2] == "1"
