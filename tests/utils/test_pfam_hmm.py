import subprocess
from pathlib import Path

from modules.utils.pfam_hmm import (
    execute_hmmscan,
    extract_hmm_subset,
    parse_domtblout,
    plan_hmmscan,
    HmmScanConfig,
)

# Real hmmscan --domtblout format (22 fixed whitespace fields, then free
# text), captured from an actual run, not hand-typed.
DOMTBLOUT_LINE = (
    "YafQ_toxin           PF15738.11    88 loc1                 -            105"
    "   1.1e-31  108.5   0.1   1   1   3.2e-32   1e-28  90.6   0.1     1    88"
    "     3    91     3    91 0.98 YafQ-like toxin"
)


def test_plan_hmmscan_builds_command(tmp_path: Path):
    config = HmmScanConfig(output_root=tmp_path / "screen", hmm_db=tmp_path / "subset.hmm")
    plan = plan_hmmscan("G001", tmp_path / "G001.faa", config, suffix="cas")

    assert plan.command[0] == "hmmscan"
    assert plan.output_file == tmp_path / "screen" / "G001.cas.domtblout"


def test_plan_hmmscan_wraps_conda_env(tmp_path: Path):
    config = HmmScanConfig(
        output_root=tmp_path / "screen", hmm_db=tmp_path / "subset.hmm", conda_env="genomepipe_tools"
    )
    plan = plan_hmmscan("G001", tmp_path / "G001.faa", config, suffix="cas")
    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")


def test_execute_hmmscan_runs_command(tmp_path: Path):
    config = HmmScanConfig(output_root=tmp_path / "screen", hmm_db=tmp_path / "subset.hmm")
    plan = plan_hmmscan("G001", tmp_path / "G001.faa", config, suffix="cas")
    fake_plan = plan.__class__(
        genome_id=plan.genome_id, protein_fasta=plan.protein_fasta,
        output_file=plan.output_file, command=("true",),
    )
    result = execute_hmmscan(fake_plan)
    assert result.executed is True
    assert result.returncode == 0


def test_extract_hmm_subset_skips_rebuild_when_pressed_files_exist(tmp_path: Path, monkeypatch):
    output_dir = tmp_path / "reference"
    output_dir.mkdir()
    (output_dir / "cas_pfam.hmm.h3m").write_text("already built")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("subprocess.run should not be called when already pressed")

    monkeypatch.setattr(subprocess, "run", fail_if_called)

    result = extract_hmm_subset(tmp_path / "pfam.h3m", ("Cas9_RuvC",), output_dir, "cas_pfam")
    assert result == output_dir / "cas_pfam.hmm"


def test_parse_domtblout_extracts_real_format_line(tmp_path: Path):
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text("# comment\n" + DOMTBLOUT_LINE + "\n", encoding="utf-8")

    hits = parse_domtblout("G001", domtblout)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.locus_tag == "loc1"
    assert hit.domain == "YafQ_toxin"
    assert hit.evalue == 1e-28
    assert hit.score == 90.6


def test_parse_domtblout_filters_by_evalue(tmp_path: Path):
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text(DOMTBLOUT_LINE + "\n", encoding="utf-8")
    assert parse_domtblout("G001", domtblout, max_evalue=1e-30) == ()


def test_parse_domtblout_keep_domain_filter(tmp_path: Path):
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text(DOMTBLOUT_LINE + "\n", encoding="utf-8")

    hits = parse_domtblout("G001", domtblout, keep_domain=lambda name: name == "SomethingElse")
    assert hits == ()


def test_parse_domtblout_missing_file_returns_empty():
    assert parse_domtblout("G001", None) == ()
