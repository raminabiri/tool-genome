import subprocess
from pathlib import Path

from modules.annotation.gene_catalog import GeneCatalogEntry
from modules.toxin_antitoxin.pfam_screen import (
    PfamTAHit,
    PfamTAScreenConfig,
    execute_pfam_ta_screen,
    extract_ta_hmm_subset,
    parse_pfam_ta_domtblout,
    plan_pfam_ta_screen,
    resolve_pfam_hits_to_ta_hits,
)

# Real hmmscan --domtblout format (22 fixed whitespace fields, then free
# text): captured from an actual run against a real annotated genome, not
# hand-typed, so column positions match reality.
DOMTBLOUT_LINE = (
    "YafQ_toxin           PF15738.11    88 ENGAEE_00972         -            105"
    "   1.1e-31  108.5   0.1   1   1   3.2e-32   1e-28  90.6   0.1     1    88"
    "     3    91     3    91 0.98 YafQ-like toxin"
)


def test_plan_pfam_ta_screen_builds_hmmscan_command(tmp_path: Path):
    config = PfamTAScreenConfig(output_root=tmp_path / "screen", hmm_db=tmp_path / "ta_pfam.hmm")
    plan = plan_pfam_ta_screen("G001", tmp_path / "G001.faa", config)

    assert plan.command[0] == "hmmscan"
    assert "--domtblout" in plan.command
    assert plan.output_file == tmp_path / "screen" / "G001.ta_pfam.domtblout"


def test_plan_pfam_ta_screen_wraps_conda_env(tmp_path: Path):
    config = PfamTAScreenConfig(
        output_root=tmp_path / "screen", hmm_db=tmp_path / "ta_pfam.hmm", conda_env="genomepipe_tools"
    )
    plan = plan_pfam_ta_screen("G001", tmp_path / "G001.faa", config)
    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")


def test_execute_pfam_ta_screen_runs_command(tmp_path: Path):
    config = PfamTAScreenConfig(output_root=tmp_path / "screen", hmm_db=tmp_path / "ta_pfam.hmm")
    plan = plan_pfam_ta_screen("G001", tmp_path / "G001.faa", config)
    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        protein_fasta=plan.protein_fasta,
        output_file=plan.output_file,
        command=("true",),
    )
    result = execute_pfam_ta_screen(fake_plan)
    assert result.executed is True
    assert result.returncode == 0


def test_extract_ta_hmm_subset_skips_rebuild_when_pressed_files_exist(tmp_path: Path, monkeypatch):
    output_dir = tmp_path / "reference"
    output_dir.mkdir()
    (output_dir / "ta_pfam.hmm.h3m").write_text("already built")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("subprocess.run should not be called when already pressed")

    monkeypatch.setattr(subprocess, "run", fail_if_called)

    result = extract_ta_hmm_subset(tmp_path / "pfam.h3m", output_dir)
    assert result == output_dir / "ta_pfam.hmm"


def test_parse_pfam_ta_domtblout_extracts_real_format_line(tmp_path: Path):
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text("# comment line\n" + DOMTBLOUT_LINE + "\n", encoding="utf-8")

    hits = parse_pfam_ta_domtblout("G001", domtblout)

    assert len(hits) == 1
    hit = hits[0]
    assert hit.locus_tag == "ENGAEE_00972"
    assert hit.domain == "YafQ_toxin"
    assert hit.role == "toxin"
    assert hit.evalue == 1e-28
    assert hit.score == 90.6


def test_parse_pfam_ta_domtblout_filters_by_evalue(tmp_path: Path):
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text(DOMTBLOUT_LINE + "\n", encoding="utf-8")

    hits = parse_pfam_ta_domtblout("G001", domtblout, max_evalue=1e-30)
    assert hits == ()


def test_parse_pfam_ta_domtblout_ignores_non_ta_domains(tmp_path: Path):
    line = DOMTBLOUT_LINE.replace("YafQ_toxin", "zf-C2H2         ")
    domtblout = tmp_path / "hits.domtblout"
    domtblout.write_text(line + "\n", encoding="utf-8")

    hits = parse_pfam_ta_domtblout("G001", domtblout)
    assert hits == ()


def test_parse_pfam_ta_domtblout_missing_file_returns_empty():
    assert parse_pfam_ta_domtblout("G001", None) == ()


def _catalog_entry(locus_tag: str, contig: str, start: int, end: int) -> GeneCatalogEntry:
    return GeneCatalogEntry(
        genome_id="G001", contig=contig, feature_type="CDS", start=start, end=end,
        strand="+", locus_tag=locus_tag, gene="", product="",
    )


def test_resolve_pfam_hits_to_ta_hits_joins_coordinates():
    pfam_hit = PfamTAHit(
        genome_id="G001", locus_tag="ENGAEE_00972", domain="YafQ_toxin",
        role="toxin", evalue=1e-28, score=90.6,
    )
    catalog = (_catalog_entry("ENGAEE_00972", "contig1", 1000, 1300),)

    ta_hits = resolve_pfam_hits_to_ta_hits((pfam_hit,), catalog)

    assert len(ta_hits) == 1
    hit = ta_hits[0]
    assert hit.contig == "contig1"
    assert hit.start == 1000 and hit.end == 1300
    assert hit.source == "pfam_hmm"
    assert hit.ta_type == "type_II"
    assert hit.reference_id == "PFAM:YafQ_toxin"
    assert hit.percent_identity == 90.6  # bitscore, not a real identity -- see TAHit docstring


def test_resolve_pfam_hits_to_ta_hits_skips_locus_not_in_catalog():
    pfam_hit = PfamTAHit(
        genome_id="G001", locus_tag="missing_locus", domain="YafQ_toxin",
        role="toxin", evalue=1e-28, score=90.6,
    )
    assert resolve_pfam_hits_to_ta_hits((pfam_hit,), ()) == ()


def test_resolve_pfam_hits_to_ta_hits_flags_type_i_toxin():
    pfam_hit = PfamTAHit(
        genome_id="G001", locus_tag="loc1", domain="SymE_toxin",
        role="toxin", evalue=1e-10, score=40.0,
    )
    catalog = (_catalog_entry("loc1", "contig1", 1, 100),)
    ta_hits = resolve_pfam_hits_to_ta_hits((pfam_hit,), catalog)
    assert ta_hits[0].ta_type == "type_I"
