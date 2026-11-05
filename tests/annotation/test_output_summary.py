from pathlib import Path

from modules.annotation.engine import AnnotationJobPlan
from modules.annotation.executor import AnnotationRunResult
from modules.annotation.output_summary import (
    build_summary_row,
    count_fasta_records,
    count_gff_features,
    resolve_output_files,
    write_annotation_summary,
)
from modules.annotation.output_validator import AnnotationValidationResult
from modules.annotation.qc_gate import AnnotationGateResult
from modules.annotation.tool_profiles import get_tool_profile


def _write_gff3(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\tID=cds1",
                "contig1\tprodigal\tCDS\t100\t199\t.\t+\t0\tID=cds2",
                "contig1\ttrnascan\ttRNA\t200\t270\t.\t+\t0\tID=trna1",
                "##FASTA",
                ">contig1",
                "ACGT",
            ]
        ),
        encoding="utf-8",
    )


def _plan_for(tmp_path: Path, tool_name: str) -> AnnotationJobPlan:
    output_dir = tmp_path / "out" / "G001"
    output_dir.mkdir(parents=True)
    return AnnotationJobPlan(
        genome_id="G001",
        fasta=tmp_path / "G001.fasta",
        tool=get_tool_profile(tool_name),
        output_dir=output_dir,
        command=(tool_name,),
        gate=AnnotationGateResult("G001", True, "QC passed"),
    )


def test_resolve_output_files_uses_bakta_extensions(tmp_path: Path):
    plan = _plan_for(tmp_path, "bakta")
    (plan.output_dir / "genome_G001.gff3").write_text("x")
    (plan.output_dir / "genome_G001.gbff").write_text("x")
    (plan.output_dir / "genome_G001.faa").write_text(">p1\nMM\n")

    resolved = resolve_output_files(plan)

    assert resolved["gff"] == plan.output_dir / "genome_G001.gff3"
    assert resolved["genbank"] == plan.output_dir / "genome_G001.gbff"
    assert resolved["protein"] == plan.output_dir / "genome_G001.faa"
    assert resolved["nucleotide"] is None


def test_count_gff_features_stops_before_fasta_directive(tmp_path: Path):
    gff = tmp_path / "genome.gff3"
    _write_gff3(gff)

    counts = count_gff_features(gff)

    assert counts == {"CDS": 2, "tRNA": 1}


def test_count_fasta_records(tmp_path: Path):
    faa = tmp_path / "genome.faa"
    faa.write_text(">p1\nMM\n>p2\nMK\n")

    assert count_fasta_records(faa) == 2
    assert count_fasta_records(None) == 0


def test_build_summary_row_and_write_tsv(tmp_path: Path):
    plan = _plan_for(tmp_path, "prokka")
    _write_gff3(plan.output_dir / "genome_G001.gff")
    (plan.output_dir / "genome_G001.faa").write_text(">p1\nMM\n>p2\nMK\n")

    run_result = AnnotationRunResult(
        genome_id="G001",
        executed=True,
        returncode=0,
        stderr="",
        validation=AnnotationValidationResult("G001", valid=True, missing_files=()),
    )

    row = build_summary_row(plan, run_result)
    assert row.feature_counts == {"CDS": 2, "tRNA": 1}
    assert row.protein_count == 2

    output = tmp_path / "annotation_summary.tsv"
    write_annotation_summary((row,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[:5] == ["genome_id", "tool", "executed", "returncode", "valid"]
    assert "CDS" in lines[0].split("\t")
    assert lines[1].split("\t")[0] == "G001"


def test_merging_keeps_genomes_that_this_run_did_not_touch(tmp_path):
    """Real bug: a later phase re-annotated the complete-genome subset and
    rewrote the summary from it, so the project-wide table shrank from 9,480
    genomes to 1,526 while every output directory was still on disk."""
    from modules.annotation.output_summary import (
        AnnotationSummaryRow,
        merge_annotation_summary,
        write_annotation_summary,
    )

    first = tuple(AnnotationSummaryRow(
        genome_id=f"g{i}", tool="bakta", executed=True, returncode=0, valid=True,
        feature_counts={"CDS": 1500 + i}, protein_count=1500 + i,
        gff_path=None, genbank_path=None, protein_path=None, nucleotide_path=None,
    ) for i in range(5))
    summary = tmp_path / "annotation_summary.tsv"
    write_annotation_summary(first, summary)

    rerun = (AnnotationSummaryRow(
        genome_id="g2", tool="bakta", executed=False, returncode=0, valid=True,
        feature_counts={"CDS": 9999}, protein_count=9999,
        gff_path=None, genbank_path=None, protein_path=None, nucleotide_path=None,
    ),)
    merged = merge_annotation_summary(summary, rerun)

    assert [row.genome_id for row in merged] == ["g0", "g1", "g2", "g3", "g4"]
    # the rerun's own row wins, the others survive untouched
    assert next(r for r in merged if r.genome_id == "g2").protein_count == 9999
    assert next(r for r in merged if r.genome_id == "g0").feature_counts["CDS"] == 1500


def test_merging_with_no_existing_file_returns_the_new_rows(tmp_path):
    from modules.annotation.output_summary import AnnotationSummaryRow, merge_annotation_summary

    rows = (AnnotationSummaryRow(
        genome_id="g1", tool="bakta", executed=True, returncode=0, valid=True,
        feature_counts={"CDS": 10}, protein_count=10,
        gff_path=None, genbank_path=None, protein_path=None, nucleotide_path=None,
    ),)
    assert merge_annotation_summary(tmp_path / "missing.tsv", rows) == rows
