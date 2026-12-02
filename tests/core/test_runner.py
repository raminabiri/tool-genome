import gzip
import json
from pathlib import Path

import pytest

import modules.core.runner as runner_module
from modules.amr.abricate_screen import AbricateScreenResult
from modules.amr.screen import AMRScreenResult
from modules.antimicrobial_peptides.screen import AMPScreenResult
from modules.annotation.annotation_qc import AnnotationQCCriteria
from modules.annotation.executor import AnnotationRunResult
from modules.annotation.output_validator import AnnotationValidationResult
from modules.core.qc_pipeline import QCPipeline
from modules.core.runner import run_existing_project
from modules.defense.crispr_screen import MincedResult
from modules.genome_comparison.snippy_core import SnippyCoreResult
from modules.genome_comparison.snippy_screen import SnippyResult
from modules.genome_comparison.snp_sites import SnpSitesResult
from modules.pangenomics.panaroo_screen import PanarooResult
from modules.phylogenomics.iqtree_screen import IQTreeResult
from modules.typing.mlst_screen import MLSTResult
from modules.utils.pfam_hmm import HmmScanResult
from modules.toxin_antitoxin.pfam_screen import PfamTAScreenResult
from modules.toxin_antitoxin.screen import TAScreenResult
from modules.virulence.pathogenicity_islands import IslandPathResult


def _write_minimal_project(project: Path) -> Path:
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
    return config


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


def test_runner_selects_specific_genome_ids(tmp_path: Path):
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
    for name in ("g1.fasta", "g2.fasta", "g3.fasta"):
        (genomes / name).write_text(f">{name}\nATGCGC\n", encoding="utf-8")

    result = run_existing_project(config, genome_ids=("g2", "does_not_exist"))

    assert result.discovered == 1
    assert result.valid == 1

    standardized = list((project / "output" / "standardized").glob("*.fna"))
    assert len(standardized) == 1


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


def test_runner_executes_annotation_and_writes_manifest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        gff = plan.output_dir / "genome.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\tID=g1;locus_tag=g1;gene=nusB;product=NusB protein\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)

    assert result.annotation_success == 1
    assert result.annotation_failed == 0
    assert result.annotation_qc_pass == 1
    assert result.annotation_qc_fail == 0
    assert result.gene_catalog_entries == 1

    manifest_files = list((project / "output" / "annotation").rglob("manifest.json"))
    assert len(manifest_files) == 1
    manifest = json.loads(manifest_files[0].read_text(encoding="utf-8"))
    assert manifest["tool"] == "bakta"
    assert manifest["parameters"]["executed"] is True
    assert manifest["parameters"]["validation_valid"] is True
    assert manifest["parameters"]["annotation_qc_passed"] is True

    summary = project / "output" / "annotation" / "annotation_summary.tsv"
    assert summary.exists()
    summary_lines = summary.read_text(encoding="utf-8").splitlines()
    assert summary_lines[0].split("\t")[:2] == ["genome_id", "tool"]

    catalog = project / "output" / "annotation" / "gene_catalog.tsv"
    assert catalog.exists()
    catalog_lines = catalog.read_text(encoding="utf-8").splitlines()
    assert catalog_lines[0].split("\t")[:3] == ["genome_id", "contig", "feature_type"]
    assert len(catalog_lines) == 2  # header + 1 CDS
    assert "nusB" in catalog_lines[1]

    assert result.functional_annotation_entries == 1
    functional = project / "output" / "annotation" / "functional_annotation.tsv"
    assert functional.exists()
    functional_lines = functional.read_text(encoding="utf-8").splitlines()
    assert functional_lines[0].split("\t") == ["genome_id", "locus_tag", "gene", "product", "cog", "go", "kegg"]


def test_runner_counts_failed_annotation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=1,
            stderr="boom",
            validation=AnnotationValidationResult(plan.genome_id, valid=False, missing_files=("gff3",)),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)

    assert result.annotation_success == 0
    assert result.annotation_failed == 1
    assert result.annotation_qc_pass == 0
    assert result.annotation_qc_fail == 1


def test_runner_survives_annotation_tool_crash_and_continues(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Real bug: execute_plan() raising (e.g. OSError from fork() failing
    under real memory pressure) used to propagate uncaught and kill the
    whole run, losing every remaining genome. It must instead be counted
    as a failed genome and the run must still finish normally."""
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def crashing_execute_plan(plan, timeout=None):
        raise OSError("Cannot allocate memory")

    monkeypatch.setattr(runner_module, "execute_plan", crashing_execute_plan)

    result = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)

    assert result.annotation_success == 0
    assert result.annotation_failed == 1


def test_runner_applies_strict_annotation_qc_criteria(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(
        config,
        annotation_tool="bakta",
        execute_annotation=True,
        annotation_qc_criteria=AnnotationQCCriteria(min_cds=100),
    )

    # the fake plan's output dir has no GFF, so feature_counts is empty -> CDS = 0
    assert result.annotation_qc_pass == 0
    assert result.annotation_qc_fail == 1


def _fake_execute_plan_writes_full_bakta_output(plan, timeout=None):
    plan.output_dir.mkdir(parents=True, exist_ok=True)
    (plan.output_dir / "genome.gff3").write_text(
        "##gff-version 3\n"
        "contig1\tbakta\tCDS\t1\t99\t.\t+\t0\tID=g1;locus_tag=g1;gene=nusB;product=NusB protein\n"
        "##FASTA\n>contig1\nACGT\n",
        encoding="utf-8",
    )
    (plan.output_dir / "genome.gbff").write_text("LOCUS       placeholder\n//\n", encoding="utf-8")
    (plan.output_dir / "genome.faa").write_text(">g1\nMKT\n", encoding="utf-8")
    (plan.output_dir / "genome.fna").write_text(">contig1\nACGT\n", encoding="utf-8")
    return AnnotationRunResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=0,
        stderr="",
        validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
    )


def test_runner_skip_existing_annotation_resumes_an_interrupted_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """A real, multi-day annotation run over a large collection can be
    interrupted (machine restart) partway through. Re-running with
    skip_existing_annotation=True over the SAME genome_ids must not
    re-invoke the tool on genomes that already have valid real output
    (Bakta/Prokka would error trying to overwrite their own --outdir) --
    only the genomes still missing valid output should actually run."""
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    # g1 already has real, valid annotation output on disk (simulating a
    # prior call that completed before the interruption).
    g1_output_dir = project / "output" / "annotation" / "g1"
    g1_output_dir.mkdir(parents=True)
    (g1_output_dir / "genome.gff3").write_text(
        "##gff-version 3\ncontig1\tbakta\tCDS\t1\t99\t.\t+\t0\tID=g1\n##FASTA\n>contig1\nACGT\n",
        encoding="utf-8",
    )
    (g1_output_dir / "genome.gbff").write_text("LOCUS placeholder\n//\n", encoding="utf-8")
    (g1_output_dir / "genome.faa").write_text(">g1\nMKT\n", encoding="utf-8")
    (g1_output_dir / "genome.fna").write_text(">contig1\nACGT\n", encoding="utf-8")

    def fake_execute_plan(plan, timeout=None):
        if plan.genome_id == "g1":
            raise AssertionError("g1 already has valid output -- must not be re-run")
        return _fake_execute_plan_writes_full_bakta_output(plan, timeout)

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)

    result = run_existing_project(
        config, annotation_tool="bakta", execute_annotation=True, skip_existing_annotation=True,
    )

    assert result.annotation_success == 2
    assert result.annotation_failed == 0
    # g1's manifest must be untouched (it never had one written by this
    # skipped call) -- only g2 (actually run) gets a real manifest.
    assert not (g1_output_dir / "manifest.json").exists()
    assert (project / "output" / "annotation" / "g2" / "manifest.json").exists()


def test_runner_qc_cache_skips_reparsing_an_already_validated_genome(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Real gap closed: every resume used to re-parse/re-hash EVERY
    discovered genome (QCPipeline.process_genome), regardless of how
    many were already validated in an earlier call -- confirmed as a
    real several-minute cost on a real ~9,500-genome project, and the
    reason a live run looked "stuck" right after every restart. A
    second run_existing_project call over the exact same project must
    not call process_genome again for a genome whose real standardized
    output is already on disk, and must still produce identical counts."""
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    first = run_existing_project(config)
    assert first.discovered == 2
    assert first.qc_pass == 2
    assert first.standardized == 2
    assert (project / "output" / "qc" / "qc_cache.tsv").is_file()

    real_process_genome = QCPipeline.process_genome
    reprocessed_ids: list[str] = []

    def spying_process_genome(self, genome):
        reprocessed_ids.append(genome.genome_id)
        return real_process_genome(self, genome)

    monkeypatch.setattr(QCPipeline, "process_genome", spying_process_genome)

    second = run_existing_project(config)

    assert reprocessed_ids == []  # neither genome was re-parsed -- both served from cache
    assert second.discovered == 2
    assert second.qc_pass == 2
    assert second.standardized == 2


def test_runner_qc_cache_still_reprocesses_a_genome_whose_standardized_output_vanished(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Safety net: a cache entry alone is never trusted -- if the real
    standardized file it points to is missing (deleted, corrupted,
    whatever), the genome must be reprocessed for real, exactly like
    the Annotation stage's own "verify the real file, not a claim"
    resume check."""
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    first = run_existing_project(config)
    assert first.standardized == 2

    standardized_dir = project / "output" / "standardized"
    fna_files = list(standardized_dir.glob("*.fna"))
    assert len(fna_files) == 2
    fna_files[0].unlink()  # simulate one genome's real output vanishing

    real_process_genome = QCPipeline.process_genome
    reprocessed_ids: list[str] = []

    def spying_process_genome(self, genome):
        reprocessed_ids.append(genome.genome_id)
        return real_process_genome(self, genome)

    monkeypatch.setattr(QCPipeline, "process_genome", spying_process_genome)

    second = run_existing_project(config)

    assert len(reprocessed_ids) == 1  # only the one with missing output was redone
    assert second.standardized == 2
    assert len(list(standardized_dir.glob("*.fna"))) == 2  # the missing one is back


def test_runner_reuses_existing_annotation_across_separate_calls(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Phase-by-phase runs annotate in one call, then screen AMR/virulence/
    etc. in later calls without re-annotating (Bakta/Prokka would error on
    an --outdir they already own). reuse_existing_annotation must rebuild
    the same real gene catalog/functional annotation from the real output
    the first call already wrote to disk, without invoking the tool again."""
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    monkeypatch.setattr(runner_module, "execute_plan", _fake_execute_plan_writes_full_bakta_output)

    first = run_existing_project(config, annotation_tool="bakta", execute_annotation=True)
    assert first.annotation_success == 1
    assert first.gene_catalog_entries == 1

    def _fail_if_called(plan, timeout=None):
        raise AssertionError("execute_plan must not be called when reusing existing annotation")

    monkeypatch.setattr(runner_module, "execute_plan", _fail_if_called)

    second = run_existing_project(
        config,
        annotation_tool="bakta",
        execute_annotation=False,
        reuse_existing_annotation=True,
    )

    assert second.annotation_success == 1
    assert second.annotation_failed == 0
    assert second.gene_catalog_entries == 1
    assert second.functional_annotation_entries == 1

    catalog = project / "output" / "annotation" / "gene_catalog.tsv"
    catalog_lines = catalog.read_text(encoding="utf-8").splitlines()
    assert "nusB" in catalog_lines[1]


def test_runner_reuse_existing_annotation_reports_missing_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """If nothing was ever annotated for real, reuse must not fabricate a
    result -- it should report the genome as failed/missing, the same way
    a first, un-annotated call would."""
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def _fail_if_called(plan, timeout=None):
        raise AssertionError("execute_plan must not be called when reusing existing annotation")

    monkeypatch.setattr(runner_module, "execute_plan", _fail_if_called)

    result = run_existing_project(
        config,
        annotation_tool="bakta",
        execute_annotation=False,
        reuse_existing_annotation=True,
    )

    assert result.annotation_success == 0
    assert result.annotation_failed == 1
    assert result.gene_catalog_entries == 0


def test_runner_executes_amr_screen_and_writes_outputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    amr_tsv_header = (
        "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\t"
        "Scope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\t"
        "Reference sequence length\t% Coverage of reference\t% Identity to reference\t"
        "Alignment length\tClosest reference accession\tClosest reference name\n"
    )
    amr_tsv_row = (
        "prot1\tcontig1\t1\t100\t+\tblaX\tblaX protein\tcore\tAMR\tAMR\t"
        "BETA-LACTAM\tBETA-LACTAM\tBLASTX\t100\t100\t100.0\t99.0\t100\tACC1\tref\n"
    )

    def fake_execute_amr_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text(amr_tsv_header + amr_tsv_row, encoding="utf-8")
        return AMRScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_amr_screen", fake_execute_amr_screen)

    result = run_existing_project(config, execute_amr=True)

    assert result.amr_screened == 1
    assert result.amr_genes_found == 1

    amr_dir = project / "output" / "amr"
    assert (amr_dir / "amr_hits.tsv").exists()
    matrix_lines = (amr_dir / "amr_genotype_matrix.tsv").read_text(encoding="utf-8").splitlines()
    assert "blaX" in matrix_lines[0]
    report_lines = (amr_dir / "amr_report.tsv").read_text(encoding="utf-8").splitlines()
    assert "BETA-LACTAM" in report_lines[1]


def test_runner_executes_antimicrobial_peptide_screen(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_amp_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(plan.output_file, "wt", encoding="utf-8") as handle:
            handle.write(
                "# Macrel version 1.2\n"
                "Access\tSequence\tAMP_family\tAMP_probability\tHemolytic\tHemolytic_probability\n"
                "pep1\tMKKLL\tCDP\t0.97\tNonHemo\t0.03\n"
            )
        return AMPScreenResult(genome_id=plan.genome_id, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_amp_screen", fake_execute_amp_screen)

    result = run_existing_project(config, execute_antimicrobial_peptides=True)

    assert result.antimicrobial_peptides_screened == 1
    assert result.antimicrobial_peptide_candidates_found == 1
    assert result.antimicrobial_peptides_failed == 0

    amp_root = project / "output" / "antimicrobial_peptides"
    candidates = (amp_root / "amp_candidates.tsv").read_text(encoding="utf-8").splitlines()
    assert len(candidates) == 2
    assert "MKKLL" in candidates[1]
    summary = (amp_root / "amp_summary.tsv").read_text(encoding="utf-8").splitlines()
    assert summary[1].split("\t")[1] == "1"


def test_runner_writes_amr_association_when_phenotypes_given(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_amr_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("Protein id\tElement symbol\n", encoding="utf-8")
        return AMRScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_amr_screen", fake_execute_amr_screen)

    # standardized genome id for g1.fasta is derived by the standardization
    # step; discover it from the standardized output rather than assuming it.
    result = run_existing_project(config, execute_amr=False)
    standardized = list((project / "output" / "standardized").glob("*.fna"))
    genome_id = standardized[0].stem

    result = run_existing_project(
        config,
        execute_amr=True,
        amr_phenotypes={genome_id: True},
    )

    assert result.amr_screened == 1
    association_file = project / "output" / "amr" / "amr_phenotype_association.tsv"
    assert association_file.exists()


def test_runner_extended_amr_coverage_merges_card_and_mechanism_hits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\t"
            "ID=g1;locus_tag=g1;gene=hefA;product=efflux RND transporter outer membrane subunit\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_amr_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("Protein id\tElement symbol\n", encoding="utf-8")
        return AMRScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        header = "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n"
        row = "g.fna\tcontig1\t1\t100\t+\thp1181\t1-100/100\t===\t0/0\t100.0\t96.0\tcard\tACC1\tMFS efflux pump\tFLUOROQUINOLONE\n"
        plan.output_file.write_text(header + row, encoding="utf-8")
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_amr_screen", fake_execute_amr_screen)
    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_amr=True,
        amr_extra_abricate_databases=("card",),
    )

    assert result.amr_genes_found == 0
    assert result.amr_extended_hits_found == 1
    assert result.mechanism_hits_found == 1

    hits_file = (project / "output" / "amr" / "amr_hits.tsv").read_text(encoding="utf-8")
    assert "hp1181" in hits_file
    assert "ABRICATE:card" in hits_file

    mechanism_file = project / "output" / "amr" / "mechanism_hits.tsv"
    assert mechanism_file.exists()
    assert "efflux_pump" in mechanism_file.read_text(encoding="utf-8")


def test_runner_executes_virulence_and_pathogenicity_islands(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1\t99\t.\t+\t0\tID=g1;locus_tag=g1;gene=cagA;product=CagA\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.gbff").write_text("LOCUS       fake\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id,
            executed=True,
            returncode=0,
            stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        header = (
            "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t"
            "%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n"
        )
        product = (
            "(cagA) cag T4SS effector CagA "
            "[CagA (VF0059) - Effector delivery system (VFC0086)] [H. pylori]"
        )
        row = f"g.fna\tcontig1\t1\t100\t+\tcagA\t1-100/100\t===\t0/0\t100.0\t99.0\tvfdb\tACC1\t{product}\t\n"
        plan.output_file.write_text(header + row, encoding="utf-8")
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_islandpath(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("contig1\t1000\t5000\n", encoding="utf-8")
        return IslandPathResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)
    monkeypatch.setattr(runner_module, "execute_islandpath", fake_execute_islandpath)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_virulence=True,
    )

    assert result.virulence_screened == 1
    assert result.virulence_genes_found == 1
    assert result.pathogenicity_islands_found == 1

    virulence_dir = project / "output" / "virulence"
    hits_lines = (virulence_dir / "virulence_hits.tsv").read_text(encoding="utf-8").splitlines()
    assert "cagA" in hits_lines[1]

    matrix_lines = (virulence_dir / "virulence_gene_matrix.tsv").read_text(encoding="utf-8").splitlines()
    assert "cagA" in matrix_lines[0]

    islands_lines = (virulence_dir / "pathogenicity_islands.tsv").read_text(encoding="utf-8").splitlines()
    assert len(islands_lines) == 2  # header + 1 island

    assert (virulence_dir / "virulence_pairwise_similarity.tsv").exists()


def test_runner_writes_virulence_group_association_when_groups_given(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("GENE\tPRODUCT\t%COVERAGE\t%IDENTITY\n", encoding="utf-8")
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)

    result = run_existing_project(config, execute_virulence=False)
    standardized = list((project / "output" / "standardized").glob("*.fna"))
    genome_id = standardized[0].stem

    result = run_existing_project(
        config,
        execute_virulence=True,
        virulence_groups={genome_id: True},
    )

    assert result.virulence_screened == 1
    association_file = project / "output" / "virulence" / "virulence_group_association.tsv"
    assert association_file.exists()


def test_runner_executes_toxin_antitoxin_and_writes_outputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    fake_db_path = tmp_path / "fake_tadb_db"

    def fake_prepare_reference_database(config):
        return fake_db_path

    def fake_execute_ta_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        toxin_row = "\t".join(
            ["contig1", "toxin|type_II|1|x", "95.0", "100", "0", "0", "100", "200", "1", "100", "1e-50", "200"]
        )
        antitoxin_row = "\t".join(
            ["contig1", "antitoxin|type_II|2|y", "95.0", "100", "0", "0", "210", "300", "1", "100", "1e-50", "200"]
        )
        plan.output_file.write_text(toxin_row + "\n" + antitoxin_row + "\n", encoding="utf-8")
        return TAScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "prepare_reference_database", fake_prepare_reference_database)
    monkeypatch.setattr(runner_module, "execute_ta_screen", fake_execute_ta_screen)

    result = run_existing_project(config, execute_toxin_antitoxin=True)

    assert result.ta_screened == 1
    assert result.ta_pairs_found == 1

    ta_dir = project / "output" / "toxin_antitoxin"
    assert (ta_dir / "ta_hits.tsv").exists()
    pairs_lines = (ta_dir / "ta_pairs.tsv").read_text(encoding="utf-8").splitlines()
    assert len(pairs_lines) == 2  # header + 1 pair
    matrix_lines = (ta_dir / "ta_matrix.tsv").read_text(encoding="utf-8").splitlines()
    assert "type_II" in matrix_lines[0]


def test_runner_writes_ta_group_association_when_groups_given(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    fake_db_path = tmp_path / "fake_tadb_db"

    def fake_prepare_reference_database(config):
        return fake_db_path

    def fake_execute_ta_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("", encoding="utf-8")
        return TAScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "prepare_reference_database", fake_prepare_reference_database)
    monkeypatch.setattr(runner_module, "execute_ta_screen", fake_execute_ta_screen)

    result = run_existing_project(config, execute_toxin_antitoxin=False)
    standardized = list((project / "output" / "standardized").glob("*.fna"))
    genome_id = standardized[0].stem

    result = run_existing_project(
        config,
        execute_toxin_antitoxin=True,
        ta_groups={genome_id: True},
    )

    assert result.ta_screened == 1
    association_file = project / "output" / "toxin_antitoxin" / "ta_group_association.tsv"
    assert association_file.exists()


def test_runner_runs_pfam_ta_layer_when_annotation_available(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1000\t1300\t.\t+\t0\tID=g1;locus_tag=g1;gene=yafQ;product=toxin\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.faa").write_text(">g1\nMK\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id, executed=True, returncode=0, stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_prepare_reference_database(config):
        return tmp_path / "fake_tadb_db"

    def fake_execute_ta_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("", encoding="utf-8")
        return TAScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_extract_ta_hmm_subset(pfam_db, output_dir, conda_env=None):
        return tmp_path / "fake_ta_pfam.hmm"

    def fake_execute_pfam_ta_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        line = (
            "YafQ_toxin           PF15738.11    88 g1                   -            105"
            "   1.1e-31  108.5   0.1   1   1   3.2e-32   1e-28  90.6   0.1     1    88"
            "     3    91     3    91 0.98 YafQ-like toxin"
        )
        plan.output_file.write_text(line + "\n", encoding="utf-8")
        return PfamTAScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "prepare_reference_database", fake_prepare_reference_database)
    monkeypatch.setattr(runner_module, "execute_ta_screen", fake_execute_ta_screen)
    monkeypatch.setattr(runner_module, "extract_ta_hmm_subset", fake_extract_ta_hmm_subset)
    monkeypatch.setattr(runner_module, "execute_pfam_ta_screen", fake_execute_pfam_ta_screen)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_toxin_antitoxin=True,
        ta_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.ta_screened == 1

    hits_file = project / "output" / "toxin_antitoxin" / "ta_hits.tsv"
    lines = hits_file.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2  # header + 1 pfam-sourced hit
    assert "pfam_hmm" in lines[1]
    assert "1000" in lines[1] and "1300" in lines[1]  # coordinates joined from gene catalog


def test_runner_skips_pfam_ta_layer_without_annotation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_prepare_reference_database(config):
        return tmp_path / "fake_tadb_db"

    def fake_execute_ta_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("", encoding="utf-8")
        return TAScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Pfam layer should not run without annotation output")

    monkeypatch.setattr(runner_module, "prepare_reference_database", fake_prepare_reference_database)
    monkeypatch.setattr(runner_module, "execute_ta_screen", fake_execute_ta_screen)
    monkeypatch.setattr(runner_module, "extract_ta_hmm_subset", fail_if_called)

    result = run_existing_project(
        config,
        execute_annotation=False,
        execute_toxin_antitoxin=True,
        ta_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.ta_screened == 1


def test_runner_runs_defense_systems_with_crispr_and_cas_hits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1000\t1300\t.\t+\t0\tID=g1;locus_tag=g1;gene=cas9;product=Cas9\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.faa").write_text(">g1\nMK\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id, executed=True, returncode=0, stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_minced(plan, timeout=None):
        plan.gff_output.parent.mkdir(parents=True, exist_ok=True)
        plan.gff_output.write_text(
            "##gff-version 3\n"
            "contig1\tminced:0.4.2\trepeat_region\t10\t100\t3\t.\t.\t"
            "ID=CRISPR1;rpt_type=direct;rpt_family=CRISPR;rpt_unit_seq=ACGTACGTACGTACGTACGTACGT\n",
            encoding="utf-8",
        )
        return MincedResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_extract_hmm_subset(pfam_db, domain_names, output_dir, subset_name, conda_env=None):
        return tmp_path / f"fake_{subset_name}.hmm"

    def fake_execute_hmmscan(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        if "cas" in plan.output_file.name:
            line = (
                "Cas9_RuvC            PF22702.2    88 g1                   -            105"
                "   1.1e-31  108.5   0.1   1   1   3.2e-32   1e-28  90.6   0.1     1    88"
                "     3    91     3    91 0.98 Cas9 RuvC domain"
            )
            plan.output_file.write_text(line + "\n", encoding="utf-8")
        else:
            plan.output_file.write_text("", encoding="utf-8")
        return HmmScanResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_minced", fake_execute_minced)
    monkeypatch.setattr(runner_module, "extract_hmm_subset", fake_extract_hmm_subset)
    monkeypatch.setattr(runner_module, "execute_hmmscan", fake_execute_hmmscan)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_defense=True,
        defense_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.crispr_arrays_found == 1
    assert result.cas_genomes_with_hits == 1
    assert result.rm_genomes_with_hits == 0

    defense_dir = project / "output" / "defense"
    arrays_lines = (defense_dir / "crispr_arrays.tsv").read_text(encoding="utf-8").splitlines()
    assert len(arrays_lines) == 2  # header + 1 array

    matrix_lines = (defense_dir / "defense_matrix.tsv").read_text(encoding="utf-8").splitlines()
    assert "crispr_array" in matrix_lines[0]
    assert "cas_type_II" in matrix_lines[0]

    report_lines = (defense_dir / "defense_report.tsv").read_text(encoding="utf-8").splitlines()
    assert report_lines[1].split("\t")[1] == "1"  # crispr_arrays count
    assert "type_II" in report_lines[1]


def test_runner_defense_skips_pfam_layer_without_annotation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_minced(plan, timeout=None):
        plan.gff_output.parent.mkdir(parents=True, exist_ok=True)
        plan.gff_output.write_text("##gff-version 3\n", encoding="utf-8")
        return MincedResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Cas/R-M Pfam layer should not run without annotation output")

    monkeypatch.setattr(runner_module, "execute_minced", fake_execute_minced)
    monkeypatch.setattr(runner_module, "extract_hmm_subset", fail_if_called)

    result = run_existing_project(
        config,
        execute_annotation=False,
        execute_defense=True,
        defense_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.crispr_arrays_found == 0
    assert result.cas_genomes_with_hits == 0


def test_runner_runs_mobile_elements_with_plasmid_and_is_hits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1000\t1300\t.\t+\t0\tID=g1;locus_tag=g1;gene=tnpA;product=Transposase\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.faa").write_text(">g1\nMK\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id, executed=True, returncode=0, stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text(
            "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n"
            "g.fna\tcontig1\t1\t100\t+\tIncFIB_1\t1-100/100\t===\t0/0\t100.00\t99.0\tplasmidfinder\tACC1\tIncFIB_1__ACC1\t\n",
            encoding="utf-8",
        )
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_extract_hmm_subset(pfam_db, domain_names, output_dir, subset_name, conda_env=None):
        return tmp_path / f"fake_{subset_name}.hmm"

    def fake_execute_hmmscan(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        if plan.output_file.name.endswith(".is.domtblout"):
            line = (
                "DDE_Tnp_1            PF03400.19    88 g1                   -            105"
                "   1.1e-31  108.5   0.1   1   1   3.2e-32   1e-20  90.6   0.1     1    88"
                "     3    91     3    91 0.98 Transposase"
            )
            plan.output_file.write_text(line + "\n", encoding="utf-8")
        else:
            plan.output_file.write_text("", encoding="utf-8")
        return HmmScanResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)
    monkeypatch.setattr(runner_module, "extract_hmm_subset", fake_extract_hmm_subset)
    monkeypatch.setattr(runner_module, "execute_hmmscan", fake_execute_hmmscan)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_mobile_elements=True,
        mge_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.plasmid_genomes_found == 1
    assert result.is_genomes_with_hits == 1
    assert result.prophage_genomes_with_hits == 0

    mge_dir = project / "output" / "mobile_elements"
    hits_lines = (mge_dir / "plasmid_hits.tsv").read_text(encoding="utf-8").splitlines()
    assert "IncFIB_1" in hits_lines[1]

    matrix_lines = (mge_dir / "mobile_element_matrix.tsv").read_text(encoding="utf-8").splitlines()
    assert "plasmid" in matrix_lines[0]
    assert "is_element" in matrix_lines[0]

    report_lines = (mge_dir / "mobile_element_report.tsv").read_text(encoding="utf-8").splitlines()
    assert "IncFIB_1" in report_lines[1]


def test_runner_mobile_elements_skips_pfam_layer_without_annotation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text(
            "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n",
            encoding="utf-8",
        )
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("IS/prophage Pfam layer should not run without annotation output")

    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)
    monkeypatch.setattr(runner_module, "extract_hmm_subset", fail_if_called)

    result = run_existing_project(
        config,
        execute_annotation=False,
        execute_mobile_elements=True,
        mge_pfam_db=tmp_path / "pfam.h3m",
    )

    assert result.plasmid_genomes_found == 0
    assert result.is_genomes_with_hits == 0


def test_runner_runs_typing_and_writes_calls(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_mlst(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text(
            "genome.fna\thelicobacter\t3033\tatpA(2568)\tefp(53)\n", encoding="utf-8"
        )
        return MLSTResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_mlst", fake_execute_mlst)

    result = run_existing_project(config, execute_typing=True)

    assert result.typing_screened == 1
    assert result.mlst_calls_found == 1
    assert result.typing_qc_pass == 1
    assert result.typing_qc_fail == 0

    calls_file = project / "output" / "typing" / "mlst_calls.tsv"
    lines = calls_file.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "scheme", "st", "alleles"]
    assert "helicobacter" in lines[1]
    assert "3033" in lines[1]


def test_runner_typing_flags_no_scheme_match(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_mlst(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("genome.fna\t-\t-\n", encoding="utf-8")
        return MLSTResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_mlst", fake_execute_mlst)

    result = run_existing_project(config, execute_typing=True)

    assert result.typing_screened == 1
    assert result.mlst_calls_found == 0
    assert result.typing_qc_pass == 0
    assert result.typing_qc_fail == 1


def _write_two_genome_project(project: Path) -> Path:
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
        (genomes / name).write_text(f">{name}\nATGCGCATGCGCATGCGC\n", encoding="utf-8")
    return config


def test_runner_runs_variant_calling_against_first_genome_as_reference(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "DateTime\t2026-09-12T00:00:00\n"
            "Reference\t/fake/ref.fna\n"
            "ReferenceSize\t18\n"
            "Software\tsnippy 4.6.0\n"
            "Variant-SNP\t3\n"
            "VariantTotal\t3\n",
            encoding="utf-8",
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g2\t18\t15\t3\t3\t0\t0\t0\n"
            "Reference\t18\t18\t0\t0\t0\t0\t0\n",
            encoding="utf-8",
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)

    result = run_existing_project(config, execute_variants=True)

    assert result.variants_screened == 1
    assert result.variants_found == 3
    assert result.core_genome_genomes == 2
    assert result.variant_qc_pass == 1
    assert result.variant_qc_fail == 0

    summary_file = project / "output" / "variants" / "variant_summary.tsv"
    summary_lines = summary_file.read_text(encoding="utf-8").splitlines()
    assert summary_lines[0].split("\t")[0] == "genome_id"
    assert summary_lines[1].startswith("g2")

    core_file = project / "output" / "variants" / "core_genome_stats.tsv"
    core_lines = core_file.read_text(encoding="utf-8").splitlines()
    assert core_lines[0].split("\t") == [
        "genome_id", "length", "aligned", "unaligned", "variant", "het", "masked", "lowcov",
    ]
    assert len(core_lines) == 3  # header + g2 + Reference


def test_runner_variant_calling_skipped_with_single_genome(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_variants=True)

    assert result.variants_screened == 0
    assert result.core_genome_genomes == 0
    assert not (project / "output" / "variants").exists()


def test_runner_variant_calling_respects_explicit_reference_genome_id(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    seen_query_genomes = []

    def fake_execute_snippy(plan, timeout=None):
        seen_query_genomes.append(plan.genome_id)
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g1\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)

    result = run_existing_project(config, execute_variants=True, reference_genome_id="g2")

    assert seen_query_genomes == ["g1"]
    assert result.variants_screened == 1


def test_runner_scopes_core_genome_merge_via_variants_core_genome_ids(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Per-genome snippy runs for every accepted genome (real, embarrassingly
    parallel), but snippy-core's merge -- a real joint operation whose real
    cost grows with genome count -- can be scoped to a smaller, caller-chosen
    subset via variants_core_genome_ids, without dropping the other genomes'
    real per-genome variant calls."""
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
    for name in ("ref.fasta", "g1.fasta", "g2.fasta"):
        (genomes / name).write_text(f">{name}\nATGCGCATGCGCATGCGC\n", encoding="utf-8")

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    seen_core_genome_dirs = []

    def fake_execute_snippy_core(plan, timeout=None):
        seen_core_genome_dirs.extend(plan.genome_dirs)
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g1\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)

    result = run_existing_project(
        config,
        execute_variants=True,
        reference_genome_id="ref",
        variants_core_genome_ids=("g1",),
    )

    # both g1 and g2 still get a real per-genome snippy call
    assert result.variants_screened == 2
    # but only g1's directory feeds the snippy-core merge
    assert len(seen_core_genome_dirs) == 1
    assert seen_core_genome_dirs[0].name == "g1"


def test_runner_builds_phylogeny_from_core_alignment(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g2\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        (plan.output_dir / f"{plan.prefix}.aln").write_text(
            ">g2\nATGCGCATGCGCATGCGC\n>Reference\nATGCGCATGCGCATGCGC\n", encoding="utf-8"
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    def fake_execute_iqtree(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.treefile").write_text(
            "(g2:0.1,Reference:0.1);", encoding="utf-8"
        )
        (plan.output_dir / f"{plan.prefix}.iqtree").write_text(
            "Best-fit model according to BIC: TVM+ASC\n", encoding="utf-8"
        )
        return IQTreeResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)
    monkeypatch.setattr(runner_module, "execute_iqtree", fake_execute_iqtree)

    result = run_existing_project(
        config, execute_variants=True, execute_phylogeny=True,
        lineage_distance_threshold=10.0, cluster_distance_threshold=0.1,
    )

    assert result.phylogeny_built is True
    assert result.phylogeny_taxa == 2
    assert result.lineages_assigned == 2
    assert result.clusters_assigned == 2
    assert result.phylogeny_qc_passed is True

    lineage_file = project / "output" / "phylogeny" / "lineage_assignments.tsv"
    lines = lineage_file.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "lineage_id", "cluster_id"]
    assert len(lines) == 3  # header + 2 genomes


def test_runner_phylogeny_skipped_without_core_alignment(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_phylogeny=True)

    assert result.phylogeny_built is False
    assert not (project / "output" / "phylogeny").exists()


def test_runner_reuses_existing_variants_for_phylogeny_across_separate_calls(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Same phase-by-phase pattern as annotation reuse: variant calling
    (snippy) runs for real in one call and writes core.aln to disk; a
    later, separate call can build phylogeny from it via
    reuse_existing_variants without re-running snippy over every genome."""
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g2\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        (plan.output_dir / f"{plan.prefix}.aln").write_text(
            ">g2\nATGCGCATGCGCATGCGC\n>Reference\nATGCGCATGCGCATGCGC\n", encoding="utf-8"
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    def fake_execute_iqtree(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.treefile").write_text(
            "(g2:0.1,Reference:0.1);", encoding="utf-8"
        )
        (plan.output_dir / f"{plan.prefix}.iqtree").write_text(
            "Best-fit model according to BIC: TVM+ASC\n", encoding="utf-8"
        )
        return IQTreeResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)

    first = run_existing_project(config, execute_variants=True)
    assert first.core_genome_genomes == 1
    assert (project / "output" / "variants" / "core" / "core.aln").is_file()

    def _fail_if_snippy_called(plan, timeout=None):
        raise AssertionError("snippy must not be re-run when reusing existing variants")

    monkeypatch.setattr(runner_module, "execute_snippy", _fail_if_snippy_called)
    monkeypatch.setattr(runner_module, "execute_snippy_core", _fail_if_snippy_called)
    monkeypatch.setattr(runner_module, "execute_iqtree", fake_execute_iqtree)

    second = run_existing_project(
        config,
        reuse_existing_variants=True,
        execute_phylogeny=True,
        lineage_distance_threshold=10.0,
        cluster_distance_threshold=0.1,
    )

    assert second.phylogeny_built is True
    assert second.phylogeny_taxa == 2
    assert second.lineages_assigned == 2


def test_runner_reuse_existing_variants_without_prior_run_skips_phylogeny(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, reuse_existing_variants=True, execute_phylogeny=True)

    assert result.phylogeny_built is False


def test_runner_phylogeny_use_snp_sites_reduces_alignment_and_sets_fconst(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """phylogeny_use_snp_sites must hand IQ-TREE the real SNP-only
    alignment snp-sites produced (not the full core.aln) and pass its
    real invariant-site counts through -fconst, not a guessed value."""
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g2\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        (plan.output_dir / f"{plan.prefix}.aln").write_text(
            ">g2\nATGCGCATGCGCATGCGC\n>Reference\nATGCGCATGCGCATGCGC\n", encoding="utf-8"
        )
        (plan.output_dir / f"{plan.prefix}.full.aln").write_text(
            ">g2\nATGCGCATGCGCATGCGC\n>Reference\nATGCGCATGCGCATGCGC\n", encoding="utf-8"
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    seen_snp_sites_inputs = []

    def fake_execute_snp_sites(plan, timeout=None):
        seen_snp_sites_inputs.append(plan.snp_command[-1])
        plan.snp_alignment_file.parent.mkdir(parents=True, exist_ok=True)
        plan.snp_alignment_file.write_text(">g2\nAT\n>Reference\nAT\n", encoding="utf-8")
        plan.constant_sites_file.write_text("5,4,4,5\n", encoding="utf-8")
        return SnpSitesResult(executed=True, snp_returncode=0, constant_sites_returncode=0, stderr="")

    seen_iqtree_alignments = []

    def fake_execute_iqtree(plan, timeout=None):
        seen_iqtree_alignments.append(plan.alignment)
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.treefile").write_text(
            "(g2:0.1,Reference:0.1);", encoding="utf-8"
        )
        (plan.output_dir / f"{plan.prefix}.iqtree").write_text(
            "Best-fit model according to BIC: TVM+ASC\n", encoding="utf-8"
        )
        return IQTreeResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)
    monkeypatch.setattr(runner_module, "execute_snp_sites", fake_execute_snp_sites)
    monkeypatch.setattr(runner_module, "execute_iqtree", fake_execute_iqtree)

    result = run_existing_project(
        config, execute_variants=True, execute_phylogeny=True, phylogeny_use_snp_sites=True,
    )

    assert result.phylogeny_built is True
    assert len(seen_iqtree_alignments) == 1
    assert seen_iqtree_alignments[0].name == "core.snp_sites.aln"
    # core.aln is SNP-only already; invariant-site counts must come from core.full.aln.
    assert Path(seen_snp_sites_inputs[0]).name == "core.full.aln"
    assert (project / "output" / "variants" / "core" / "core.snp_sites.aln").is_file()


def test_runner_runs_plasmid_hgt_analysis(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            "contig1\tprodigal\tCDS\t1\t20\t.\t+\t0\tID=g1;locus_tag=g1;gene=tnpA;product=Transposase\n"
            "contig2\tprodigal\tCDS\t1\t20\t.\t+\t0\tID=g2;locus_tag=g2;gene=dnaA;product=Chromosomal replication\n"
            "##FASTA\n>contig1\nACGT\n>contig2\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.faa").write_text(">g1\nMK\n>g2\nMK\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id, executed=True, returncode=0, stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_abricate_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        if plan.output_file.name.endswith(".plasmidfinder.tsv"):
            plan.output_file.write_text(
                "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n"
                "g.fna\tcontig1\t1\t100\t+\tIncFIB_1\t1-100/100\t===\t0/0\t100.00\t99.0\tplasmidfinder\tACC1\tIncFIB_1__ACC1\t\n",
                encoding="utf-8",
            )
        else:
            plan.output_file.write_text(
                "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n",
                encoding="utf-8",
            )
        return AbricateScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_extract_hmm_subset(pfam_db, domain_names, output_dir, subset_name, conda_env=None):
        return tmp_path / f"fake_{subset_name}.hmm"

    def fake_execute_hmmscan(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        plan.output_file.write_text("", encoding="utf-8")
        return HmmScanResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_abricate_screen", fake_execute_abricate_screen)
    monkeypatch.setattr(runner_module, "extract_hmm_subset", fake_extract_hmm_subset)
    monkeypatch.setattr(runner_module, "execute_hmmscan", fake_execute_hmmscan)

    result = run_existing_project(
        config,
        execute_annotation=True,
        execute_mobile_elements=True,
        mge_pfam_db=tmp_path / "pfam.h3m",
        execute_plasmid_hgt=True,
    )

    assert result.plasmid_classified_genomes == 1
    assert result.plasmid_borne_genes_found == 1
    assert result.plasmid_network_edges == 0

    plasmid_hgt_dir = project / "output" / "plasmid_hgt"
    classification_lines = (plasmid_hgt_dir / "plasmid_classification.tsv").read_text(encoding="utf-8").splitlines()
    assert "IncFIB_1" in classification_lines[1]

    association_lines = (plasmid_hgt_dir / "plasmid_gene_association.tsv").read_text(encoding="utf-8").splitlines()
    plasmid_borne_rows = [line for line in association_lines[1:] if line.endswith("True")]
    assert len(plasmid_borne_rows) == 1
    assert "g1" in plasmid_borne_rows[0]


def test_runner_plasmid_hgt_skipped_without_plasmid_hits(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_plasmid_hgt=True)

    assert result.plasmid_classified_genomes == 0
    assert not (project / "output" / "plasmid_hgt").exists()


def test_runner_runs_genomic_epidemiology(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_snippy(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "snps.txt").write_text(
            "Reference\t/fake/ref.fna\nVariant-SNP\t1\nVariantTotal\t1\n", encoding="utf-8"
        )
        return SnippyResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    def fake_execute_snippy_core(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.txt").write_text(
            "ID\tLENGTH\tALIGNED\tUNALIGNED\tVARIANT\tHET\tMASKED\tLOWCOV\n"
            "g2\t18\t18\t0\t1\t0\t0\t0\n",
            encoding="utf-8",
        )
        (plan.output_dir / f"{plan.prefix}.aln").write_text(
            ">g2\nATGCGCATGCGCATGCGC\n>Reference\nATGCGCATGCGCATGCGC\n", encoding="utf-8"
        )
        return SnippyCoreResult(executed=True, returncode=0, stderr="")

    def fake_execute_iqtree(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / f"{plan.prefix}.treefile").write_text(
            "(g2:0.1,Reference:0.1);", encoding="utf-8"
        )
        (plan.output_dir / f"{plan.prefix}.iqtree").write_text(
            "Best-fit model according to BIC: TVM+ASC\n", encoding="utf-8"
        )
        return IQTreeResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_snippy", fake_execute_snippy)
    monkeypatch.setattr(runner_module, "execute_snippy_core", fake_execute_snippy_core)
    monkeypatch.setattr(runner_module, "execute_iqtree", fake_execute_iqtree)

    result = run_existing_project(
        config, execute_variants=True, execute_phylogeny=True, execute_epidemiology=True,
        epi_metadata={
            "g2": {"collection_date": "2015", "geo_location": "Iran: Tehran"},
            "Reference": {"collection_date": "2016", "geo_location": "Iran: Shiraz"},
        },
    )

    assert result.epi_genomes_dated == 2
    assert result.transmission_candidates_found == 1
    assert result.root_to_tip_r_squared is not None

    epi_dir = project / "output" / "epidemiology"
    report_lines = (epi_dir / "epidemiology_report.tsv").read_text(encoding="utf-8").splitlines()
    assert report_lines[0].split("\t") == [
        "genome_id", "lineage_id", "cluster_id", "collection_date", "geo_location", "root_to_tip_distance",
    ]
    assert len(report_lines) == 3  # header + g2 + Reference

    transmission_lines = (epi_dir / "transmission_candidates.tsv").read_text(encoding="utf-8").splitlines()
    assert len(transmission_lines) == 2  # header + 1 pair


def test_runner_epidemiology_skipped_without_tree(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_epidemiology=True)

    assert result.epi_genomes_dated == 0
    assert not (project / "output" / "epidemiology").exists()


def test_runner_runs_pangenomics(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    def fake_execute_plan(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "genome.gff3").write_text(
            "##gff-version 3\n"
            f"contig1\tprodigal\tCDS\t1\t20\t.\t+\t0\tID={plan.genome_id}_1;locus_tag={plan.genome_id}_1;product=X\n"
            "##FASTA\n>contig1\nACGT\n",
            encoding="utf-8",
        )
        (plan.output_dir / "genome.faa").write_text(">g1\nMK\n", encoding="utf-8")
        return AnnotationRunResult(
            genome_id=plan.genome_id, executed=True, returncode=0, stderr="",
            validation=AnnotationValidationResult(plan.genome_id, valid=True, missing_files=()),
        )

    def fake_execute_panaroo(plan, timeout=None):
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        (plan.output_dir / "summary_statistics.txt").write_text(
            "Core genes\t(99% <= strains <= 100%)\t2\n"
            "Soft core genes\t(95% <= strains < 99%)\t0\n"
            "Shell genes\t(15% <= strains < 95%)\t0\n"
            "Cloud genes\t(0% <= strains < 15%)\t0\n"
            "Total genes\t(0% <= strains <= 100%)\t2",
            encoding="utf-8",
        )
        (plan.output_dir / "gene_presence_absence.Rtab").write_text(
            "Gene\tg1\tg2\ngeneA\t1\t1\ngeneB\t1\t0\n", encoding="utf-8",
        )
        return PanarooResult(executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_plan", fake_execute_plan)
    monkeypatch.setattr(runner_module, "execute_panaroo", fake_execute_panaroo)

    result = run_existing_project(config, execute_annotation=True, execute_pangenomics=True)

    assert result.pangenome_genomes == 2
    assert result.core_genes_found == 2
    assert result.unique_genes_found == 1

    pangenomics_dir = project / "output" / "pangenomics"
    stats_lines = (pangenomics_dir / "pangenome_stats.tsv").read_text(encoding="utf-8").splitlines()
    assert stats_lines[1].split("\t")[0] == "2"

    svg_content = (pangenomics_dir / "pangenome_stats.svg").read_text(encoding="utf-8")
    assert svg_content.startswith("<svg")

    unique_lines = (pangenomics_dir / "unique_genes.tsv").read_text(encoding="utf-8").splitlines()
    assert unique_lines[1] == "geneB\tg1"


def test_runner_pangenomics_skipped_with_fewer_than_two_annotated_genomes(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_pangenomics=True)

    assert result.pangenome_genomes == 0
    assert not (project / "output" / "pangenomics").exists()


def test_runner_runs_pfge_simulation_on_complete_genome(tmp_path: Path):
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
    # Real header wording (see modules.qc.assembly_classification) so
    # this genome is classified "complete" -> digested as circular.
    # Real NotI site (GCGGCCGC) embedded once -> one circular cut yields
    # exactly one fragment covering the whole sequence.
    sequence = "ATGC" * 10 + "GCGGCCGC" + "ATGC" * 10
    (genomes / "g1.fasta").write_text(
        f">g1.fasta Some organism, complete genome\n{sequence}\n", encoding="utf-8",
    )

    result = run_existing_project(config, execute_pfge=True, pfge_enzymes=("NotI",))

    assert result.pfge_genomes_digested == 1
    assert result.pfge_fragments_found == 1
    assert result.pfge_pattern_groups_found == 1
    assert result.pfge_gel_images_written == 1

    fragments_file = project / "output" / "pfge" / "pfge_fragments.tsv"
    lines = fragments_file.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "enzyme", "fragment_count", "fragment_lengths_bp"]
    assert lines[1].startswith("g1\tNotI\t1\t")
    assert lines[1].endswith(str(len(sequence)))

    pattern_groups_file = project / "output" / "pfge" / "pattern_groups_NotI.tsv"
    assert pattern_groups_file.is_file()
    assert "g1" in pattern_groups_file.read_text(encoding="utf-8")

    gel_file = project / "output" / "pfge" / "gel_NotI_batch1.svg"
    assert gel_file.is_file()
    assert gel_file.read_text(encoding="utf-8").startswith("<svg")


def test_runner_pfge_skipped_without_enzymes(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config, execute_pfge=True)

    assert result.pfge_genomes_digested == 0
    assert not (project / "output" / "pfge").exists()


def test_runner_runs_comparative_association_across_layers(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    amr_tsv_header = (
        "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\t"
        "Scope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\t"
        "Reference sequence length\t% Coverage of reference\t% Identity to reference\t"
        "Alignment length\tClosest reference accession\tClosest reference name\n"
    )
    amr_row = (
        "prot1\tcontig1\t1\t100\t+\tblaX\tblaX protein\tcore\tAMR\tAMR\t"
        "BETA-LACTAM\tBETA-LACTAM\tBLASTX\t100\t100\t100.0\t99.0\t100\tACC1\tref\n"
    )

    def fake_execute_amr_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        # blaX only in g1 (matches comparison group "resistant" = {g1: True, g2: False}).
        if plan.genome_id == "g1":
            plan.output_file.write_text(amr_tsv_header + amr_row, encoding="utf-8")
        else:
            plan.output_file.write_text(amr_tsv_header, encoding="utf-8")
        return AMRScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_amr_screen", fake_execute_amr_screen)

    result = run_existing_project(
        config,
        execute_amr=True,
        comparison_groups={"resistant": {"g1": True, "g2": False}},
        stratify_by={"g1": "lineageA", "g2": "lineageA"},
    )

    assert result.comparative_associations_found == 1  # one AMR feature (blaX) tested
    assert result.stratified_associations_found == 1

    comparative_dir = project / "output" / "comparative"
    assoc_lines = (comparative_dir / "resistant__amr_association.tsv").read_text(encoding="utf-8").splitlines()
    assert assoc_lines[1].startswith("blaX\t1\t0\t0\t1")  # present_in_group=1, present_outside=0

    corrected_lines = (comparative_dir / "multiple_testing_correction.tsv").read_text(encoding="utf-8").splitlines()
    assert corrected_lines[0].split("\t") == ["label", "p_value", "bonferroni", "benjamini_hochberg"]
    assert len(corrected_lines) == 2  # header + 1 tested feature

    stratified_lines = (comparative_dir / "resistant__amr_stratified.tsv").read_text(encoding="utf-8").splitlines()
    assert stratified_lines[0].split("\t") == ["feature", "pooled_odds_ratio", "chi_square", "p_value", "strata_used"]


def test_runner_comparative_association_skipped_without_comparison_groups(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config)

    assert result.comparative_associations_found == 0
    assert not (project / "output" / "comparative").exists()


def test_runner_runs_integrated_analysis_reading_real_amr_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    project = tmp_path / "demo"
    config = _write_two_genome_project(project)

    amr_tsv_header = (
        "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\t"
        "Scope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\t"
        "Reference sequence length\t% Coverage of reference\t% Identity to reference\t"
        "Alignment length\tClosest reference accession\tClosest reference name\n"
    )
    amr_row = (
        "prot1\tcontig1\t1\t100\t+\tblaX\tblaX protein\tcore\tAMR\tAMR\t"
        "BETA-LACTAM\tBETA-LACTAM\tBLASTX\t100\t100\t100.0\t99.0\t100\tACC1\tref\n"
    )

    def fake_execute_amr_screen(plan, timeout=None):
        plan.output_file.parent.mkdir(parents=True, exist_ok=True)
        if plan.genome_id == "g1":
            plan.output_file.write_text(amr_tsv_header + amr_row, encoding="utf-8")
        else:
            plan.output_file.write_text(amr_tsv_header, encoding="utf-8")
        return AMRScreenResult(genome_id=plan.genome_id, executed=True, returncode=0, stderr="")

    monkeypatch.setattr(runner_module, "execute_amr_screen", fake_execute_amr_screen)

    result = run_existing_project(config, execute_amr=True, execute_integration=True)

    assert result.integrated_genomes == 2
    assert result.cross_layer_associations_tested == 21  # C(7,2) real layer pairs

    integration_dir = project / "output" / "integration"
    rows = (integration_dir / "integrated_genome_data.tsv").read_text(encoding="utf-8").splitlines()
    assert rows[0].split("\t")[:2] == ["genome_id", "amr_gene_count"]
    g1_row = next(line for line in rows[1:] if line.startswith("g1\t"))
    assert g1_row.split("\t")[1] == "1"
    g2_row = next(line for line in rows[1:] if line.startswith("g2\t"))
    assert g2_row.split("\t")[1] == "0"

    cross_layer_file = integration_dir / "cross_layer_associations.tsv"
    assert cross_layer_file.is_file()

    report_text = (integration_dir / "interpretation_report.txt").read_text(encoding="utf-8")
    assert "2 genome(s)" in report_text
    assert "AMR genes present in: 1/2" in report_text


def test_runner_integration_skipped_by_default(tmp_path: Path):
    project = tmp_path / "demo"
    config = _write_minimal_project(project)

    result = run_existing_project(config)

    assert result.integrated_genomes == 0
    assert not (project / "output" / "integration").exists()
