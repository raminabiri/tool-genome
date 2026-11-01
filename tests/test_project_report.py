from pathlib import Path

import yaml

from modules.download.biosample_metadata import write_biosample_metadata
from modules.download.manifest import record_download
from modules.project_report import collect_report_data, write_narrative_report


def _make_project(tmp_path: Path, name: str = "demo") -> Path:
    project_root = tmp_path / name
    (project_root / "input" / "genomes").mkdir(parents=True)
    (project_root / "config").mkdir(parents=True)
    (project_root / "config" / "project.yaml").write_text(
        yaml.safe_dump({"project": {"name": name, "organism": "Test organism"}}), encoding="utf-8"
    )
    return project_root


def test_collect_report_data_empty_project(tmp_path: Path):
    project_root = _make_project(tmp_path)
    data = collect_report_data(project_root)

    assert data.project_name == "demo"
    assert data.organism == "Test organism"
    assert data.discovered_genome_count == 0
    assert data.duplicate_count == 0
    assert data.remaining_genome_count == 0
    assert data.download_counts == {}
    assert data.biosample_with_date == 0
    assert data.biosample_with_geo == 0
    assert len(data.phases) == 16
    assert all(not phase.done for phase in data.phases)
    assert all(phase.output_files == () for phase in data.phases)


def test_collect_report_data_counts_real_genomes_and_gca_gcf_duplicates(tmp_path: Path):
    project_root = _make_project(tmp_path)
    genome_dir = project_root / "input" / "genomes"
    (genome_dir / "GCA_000234645.4_ASM23464v4_genomic.fna").write_text(">seq\nACGT\n")
    (genome_dir / "GCF_000234645.4_ASM23464v4_genomic.fna").write_text(">seq\nACGT\n")  # same real assembly, paired
    (genome_dir / "GCA_000999999.1_other_genomic.fna").write_text(">seq\nACGT\n")

    data = collect_report_data(project_root)
    assert data.discovered_genome_count == 3
    assert data.duplicate_count == 1  # the GCA/GCF pair collapses to 1
    assert data.remaining_genome_count == 2


def test_collect_report_data_reads_real_download_manifest(tmp_path: Path):
    project_root = _make_project(tmp_path)
    genome_dir = project_root / "input" / "genomes"
    record_download(genome_dir, "ncbi", "Test organism", 5)
    record_download(genome_dir, "bvbrc", "Test organism", 2)

    data = collect_report_data(project_root)
    assert data.download_counts == {"ncbi": 5, "bvbrc": 2}


def test_collect_report_data_reads_real_biosample_coverage(tmp_path: Path):
    project_root = _make_project(tmp_path)
    genome_dir = project_root / "input" / "genomes"
    write_biosample_metadata(genome_dir, {
        "GCF_000020245.1": {"collection_date": "missing", "geo_loc_name": "Peru: Shimaa"},
        "GCF_000008525.1": {"collection_date": "2020", "geo_loc_name": "missing"},
    })

    data = collect_report_data(project_root)
    assert data.biosample_with_date == 1
    assert data.biosample_with_geo == 1


def test_collect_report_data_marks_phase_done_with_real_output_files(tmp_path: Path):
    project_root = _make_project(tmp_path)
    amr_dir = project_root / "output" / "amr"
    amr_dir.mkdir(parents=True)
    (amr_dir / "amr_report.tsv").write_text("genome_id\tgene\ng1\tblaTEM\ng2\tblaCTX\n")

    data = collect_report_data(project_root)
    amr_phase = next(p for p in data.phases if p.phase_number == 2)
    assert amr_phase.done is True
    assert len(amr_phase.output_files) == 1
    assert amr_phase.output_files[0].row_count == 2

    other_phase = next(p for p in data.phases if p.phase_number == 1)
    assert other_phase.done is False


def test_write_narrative_report_includes_key_real_numbers(tmp_path: Path):
    project_root = _make_project(tmp_path)
    genome_dir = project_root / "input" / "genomes"
    (genome_dir / "GCA_000234645.4_ASM23464v4_genomic.fna").write_text(">seq\nACGT\n")
    record_download(genome_dir, "ncbi", "Test organism", 1)

    data = collect_report_data(project_root)
    output_file = tmp_path / "report.txt"
    write_narrative_report(data, output_file)

    text = output_file.read_text(encoding="utf-8")
    assert "Test organism" in text
    assert "ncbi" in text
    assert "Total genome files discovered   : 1" in text
    assert "Phase 1. Annotation -- not yet run" in text
