from pathlib import Path

from modules.download.biosample_metadata import (
    accession_from_genome_id,
    is_real_value,
    load_biosample_metadata_as_epi_raw,
    metadata_path,
    recorded_accessions,
    write_biosample_metadata,
)
from modules.qc.input_manager import GenomeInput


def test_is_real_value_filters_ncbi_placeholders():
    assert is_real_value("Peru: Shimaa (Amazonian region)") is True
    assert is_real_value("missing") is False
    assert is_real_value("Not Applicable") is False
    assert is_real_value(None) is False
    assert is_real_value("") is False


def test_metadata_path_lives_in_metadata_subfolder(tmp_path: Path):
    genome_dir = tmp_path / "project" / "input" / "genomes"
    assert metadata_path(genome_dir) == genome_dir.parent / "metadata" / "biosample_metadata.tsv"


def test_write_then_load_roundtrip_maps_accession_to_real_genome_id(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    write_biosample_metadata(genome_dir, {
        "GCF_000020245.1": {"collection_date": "missing", "geo_loc_name": "Peru: Shimaa (Amazonian region)"},
        "GCF_000008525.1": {"collection_date": None, "geo_loc_name": None},
    })

    genomes = (
        GenomeInput(path=Path("GCF_000020245.1_ASM2024v1_genomic.fna"), genome_id="GCF_000020245.1_ASM2024v1_genomic"),
        GenomeInput(path=Path("GCF_000008525.1_ASM852v1_genomic.fna"), genome_id="GCF_000008525.1_ASM852v1_genomic"),
    )

    raw = load_biosample_metadata_as_epi_raw(genome_dir, genomes)

    assert raw == {
        "GCF_000020245.1_ASM2024v1_genomic": {
            "collection_date": "",
            "geo_location": "Peru: Shimaa (Amazonian region)",
        },
    }


def test_load_biosample_metadata_empty_when_no_file(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    assert load_biosample_metadata_as_epi_raw(genome_dir, ()) == {}


def test_accession_from_genome_id_ncbi_and_gtdb_pattern():
    assert accession_from_genome_id("GCA_000234645.4_ASM23464v4_genomic") == "GCA_000234645.4"
    assert accession_from_genome_id("GCF_000008525.1_ASM852v1_genomic") == "GCF_000008525.1"


def test_accession_from_genome_id_none_for_non_ncbi_naming():
    assert accession_from_genome_id("102608.4") is None  # a real BV-BRC genome id shape


def test_recorded_accessions_empty_when_no_file(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    assert recorded_accessions(genome_dir) == set()


def test_recorded_accessions_reflects_what_was_written(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    write_biosample_metadata(genome_dir, {
        "GCF_000008525.1": {"collection_date": None, "geo_loc_name": None},
        "GCA_000234645.4": {"collection_date": "2020", "geo_loc_name": None},
    })
    assert recorded_accessions(genome_dir) == {"GCF_000008525.1", "GCA_000234645.4"}


def test_write_appends_across_multiple_download_runs(tmp_path: Path):
    genome_dir = tmp_path / "input" / "genomes"
    write_biosample_metadata(genome_dir, {"GCF_000001.1": {"collection_date": "2020", "geo_loc_name": None}})
    write_biosample_metadata(genome_dir, {"GCF_000002.1": {"collection_date": None, "geo_loc_name": "USA"}})

    path = metadata_path(genome_dir)
    lines = path.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3  # header + 2 rows, not overwritten
