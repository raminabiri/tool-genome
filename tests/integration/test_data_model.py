from pathlib import Path

from modules.integration.data_model import build_integrated_rows, write_integrated_rows


def _write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def test_build_integrated_rows_reads_real_report_formats(tmp_path: Path):
    root = tmp_path / "output"

    _write(root / "amr" / "amr_report.tsv", "genome_id\ttotal_amr_genes\tdrug_classes\nG001\t2\tBETA-LACTAM\n")
    _write(
        root / "amr" / "mechanism_hits.tsv",
        "genome_id\tlocus_tag\tgene\tproduct\tmechanism_category\tmatched_keyword\n"
        "G001\ttag1\tmexA\tmultidrug efflux pump\tefflux\tefflux\n",
    )
    _write(
        root / "virulence" / "virulence_report.tsv",
        "genome_id\ttotal_virulence_genes\tvirulence_classes\nG001\t3\tAdherence\n",
    )
    _write(root / "toxin_antitoxin" / "ta_report.tsv", "genome_id\ttotal_ta_pairs\tta_types\nG001\t1\ttype_II\n")
    _write(
        root / "defense" / "defense_report.tsv",
        "genome_id\tcrispr_arrays\tcas_types\trm_mechanisms\nG001\t1\ttype_I\ttype_II\n",
    )
    _write(
        root / "mobile_elements" / "mobile_element_report.tsv",
        "genome_id\tplasmid_replicons\tis_elements\tprophage_hallmark_genes\tgenomic_islands\n"
        "G001\tIncFIB\t2\t1\t3\n",
    )
    _write(root / "typing" / "mlst_calls.tsv", "genome_id\tscheme\tst\talleles\nG001\thelicobacter\t3033\tatpA=1\n")
    _write(
        root / "phylogeny" / "lineage_assignments.tsv",
        "genome_id\tlineage_id\tcluster_id\nG001\tcluster_1\tcluster_2\n",
    )
    _write(
        root / "plasmid_hgt" / "plasmid_classification.tsv",
        "genome_id\treplicon_types\tplasmid_contig_count\nG001\tIncFIB\t1\n",
    )
    _write(
        root / "epidemiology" / "epi_metadata.tsv",
        "genome_id\tcollection_date\tdecimal_year\tgeo_location\nG001\t2015\t2015.5\tIran\n",
    )

    rows = build_integrated_rows(root, ("G001",))

    assert len(rows) == 1
    row = rows[0]
    assert row.amr_gene_count == 2
    assert row.mechanism_hit_count == 1
    assert row.virulence_gene_count == 3
    assert row.ta_pair_count == 1
    assert row.crispr_arrays == 1
    assert row.cas_types == "type_I"
    assert row.plasmid_replicons == "IncFIB"
    assert row.is_elements == 2
    assert row.genomic_islands == 3
    assert row.mlst_st == "3033"
    assert row.lineage_id == "cluster_1"
    assert row.cluster_id == "cluster_2"
    assert row.plasmid_contig_count == 1
    assert row.collection_date == "2015"
    assert row.geo_location == "Iran"


def test_build_integrated_rows_missing_files_default_to_neutral_values(tmp_path: Path):
    root = tmp_path / "output"

    rows = build_integrated_rows(root, ("G001",))

    assert len(rows) == 1
    row = rows[0]
    assert row.amr_gene_count == 0
    assert row.mlst_st == ""
    assert row.lineage_id == ""


def test_build_integrated_rows_includes_pangenome_counts(tmp_path: Path):
    root = tmp_path / "output"
    _write(
        root / "pangenomics" / "gene_presence_absence.Rtab",
        "Gene\tG001\tG002\ncoreGeneA\t1\t1\naccGeneB\t1\t0\n",
    )

    rows = build_integrated_rows(root, ("G001", "G002"))

    by_id = {r.genome_id: r for r in rows}
    # coreGeneA present in both (100%) -> core; accGeneB present in 1/2
    # (50%) -> shell/accessory under the real Panaroo/Roary bands.
    assert by_id["G001"].pangenome_core_genes == 1
    assert by_id["G001"].pangenome_accessory_genes == 1
    assert by_id["G002"].pangenome_core_genes == 1
    assert by_id["G002"].pangenome_accessory_genes == 0


def test_write_integrated_rows(tmp_path: Path):
    rows = build_integrated_rows(tmp_path / "output", ("G001",))
    output = tmp_path / "integrated.tsv"

    write_integrated_rows(rows, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "genome_id"
    assert lines[1].startswith("G001\t")
