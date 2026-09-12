from pathlib import Path

from modules.amr.hits import AMRHit
from modules.annotation.gene_catalog import GeneCatalogEntry
from modules.mobile_elements.plasmid_screen import PlasmidHit
from modules.plasmid_hgt.gene_association import (
    associate_amr_hits_with_plasmids,
    associate_genes_with_plasmids,
    associate_virulence_hits_with_plasmids,
    identify_plasmid_contigs,
    write_plasmid_associations,
)
from modules.virulence.hits import VirulenceHit


def test_identify_plasmid_contigs_groups_by_genome():
    hits = (
        PlasmidHit("G001", "IncFIB", "rep protein", "contig_2", 1, 500, 100.0, 99.0),
        PlasmidHit("G001", "IncFIC", "rep protein", "contig_2", 600, 900, 100.0, 99.0),
        PlasmidHit("G002", "IncX3", "rep protein", "contig_1", 1, 500, 100.0, 99.0),
    )

    contigs = identify_plasmid_contigs(hits)

    assert contigs == {"G001": {"contig_2"}, "G002": {"contig_1"}}


def test_associate_genes_with_plasmids_flags_correct_contig():
    plasmid_contigs = {"G001": {"contig_2"}}
    gene_catalog = (
        GeneCatalogEntry("G001", "contig_1", "CDS", 1, 100, "+", "G001_00001", "dnaA", "chromosomal replication"),
        GeneCatalogEntry("G001", "contig_2", "CDS", 1, 100, "+", "G001_00002", "repA", "plasmid replication protein"),
    )

    associations = associate_genes_with_plasmids(gene_catalog, plasmid_contigs)

    by_contig = {a.contig: a for a in associations}
    assert by_contig["contig_1"].plasmid_borne is False
    assert by_contig["contig_2"].plasmid_borne is True
    assert by_contig["contig_2"].category == "gene"
    assert by_contig["contig_2"].identifier == "G001_00002"


def test_associate_amr_hits_with_plasmids():
    plasmid_contigs = {"G001": {"contig_2"}}
    amr_hits = (
        AMRHit("G001", "blaTEM-1", "beta-lactamase TEM-1", "AMR", "AMR", "BETA-LACTAM", "", "ALLELEX", 100.0, 100.0, contig="contig_2"),
    )

    associations = associate_amr_hits_with_plasmids(amr_hits, plasmid_contigs)

    assert len(associations) == 1
    assert associations[0].category == "amr"
    assert associations[0].plasmid_borne is True
    assert associations[0].identifier == "blaTEM-1"


def test_associate_virulence_hits_with_plasmids():
    plasmid_contigs = {"G001": {"contig_2"}}
    virulence_hits = (
        VirulenceHit("G001", "cagA", "product", "CagA", "VF0059", "class", "VFC0086", "vfdb", 100.0, 97.5, contig="contig_1"),
    )

    associations = associate_virulence_hits_with_plasmids(virulence_hits, plasmid_contigs)

    assert len(associations) == 1
    assert associations[0].category == "virulence"
    assert associations[0].plasmid_borne is False


def test_no_plasmid_data_means_nothing_flagged():
    gene_catalog = (
        GeneCatalogEntry("G001", "contig_1", "CDS", 1, 100, "+", "G001_00001", "dnaA", "product"),
    )

    associations = associate_genes_with_plasmids(gene_catalog, {})

    assert associations[0].plasmid_borne is False


def test_write_plasmid_associations(tmp_path: Path):
    plasmid_contigs = {"G001": {"contig_2"}}
    gene_catalog = (
        GeneCatalogEntry("G001", "contig_2", "CDS", 1, 100, "+", "G001_00002", "repA", "product"),
    )
    associations = associate_genes_with_plasmids(gene_catalog, plasmid_contigs)
    output = tmp_path / "plasmid_gene_association.tsv"

    write_plasmid_associations(associations, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "category", "identifier", "contig", "plasmid_borne"]
    assert lines[1] == "G001\tgene\tG001_00002\tcontig_2\tTrue"
