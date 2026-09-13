from modules.comparative.gene_association import assess_pangenome_group_association
from modules.pangenomics.gene_presence_absence import PresenceAbsenceMatrix


def test_assess_pangenome_group_association_finds_real_association():
    # A real-shaped pangenome matrix: geneA present only in group-True
    # genomes, geneB present in all genomes (no association).
    matrix = PresenceAbsenceMatrix(
        genome_ids=("G001", "G002", "G003", "G004"),
        genes={
            "geneA": {"G001": True, "G002": True, "G003": False, "G004": False},
            "geneB": {"G001": True, "G002": True, "G003": True, "G004": True},
        },
    )
    groups = {"G001": True, "G002": True, "G003": False, "G004": False}

    results = assess_pangenome_group_association(matrix, groups)

    by_feature = {r.feature: r for r in results}
    assert by_feature["geneA"].present_in_group == 2
    assert by_feature["geneA"].present_outside_group == 0
    assert by_feature["geneA"].p_value < by_feature["geneB"].p_value


def test_assess_pangenome_group_association_empty_matrix():
    matrix = PresenceAbsenceMatrix(genome_ids=(), genes={})

    results = assess_pangenome_group_association(matrix, {})

    assert results == ()
