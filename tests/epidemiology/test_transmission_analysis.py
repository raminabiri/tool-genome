import io
from pathlib import Path

from Bio import Phylo

from modules.epidemiology.metadata import build_epi_metadata
from modules.epidemiology.transmission_analysis import (
    find_transmission_candidates,
    write_transmission_candidates,
)

# Real IQ-TREE treefile, captured from an actual run on a real
# core-genome alignment from 4 real H. pylori genomes -- not hand-typed
# (same fixture used in tests/phylogenomics).
REAL_TREEFILE = (
    "(GCA_000008785.1_ASM878v1_genomic:0.2705426792,"
    "(GCA_000011725.1_ASM1172v1_genomic:0.2017379658,"
    "GCA_000013245.1_ASM1324v1_genomic:0.1182172035)96:0.0315573246,"
    "Reference:0.1068591493);"
)


def _real_tree():
    return Phylo.read(io.StringIO(REAL_TREEFILE), "newick")


def test_find_transmission_candidates_no_thresholds_reports_all_dated_pairs():
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000008785.1_ASM878v1_genomic": {"collection_date": "2015"},
        "GCA_000011725.1_ASM1172v1_genomic": {"collection_date": "2015"},
        "GCA_000013245.1_ASM1324v1_genomic": {"collection_date": "2016"},
        # Reference has no date -- must be excluded from all pairs.
    })

    candidates = find_transmission_candidates(tree, epi_rows)

    assert len(candidates) == 3  # C(3,2) pairs among the 3 dated genomes
    assert all("Reference" not in (c.genome_a, c.genome_b) for c in candidates)


def test_find_transmission_candidates_time_threshold_excludes_far_pairs():
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000011725.1_ASM1172v1_genomic": {"collection_date": "2015"},
        "GCA_000013245.1_ASM1324v1_genomic": {"collection_date": "2020"},
    })

    candidates = find_transmission_candidates(tree, epi_rows, max_time_difference_years=1.0)

    assert candidates == ()


def test_find_transmission_candidates_distance_threshold_excludes_far_pairs():
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000013245.1_ASM1324v1_genomic": {"collection_date": "2015"},
        "Reference": {"collection_date": "2015"},
    })

    # Real patristic distance between these two is ~0.2566 (verified in
    # Phase 12's tests against this same tree).
    candidates = find_transmission_candidates(tree, epi_rows, max_patristic_distance=0.3)
    assert len(candidates) == 1

    candidates_tight = find_transmission_candidates(tree, epi_rows, max_patristic_distance=0.1)
    assert candidates_tight == ()


def test_write_transmission_candidates(tmp_path: Path):
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000013245.1_ASM1324v1_genomic": {"collection_date": "2015"},
        "Reference": {"collection_date": "2015"},
    })
    candidates = find_transmission_candidates(tree, epi_rows)
    output = tmp_path / "transmission_candidates.tsv"

    write_transmission_candidates(candidates, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_a", "genome_b", "patristic_distance", "time_difference_years",
    ]
    assert len(lines) == 2
