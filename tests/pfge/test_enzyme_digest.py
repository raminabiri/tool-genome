from pathlib import Path

from modules.pfge.enzyme_digest import (
    COMMON_PFGE_ENZYMES,
    digest_genome,
    get_enzyme,
    is_real_enzyme,
    write_fragment_results,
)


def test_common_pfge_enzymes_are_all_real():
    for name in COMMON_PFGE_ENZYMES:
        assert is_real_enzyme(name), f"{name} should be a real Bio.Restriction enzyme"


def test_is_real_enzyme_rejects_fake_name():
    assert is_real_enzyme("NotARealEnzyme123") is False


def test_get_enzyme_returns_none_for_fake_name():
    assert get_enzyme("NotARealEnzyme123") is None


def test_get_enzyme_returns_real_enzyme_object():
    enzyme = get_enzyme("NotI")
    assert enzyme is not None
    assert str(enzyme) == "NotI"


def test_digest_genome_circular_single_contig(tmp_path: Path):
    # Real recognition site verified earlier: NotI cuts GC^GGCC_GC.
    # A single circular contig with exactly one NotI site yields exactly
    # one fragment (the whole molecule, since a circle cut once opens
    # into one linear piece).
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">contig1\n" + "ATGC" * 5 + "GCGGCCGC" + "ATGC" * 5 + "\n", encoding="utf-8")

    result = digest_genome("G001", fasta, "NotI", circular=True)

    assert result is not None
    assert result.genome_id == "G001"
    assert result.enzyme == "NotI"
    assert result.fragment_count == 1
    assert sum(result.fragment_lengths) == 20 + 8 + 20


def test_digest_genome_linear_single_contig_two_fragments(tmp_path: Path):
    # The same sequence, but treated as linear: one cut site on a linear
    # molecule yields two fragments, not one.
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">contig1\n" + "ATGC" * 5 + "GCGGCCGC" + "ATGC" * 5 + "\n", encoding="utf-8")

    result = digest_genome("G001", fasta, "NotI", circular=False)

    assert result is not None
    assert result.fragment_count == 2


def test_digest_genome_aggregates_fragments_across_contigs(tmp_path: Path):
    # Real PFGE runs the whole genomic DNA (all replicons) in one lane --
    # fragments from multiple contigs (e.g. chromosome + plasmid) must
    # all end up in the same combined per-genome fragment list.
    fasta = tmp_path / "g1.fna"
    fasta.write_text(
        ">chromosome\n" + "ATGC" * 5 + "GCGGCCGC" + "ATGC" * 5 + "\n"
        ">plasmid\n" + "ATGC" * 3 + "GCGGCCGC" + "ATGC" * 3 + "\n",
        encoding="utf-8",
    )

    result = digest_genome("G001", fasta, "NotI", circular=True)

    assert result is not None
    assert result.fragment_count == 2  # one fragment per circular replicon


def test_digest_genome_unknown_enzyme_returns_none(tmp_path: Path):
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">contig1\nATGC\n", encoding="utf-8")

    assert digest_genome("G001", fasta, "NotARealEnzyme123") is None


def test_digest_genome_missing_file_returns_none(tmp_path: Path):
    assert digest_genome("G001", tmp_path / "missing.fna", "NotI") is None


def test_write_fragment_results(tmp_path: Path):
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">contig1\n" + "ATGC" * 5 + "GCGGCCGC" + "ATGC" * 5 + "\n", encoding="utf-8")
    result = digest_genome("G001", fasta, "NotI", circular=True)

    output = tmp_path / "fragments.tsv"
    write_fragment_results((result,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "enzyme", "fragment_count", "fragment_lengths_bp"]
    assert lines[1].startswith("G001\tNotI\t1\t")
