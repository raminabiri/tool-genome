from pathlib import Path

from modules.amr.mechanism_keywords import (
    classify_gene_product,
    screen_gene_catalog_for_mechanisms,
    write_mechanism_hits,
)
from modules.annotation.gene_catalog import GeneCatalogEntry


def _entry(genome_id: str, gene: str, product: str) -> GeneCatalogEntry:
    return GeneCatalogEntry(
        genome_id=genome_id,
        contig="contig1",
        feature_type="CDS",
        start=1,
        end=100,
        strand="+",
        locus_tag=f"{gene}_tag",
        gene=gene,
        product=product,
    )


def test_classify_gene_product_detects_efflux_pump():
    assert classify_gene_product("multidrug efflux RND transporter permease") == (
        "efflux_pump", "efflux"
    )


def test_classify_gene_product_detects_porin():
    assert classify_gene_product("outer membrane porin protein") == ("porin_channel", "porin")


def test_classify_gene_product_detects_beta_lactamase():
    result = classify_gene_product("class A beta-lactamase")
    assert result is not None
    assert result[0] == "beta_lactamase"


def test_classify_gene_product_no_match_returns_none():
    assert classify_gene_product("hypothetical protein") is None


def test_classify_gene_product_detects_aminoglycoside_modifying_enzyme():
    result = classify_gene_product("aminoglycoside phosphotransferase APH(3')")
    assert result is not None
    assert result[0] == "aminoglycoside_modifying_enzyme"


def test_classify_gene_product_rejects_generic_housekeeping_enzymes():
    # Real Bakta output surfaced these as false positives under a earlier,
    # too-broad keyword set (bare "acetyltransferase"/"methyltransferase").
    # Neither has anything to do with drug resistance.
    assert classify_gene_product("Dihydrolipoamide acetyltransferase") is None
    assert classify_gene_product("23S rRNA (adenine(2503)-C(2))-methyltransferase RlmN") is None
    assert classify_gene_product("site-specific DNA-methyltransferase (adenine-specific)") is None


def test_screen_gene_catalog_for_mechanisms():
    entries = (
        _entry("G001", "hefA", "RND efflux membrane fusion protein"),
        _entry("G001", "hopB", "outer membrane porin"),
        _entry("G001", "nusB", "transcription antitermination protein"),
    )

    hits = screen_gene_catalog_for_mechanisms(entries)

    assert len(hits) == 2
    categories = {h.mechanism_category for h in hits}
    assert categories == {"efflux_pump", "porin_channel"}


def test_write_mechanism_hits(tmp_path: Path):
    entries = (_entry("G001", "hefA", "RND efflux transporter"),)
    hits = screen_gene_catalog_for_mechanisms(entries)

    output = tmp_path / "mechanism_hits.tsv"
    write_mechanism_hits(hits, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "genome_id", "locus_tag", "gene", "product", "mechanism_category", "matched_keyword",
    ]
    assert "hefA" in lines[1]
