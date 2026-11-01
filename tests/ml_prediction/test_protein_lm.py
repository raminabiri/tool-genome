from pathlib import Path

import modules.ml_prediction.protein_lm as plm
from modules.amr.point_mutations import HSP, CatalogEntry, MutationCatalog

# 10 codons: M K V L A R E G S T + stop
REFERENCE = "ATGAAAGTTCTGGCTCGTGAAGGTAGCACTTAA"
REF_PROTEIN = "MKVLAREGST"


def _catalog() -> MutationCatalog:
    entry = CatalogEntry("rdxA", "cds", "loss_of_function", None, None, "", (), "", "metronidazole",
                         "NITROIMIDAZOLE", "candidate")
    return MutationCatalog("Test", (entry,), {"rdxA": REFERENCE})


def _hsp(subject: str, qstart: int = 1) -> HSP:
    query = REFERENCE[qstart - 1:qstart - 1 + len(subject)]
    return HSP("rdxA", "c1", 99.0, qstart, qstart - 1 + len(subject), len(REFERENCE), query, subject)


def _esm(worst_at: dict[tuple[int, str], float]) -> dict:
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    logp = []
    for position, wt in enumerate(REF_PROTEIN, 1):
        row = [-1.0] * 20
        row[alphabet.index(wt)] = -0.1
        for (p, mut), value in worst_at.items():
            if p == position:
                row[alphabet.index(mut)] = -0.1 + value
        logp.append(row)
    return {"rdxA": {"alphabet": alphabet, "logp": logp}}


def test_substitutions_same_length_and_with_indel():
    assert plm.substitutions("MKVLA", "MKILA") == ([(3, "V", "I")], False)
    changes, indel = plm.substitutions("MKVLAREGST", "MKVLAEGST")
    assert indel is True


def test_gene_copies_translate_intact_and_call_truncation():
    catalog = _catalog()
    missense = REFERENCE[:6] + "ATT" + REFERENCE[9:]          # V3I
    copy = plm.gene_copies("g1", catalog, (_hsp(missense),))[0]
    assert copy.status == "intact" and copy.protein == "MKILAREGST"
    stop = REFERENCE[:9] + "TAA" + REFERENCE[12:]             # L4*
    assert plm.gene_copies("g2", catalog, (_hsp(stop),))[0].status == "truncation"
    assert plm.gene_copies("g3", catalog, ())[0].status == "missing"


def test_score_tables_flags_damaging_missense_only():
    copies = [
        plm.GeneCopy("g1", "rdxA", "intact", "intact", "MKILAREGST"),   # V3I, mild
        plm.GeneCopy("g2", "rdxA", "intact", "intact", "MKVLAPEGST"),   # R6P, damaging
        plm.GeneCopy("g3", "rdxA", "truncation", "L4*", ""),
    ]
    esm = _esm({(3, "I"): -0.5, (6, "P"): -9.0})
    rows, variants, summary = plm.score_tables(copies, {"rdxA": REF_PROTEIN}, esm, llr_threshold=-7.0)
    calls = {r.genome_id: r.predicted_lof for r in rows}
    assert calls == {"g1": "no", "g2": "missense", "g3": "truncation"}
    assert [v.variant for v in variants] == ["R6P", "V3I"]
    assert summary[0].missense_lof == 1 and summary[0].truncation == 1 and summary[0].no_lof == 1
