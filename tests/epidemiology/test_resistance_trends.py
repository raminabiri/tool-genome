import math
import random
from pathlib import Path

import numpy as np
import pytest

from modules.epidemiology.resistance_trends import (
    Sample,
    fit_logistic,
    resistance_by_genome,
    run_resistance_trends,
    samples_from_epi,
    trend_table,
    wilson_interval,
)


def test_wilson_interval():
    low, high = wilson_interval(5, 10)
    assert 0.23 < low < 0.24 and 0.76 < high < 0.77
    assert all(math.isnan(v) for v in wilson_interval(0, 0))


def test_fit_logistic_recovers_slope_and_detects_separation():
    rng = np.random.default_rng(0)
    x = rng.uniform(-10, 10, 4000)
    y = (rng.uniform(size=x.size) < 1 / (1 + np.exp(-(0.3 * x - 0.5)))).astype(float)
    fit = fit_logistic(np.column_stack([np.ones_like(x), x]), y)
    assert abs(fit.coef[1] - 0.3) < 0.05 and abs(fit.coef[0] + 0.5) < 0.15
    sep_x = np.array([-2.0, -1.0, 1.0, 2.0])
    assert fit_logistic(np.column_stack([np.ones(4), sep_x]), np.array([0.0, 0.0, 1.0, 1.0])) is None


def test_resistance_by_genome_filters_sources():
    hits = [
        {"genome_id": "g1", "gene_symbol": "blaX", "element_type": "AMR", "drug_class": "BETA-LACTAM", "method": "EXACTX"},
        {"genome_id": "g1", "gene_symbol": "copP", "element_type": "STRESS", "drug_class": "COPPER", "method": "BLASTX"},
        {"genome_id": "g2", "gene_symbol": "hp1181", "element_type": "AMR", "drug_class": "MACROLIDE", "method": "ABRICATE:card"},
        {"genome_id": "g3", "gene_symbol": "rrl_A2143G", "element_type": "AMR", "drug_class": "MACROLIDE", "method": "POINT_CATALOG"},
        {"genome_id": "g4", "gene_symbol": "x", "element_type": "AMR", "drug_class": "AMINOGLYCOSIDE/QUINOLONE", "method": "EXACTX"},
    ]
    calls = [
        {"genome_id": "g3", "site_id": "rrl_A2143G", "status": "resistant", "drug_class": "MACROLIDE", "evidence": "established"},
        {"genome_id": "g5", "site_id": "rdxA_LoF", "status": "resistant", "drug_class": "NITROIMIDAZOLE", "evidence": "candidate"},
        {"genome_id": "g6", "site_id": "rrl_A2143G", "status": "wild_type", "drug_class": "MACROLIDE", "evidence": "established"},
    ]
    res = resistance_by_genome(hits, calls)
    assert res == {"g1": {"BETA-LACTAM": {"blaX"}}, "g3": {"MACROLIDE": {"rrl_A2143G"}},
                   "g4": {"AMINOGLYCOSIDE": {"x"}, "QUINOLONE": {"x"}}}
    with_candidates = resistance_by_genome(hits, calls, ("established", "candidate"), include_abricate=True)
    assert "NITROIMIDAZOLE" in with_candidates["g5"] and "MACROLIDE" in with_candidates["g2"]


def test_samples_from_epi_requires_year_and_country():
    rows = [
        {"genome_id": "a", "decimal_year": "2010.5", "country": "Iran", "geo_location": "Iran: X"},
        {"genome_id": "b", "decimal_year": "", "country": "Iran", "geo_location": ""},
        {"genome_id": "c", "decimal_year": "2011.5", "country": "", "geo_location": "Peru: Lima"},
    ]
    assert [(s.genome_id, s.year, s.country) for s in samples_from_epi(rows)] == [("a", 2010, "Iran"), ("c", 2011, "Peru")]


def _synthetic(n=3000, seed=1):
    rnd = random.Random(seed)
    samples, resistance = [], {}
    for i in range(n):
        year = rnd.randint(2000, 2020)
        country = rnd.choice(["A", "B"])
        p = 1 / (1 + math.exp(-(0.15 * (year - 2010) - 1)))
        samples.append(Sample(f"g{i}", year, country))
        if rnd.random() < p:
            resistance[f"g{i}"] = {"MACROLIDE": {"rrl_A2143G"}}
    return samples, resistance


def test_trend_table_finds_rising_trend_and_projects():
    samples, resistance = _synthetic()
    rows = {(r.drug_class, r.country): r for r in trend_table(samples, resistance, ["MACROLIDE"], 2025)}
    overall = rows[("MACROLIDE", "ALL")]
    assert 1.12 < overall.odds_ratio_per_year < 1.20 and overall.p_value < 1e-10
    assert overall.projection_ci_low < overall.projected_prevalence < overall.projection_ci_high
    assert overall.projected_prevalence > overall.prevalence
    assert "extrapolates 5 y" in overall.note
    adjusted = rows[("MACROLIDE", "ALL_adjusted")]
    assert 1.12 < adjusted.odds_ratio_per_year < 1.20 and math.isnan(adjusted.projected_prevalence)
    assert {("MACROLIDE", "A"), ("MACROLIDE", "B")} <= set(rows)


def test_trend_table_reports_too_little_data():
    samples = [Sample(f"g{i}", 2010 + i % 2, "A") for i in range(10)]
    (row, *_rest) = trend_table(samples, {"g1": {"X": {"y"}}}, ["X"], 2020)
    assert row.note.startswith("too little data") and math.isnan(row.odds_ratio_per_year)


def test_run_resistance_trends_end_to_end(tmp_path: Path):
    samples, resistance = _synthetic(600)
    amr = tmp_path / "amr"
    epi = tmp_path / "epidemiology"
    amr.mkdir()
    epi.mkdir()
    (amr / "amr_report.tsv").write_text("genome_id\ttotal_amr_genes\tdrug_classes\n"
                                         + "".join(f"{s.genome_id}\t0\t\n" for s in samples))
    (amr / "amr_hits.tsv").write_text("genome_id\tgene_symbol\tsequence_name\telement_type\telement_subtype\tdrug_class\tsubclass\tmethod\n")
    (amr / "point_mutation_calls.tsv").write_text(
        "genome_id\tsite_id\tgene\tstatus\tobserved\tcopies_resistant\tcopies_total\tdrug\tdrug_class\tevidence\n"
        + "".join(f"{g}\trrl_A2143G\trrl\tresistant\tG\t1\t1\tclarithromycin\tMACROLIDE\testablished\n" for g in resistance)
    )
    (epi / "epi_metadata.tsv").write_text("genome_id\tcollection_date\tdecimal_year\tgeo_location\tcountry\n"
                                          + "".join(f"{s.genome_id}\t{s.year}\t{s.year}.5\t{s.country}\t{s.country}\n" for s in samples))
    summary = run_resistance_trends(tmp_path)
    assert summary.genomes_with_time_and_place == 600 and summary.drug_classes == ("MACROLIDE",)
    assert summary.projection_year == 2025
    prevalence = (tmp_path / "resistance_trends" / "prevalence_by_year.tsv").read_text().splitlines()
    assert prevalence[0].startswith("drug_class\tcountry\tyear\tn\tresistant\tprevalence")
    trends = (tmp_path / "resistance_trends" / "trends.tsv").read_text().splitlines()
    assert trends[1].startswith("MACROLIDE\tALL\t600\t21\t2000\t2020")


def test_position_sites_take_observed_allele_so_amrfinder_duplicates_merge():
    from modules.epidemiology.resistance_trends import resistance_by_genome
    hits = [{"genome_id": "g1", "gene_symbol": "gyrA_N87K", "element_type": "AMR", "drug_class": "QUINOLONE",
             "method": "POINTX"}]
    calls = [
        {"genome_id": "g1", "site_id": "gyrA_N87", "status": "resistant", "observed": "K",
         "drug_class": "QUINOLONE", "evidence": "established"},
        {"genome_id": "g2", "site_id": "gyrA_N87", "status": "resistant", "observed": "N,T",
         "drug_class": "QUINOLONE", "evidence": "established"},
        {"genome_id": "g3", "site_id": "rrl_A2143G", "status": "resistant", "observed": "G",
         "drug_class": "MACROLIDE", "evidence": "established"},
    ]
    result = resistance_by_genome(hits, calls)
    assert result["g1"]["QUINOLONE"] == {"gyrA_N87K"}
    assert result["g2"]["QUINOLONE"] == {"gyrA_N87T"}
    assert result["g3"]["MACROLIDE"] == {"rrl_A2143G"}


# ------------------------------------------------- missing data as a bias

def test_missing_by_genome_separates_unreadable_from_susceptible():
    """A site that could not be located is not a susceptible site. Only the
    resistant calls are recorded elsewhere, so without this the two are the
    same thing downstream."""
    from modules.epidemiology.resistance_trends import missing_by_genome

    calls = [
        {"genome_id": "g1", "status": "missing", "drug_class": "MACROLIDE", "site_id": "rrl_2143"},
        {"genome_id": "g1", "status": "wild_type", "drug_class": "QUINOLONE", "site_id": "gyrA_87"},
        {"genome_id": "g2", "status": "resistant", "drug_class": "MACROLIDE", "site_id": "rrl_2143"},
        {"genome_id": "g3", "status": "missing", "drug_class": "MACROLIDE/LINCOSAMIDE",
         "site_id": "rrl_2142"},
    ]
    missing = missing_by_genome(calls)
    assert missing["g1"] == {"MACROLIDE": {"rrl_2143"}}
    assert "g2" not in missing                      # resistant is not missing
    assert "QUINOLONE" not in missing.get("g1", {})  # wild type is not missing
    assert missing["g3"] == {"MACROLIDE": {"rrl_2142"}, "LINCOSAMIDE": {"rrl_2142"}}


def test_missing_data_table_measures_the_assumption_rather_than_making_it():
    """Prevalence over all screened genomes against prevalence over only the
    completely read ones -- the gap is the size of "missing means susceptible"."""
    from modules.epidemiology.resistance_trends import missing_data_table

    screened = {f"g{i}" for i in range(10)}
    resistance = {"g0": {"MACROLIDE": {"rrl_A2143G"}}, "g1": {"MACROLIDE": {"rrl_A2143G"}}}
    missing = {f"g{i}": {"MACROLIDE": {"rrl_2143"}} for i in (8, 9)}
    row = next(r for r in missing_data_table(screened, resistance, missing)
               if r.drug_class == "MACROLIDE")

    assert row.genomes_screened == 10
    assert row.genomes_with_missing_site == 2
    assert row.resistant_all_genomes == 2
    assert row.prevalence_all_genomes == pytest.approx(0.2)
    # over the 8 genomes that were actually read, the same 2 are resistant
    assert row.prevalence_complete_only == pytest.approx(0.25)
    assert row.prevalence_shift == pytest.approx(0.05)


def test_a_resistant_genome_that_is_also_missing_elsewhere_is_excluded_from_the_clean_set():
    from modules.epidemiology.resistance_trends import missing_data_table

    screened = {"g1", "g2"}
    resistance = {"g1": {"MACROLIDE": {"rrl_A2143G"}}}
    missing = {"g1": {"MACROLIDE": {"rrl_2142"}}}
    row = next(r for r in missing_data_table(screened, resistance, missing)
               if r.drug_class == "MACROLIDE")
    assert row.resistant_all_genomes == 1
    assert row.resistant_complete_only == 0      # g1 was not completely read
    assert row.prevalence_complete_only == 0.0


def test_missing_data_table_handles_a_class_with_nothing_missing():
    from modules.epidemiology.resistance_trends import missing_data_table

    rows = missing_data_table({"g1", "g2"}, {"g1": {"QUINOLONE": {"gyrA_N87K"}}}, {})
    row = next(r for r in rows if r.drug_class == "QUINOLONE")
    assert row.genomes_with_missing_site == 0
    assert row.prevalence_shift == 0.0
