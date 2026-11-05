"""Resistance prevalence over time and place, with trend estimation and a
short-range projection -- for ANY organism (works on drug classes, not on
species-specific genes).

What counts as "resistant to drug class X" for a genome (genotypic):
    * an AMRFinderPlus AMR element (gene or point mutation) of class X, or
    * a mutation-catalog call (modules/amr/point_mutations.py) of class X
      whose evidence level is in `evidence_levels` (default: established).
abricate hits (CARD presence/absence, e.g. intrinsic efflux pumps carried
by every isolate) are left out by default: gene presence there is not a
resistance call.

Outputs (output/resistance_trends/):
    prevalence_by_year.tsv   drug_class x country(+ALL) x year: n, resistant,
                             prevalence, Wilson 95% CI
    trends.tsv               per drug_class x country(+ALL): logistic
                             regression of resistance on year -> odds ratio
                             per year (95% CI, p), and projected prevalence
                             at `projection_year` (95% CI). ALL_adjusted =
                             pooled model with country fixed effects (slope
                             only -- corrects for "more recent genomes come
                             from different countries").

Caveats written into every trends row's `note` where relevant: public
genomes are not a random sample (outbreak/study clustering, country
imbalance), so these are trend estimates of the *sequenced* population,
not surveillance prevalence; projections beyond the data are
extrapolations. Optional per-genome `weights` (e.g. 1/cluster size from a
phylogeny) down-weight over-sampled clusters.
"""

from __future__ import annotations

import csv
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.stats import norm

DEFAULT_EVIDENCE_LEVELS = ("established",)
EXCLUDED_ELEMENT_TYPES = {"STRESS", "VIRULENCE"}
# Catalog site named by position only (gyrA_N87): ref residue + position.
POSITION_SITE = re.compile(r"^(?P<prefix>.+_)(?P<ref>[A-Z])(?P<pos>\d+)$")


def _point_determinants(site_id: str, observed: str) -> list[str]:
    """A position-only catalog site becomes one determinant per observed
    non-reference residue (gyrA_N87 + "K" -> gyrA_N87K), the same name
    AMRFinder gives that mutation -- so one mutation found by both tools is
    counted once. Full-allele sites (rrl_A2143G) and others are kept."""
    match = POSITION_SITE.match(site_id)
    alleles = [a.strip() for a in observed.split(",") if a.strip()] if match else []
    alleles = [a for a in alleles if a != match["ref"]] if match else []
    return [f"{site_id}{a}" for a in alleles] or [site_id]
MIN_GENOMES = 30
MIN_YEARS = 4
Z95 = 1.959963984540054


# ------------------------------------------------------------------ inputs

def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def resistance_by_genome(
    amr_hits: list[dict[str, str]],
    point_calls: list[dict[str, str]],
    evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS,
    include_abricate: bool = False,
) -> dict[str, dict[str, set[str]]]:
    """{genome_id: {drug_class: {determinant, ...}}}"""
    result: dict[str, dict[str, set[str]]] = {}

    def add(genome_id: str, drug_class: str, determinant: str) -> None:
        for cls in (c.strip().upper() for c in drug_class.split("/") if c.strip()):
            result.setdefault(genome_id, {}).setdefault(cls, set()).add(determinant)

    for hit in amr_hits:
        method = hit.get("method", "")
        if method == "POINT_CATALOG":
            continue  # taken from point_calls, which carry the evidence level
        if method.startswith("ABRICATE") and not include_abricate:
            continue
        if hit.get("element_type", "").upper() in EXCLUDED_ELEMENT_TYPES or not hit.get("drug_class"):
            continue
        add(hit["genome_id"], hit["drug_class"], hit.get("gene_symbol") or hit.get("sequence_name", ""))

    for call in point_calls:
        if call.get("status") == "resistant" and call.get("evidence", "") in evidence_levels:
            for determinant in _point_determinants(call.get("site_id", ""), call.get("observed", "")):
                add(call["genome_id"], call.get("drug_class", ""), determinant)
    return result


@dataclass(frozen=True)
class Sample:
    genome_id: str
    year: int
    country: str
    weight: float = 1.0


def samples_from_epi(epi_rows: list[dict[str, str]], weights: dict[str, float] | None = None) -> list[Sample]:
    samples = []
    for row in epi_rows:
        decimal = row.get("decimal_year", "")
        country = row.get("country", "") or row.get("geo_location", "").split(":", 1)[0].strip()
        if not decimal or not country:
            continue
        samples.append(Sample(row["genome_id"], int(float(decimal)), country, (weights or {}).get(row["genome_id"], 1.0)))
    return samples


# ------------------------------------------------------------------ statistics

def wilson_interval(successes: float, n: float) -> tuple[float, float]:
    if n <= 0:
        return math.nan, math.nan
    p = successes / n
    denom = 1 + Z95 ** 2 / n
    centre = (p + Z95 ** 2 / (2 * n)) / denom
    half = Z95 * math.sqrt(p * (1 - p) / n + Z95 ** 2 / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


@dataclass(frozen=True)
class LogitFit:
    coef: np.ndarray
    cov: np.ndarray
    converged: bool


def fit_logistic(x: np.ndarray, y: np.ndarray, w: np.ndarray | None = None, max_iter: int = 100) -> LogitFit | None:
    """Weighted logistic regression by IRLS (x includes the intercept
    column). None when the data are (quasi-)separated -- e.g. every genome
    resistant -- where the MLE does not exist."""
    w = np.ones(len(y)) if w is None else w
    beta = np.zeros(x.shape[1])
    converged = False
    for _ in range(max_iter):
        eta = np.clip(x @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        var = w * p * (1 - p)
        hessian = x.T @ (x * var[:, None])
        try:
            step = np.linalg.solve(hessian, x.T @ (w * (y - p)))
        except np.linalg.LinAlgError:
            return None
        beta = beta + step
        if np.max(np.abs(step)) < 1e-8:
            converged = True
            break
    if not converged or np.max(np.abs(beta)) > 25:
        return None
    eta = np.clip(x @ beta, -30, 30)
    p = 1 / (1 + np.exp(-eta))
    hessian = x.T @ (x * (w * p * (1 - p))[:, None])
    try:
        cov = np.linalg.inv(hessian)
    except np.linalg.LinAlgError:
        return None
    return LogitFit(beta, cov, converged)


def _expit(v: float) -> float:
    return 1 / (1 + math.exp(-v))


# ------------------------------------------------------------------ analysis

@dataclass(frozen=True)
class PrevalenceRow:
    drug_class: str
    country: str
    year: int
    n: float
    resistant: float
    prevalence: float
    ci_low: float
    ci_high: float


@dataclass(frozen=True)
class TrendRow:
    drug_class: str
    country: str
    n_genomes: int
    n_years: int
    first_year: int
    last_year: int
    prevalence: float
    odds_ratio_per_year: float
    or_ci_low: float
    or_ci_high: float
    p_value: float
    intercept: float
    """Log-odds of resistance at `year_centre`. With the slope this is the
    whole fitted curve, so a figure can draw the model that was actually fitted
    instead of approximating it from the overall prevalence."""
    year_centre: float
    projection_year: int
    projected_prevalence: float
    projection_ci_low: float
    projection_ci_high: float
    note: str


def prevalence_table(samples: list[Sample], resistance: dict[str, dict[str, set[str]]], drug_classes: list[str]) -> list[PrevalenceRow]:
    rows = []
    for cls in drug_classes:
        groups: dict[tuple[str, int], list[float]] = {}
        for s in samples:
            flag = 1.0 if cls in resistance.get(s.genome_id, {}) else 0.0
            for country in (s.country, "ALL"):
                acc = groups.setdefault((country, s.year), [0.0, 0.0])
                acc[0] += s.weight
                acc[1] += s.weight * flag
        for (country, year), (n, r) in sorted(groups.items()):
            low, high = wilson_interval(r, n)
            rows.append(PrevalenceRow(cls, country, year, n, r, r / n if n else math.nan, low, high))
    return rows


def _trend_for(samples: list[Sample], flags: np.ndarray, cls: str, country: str, projection_year: int,
               min_genomes: int, min_years: int, adjust_country: bool = False) -> TrendRow | None:
    n = len(samples)
    years = np.array([s.year for s in samples], dtype=float)
    distinct_years = len(set(years.tolist()))
    base = dict(drug_class=cls, country=country, n_genomes=n, n_years=distinct_years,
                first_year=int(years.min()) if n else 0, last_year=int(years.max()) if n else 0,
                prevalence=float(flags.mean()) if n else math.nan)
    empty = dict(odds_ratio_per_year=math.nan, or_ci_low=math.nan, or_ci_high=math.nan, p_value=math.nan,
                 intercept=math.nan, year_centre=math.nan,
                 projection_year=projection_year, projected_prevalence=math.nan,
                 projection_ci_low=math.nan, projection_ci_high=math.nan)
    if n < min_genomes or distinct_years < min_years:
        return TrendRow(**base, **empty, note=f"too little data (need >= {min_genomes} genomes, >= {min_years} years)")
    if flags.sum() == 0 or flags.sum() == n:
        return TrendRow(**base, **empty, note="no variation (all susceptible or all resistant)")

    centre = float(np.average(years))
    columns = [np.ones(n), years - centre]
    if adjust_country:
        countries = sorted({s.country for s in samples})
        for c in countries[1:]:
            columns.append(np.array([1.0 if s.country == c else 0.0 for s in samples]))
    x = np.column_stack(columns)
    fit = fit_logistic(x, flags, np.array([s.weight for s in samples]))
    if fit is None:
        return TrendRow(**base, **empty, note="model did not converge (separation)")

    slope, se = float(fit.coef[1]), math.sqrt(float(fit.cov[1, 1]))
    p_value = float(2 * norm.sf(abs(slope / se))) if se > 0 else math.nan
    values = dict(odds_ratio_per_year=math.exp(slope), or_ci_low=math.exp(slope - Z95 * se),
                  or_ci_high=math.exp(slope + Z95 * se), p_value=p_value,
                  intercept=float(fit.coef[0]), year_centre=centre,
                  projection_year=projection_year)
    notes = ["genotypic; sequenced genomes are not a random sample"]
    if adjust_country:
        values.update(projected_prevalence=math.nan, projection_ci_low=math.nan, projection_ci_high=math.nan)
        notes.append("country fixed effects; slope only")
    else:
        v = np.array([1.0, projection_year - centre])
        eta, eta_se = float(v @ fit.coef), math.sqrt(float(v @ fit.cov @ v))
        values.update(projected_prevalence=_expit(eta), projection_ci_low=_expit(eta - Z95 * eta_se),
                      projection_ci_high=_expit(eta + Z95 * eta_se))
        if projection_year > base["last_year"]:
            notes.append(f"projection extrapolates {projection_year - base['last_year']} y beyond data")
    return TrendRow(**base, **values, note="; ".join(notes))


def trend_table(samples: list[Sample], resistance: dict[str, dict[str, set[str]]], drug_classes: list[str],
                projection_year: int, min_genomes: int = MIN_GENOMES, min_years: int = MIN_YEARS) -> list[TrendRow]:
    rows = []
    by_country: dict[str, list[Sample]] = {}
    for s in samples:
        by_country.setdefault(s.country, []).append(s)
    for cls in drug_classes:
        def flags_of(group: list[Sample]) -> np.ndarray:
            return np.array([1.0 if cls in resistance.get(s.genome_id, {}) else 0.0 for s in group])
        rows.append(_trend_for(samples, flags_of(samples), cls, "ALL", projection_year, min_genomes, min_years))
        rows.append(_trend_for(samples, flags_of(samples), cls, "ALL_adjusted", projection_year,
                               min_genomes, min_years, adjust_country=True))
        for country, group in sorted(by_country.items(), key=lambda kv: -len(kv[1])):
            rows.append(_trend_for(group, flags_of(group), cls, country, projection_year, min_genomes, min_years))
    return [r for r in rows if r is not None]


# ------------------------------------------------------------------ writing

def _fmt(value: float) -> str:
    if isinstance(value, float) and math.isnan(value):
        return ""
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def write_rows(rows: list, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        output.write_text("", encoding="utf-8")
        return
    header = list(rows[0].__dataclass_fields__)
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join(_fmt(getattr(row, name)) for name in header))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class TrendRunSummary:
    genomes_screened: int
    genomes_with_time_and_place: int
    drug_classes: tuple[str, ...]
    projection_year: int
    output_dir: Path


def run_resistance_trends(
    output_root: Path,
    evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS,
    include_abricate: bool = False,
    projection_year: int | None = None,
    min_genomes: int = MIN_GENOMES,
    min_years: int = MIN_YEARS,
    weights: dict[str, float] | None = None,
) -> TrendRunSummary:
    """Reads output/amr/{amr_report,amr_hits,point_mutation_calls}.tsv and
    output/epidemiology/epi_metadata.tsv; writes output/resistance_trends/."""
    amr_root = output_root / "amr"
    screened = {r["genome_id"] for r in _read_tsv(amr_root / "amr_report.tsv")}
    resistance = resistance_by_genome(
        _read_tsv(amr_root / "amr_hits.tsv"),
        _read_tsv(amr_root / "point_mutation_calls.tsv"),
        evidence_levels, include_abricate,
    )
    samples = [s for s in samples_from_epi(_read_tsv(output_root / "epidemiology" / "epi_metadata.tsv"), weights)
               if s.genome_id in screened]
    drug_classes = sorted({cls for g in samples for cls in resistance.get(g.genome_id, {})})
    if projection_year is None:
        projection_year = (max((s.year for s in samples), default=0)) + 5

    out = output_root / "resistance_trends"
    write_rows(prevalence_table(samples, resistance, drug_classes), out / "prevalence_by_year.tsv")
    write_rows(trend_table(samples, resistance, drug_classes, projection_year, min_genomes, min_years), out / "trends.tsv")
    # How much of the prevalence rests on treating an unreadable site as
    # susceptible -- computed rather than assumed away.
    write_rows(missing_data_table(screened, resistance,
                                  missing_by_genome(_read_tsv(amr_root / "point_mutation_calls.tsv"))),
               out / MISSING_FILE)
    return TrendRunSummary(len(screened), len(samples), tuple(drug_classes), projection_year, out)


MISSING_FILE = "missing_calls.tsv"


def missing_by_genome(point_calls: list[dict[str, str]]) -> dict[str, dict[str, set[str]]]:
    """{genome_id: {drug_class: {site_id, ...}}} for sites that could not be
    located at all.

    `resistance_by_genome` records only the calls that came back resistant, so
    every other outcome -- wild type, some other change, and a site that was
    never found -- leaves no entry. For the first two that is right: the
    genome was examined and was not resistant. For a site that could not be
    located it is not: the genome was never examined at that site, and
    counting it as susceptible turns missing data into evidence of absence.
    A gene is most often unlocatable in exactly the assemblies that are most
    fragmented, so the bias is not random either.
    """
    out: dict[str, dict[str, set[str]]] = {}
    for call in point_calls:
        if call.get("status") != "missing":
            continue
        for cls in (c.strip().upper() for c in (call.get("drug_class") or "").split("/") if c.strip()):
            out.setdefault(call["genome_id"], {}).setdefault(cls, set()).add(call.get("site_id", ""))
    return out


@dataclass(frozen=True)
class MissingRow:
    drug_class: str
    genomes_screened: int
    genomes_with_missing_site: int
    fraction_missing: float
    resistant_all_genomes: int
    prevalence_all_genomes: float
    resistant_complete_only: int
    prevalence_complete_only: float
    prevalence_shift: float
    sites: str


def missing_data_table(screened: set[str],
                       resistance: dict[str, dict[str, set[str]]],
                       missing: dict[str, dict[str, set[str]]]) -> list[MissingRow]:
    """Prevalence per class computed twice: over every screened genome, and
    over only the genomes where every site for that class was actually read.

    The gap between the two is the size of the assumption that missing means
    susceptible. Reporting it is what lets a reader judge the assumption
    instead of inheriting it.
    """
    classes = sorted({cls for genome in resistance.values() for cls in genome}
                     | {cls for genome in missing.values() for cls in genome})
    rows = []
    for cls in classes:
        incomplete = {g for g, found in missing.items() if cls in found and g in screened}
        complete = screened - incomplete
        resistant_all = {g for g in screened if resistance.get(g, {}).get(cls)}
        resistant_complete = resistant_all & complete
        prevalence_all = len(resistant_all) / len(screened) if screened else 0.0
        prevalence_complete = len(resistant_complete) / len(complete) if complete else 0.0
        sites = sorted({site for g in incomplete for site in missing[g][cls] if site})
        rows.append(MissingRow(
            cls, len(screened), len(incomplete),
            round(len(incomplete) / len(screened), 5) if screened else 0.0,
            len(resistant_all), round(prevalence_all, 5),
            len(resistant_complete), round(prevalence_complete, 5),
            round(prevalence_complete - prevalence_all, 5),
            ";".join(sites[:8])))
    return rows
