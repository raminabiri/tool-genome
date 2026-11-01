"""Build input/antibiotic_consumption.tsv for Resistance Emergence (phase 14)
from published country-level antibiotic consumption.

Source: Klein et al. 2024, PNAS 121:e2411919121, Dataset S1 -- antibiotic
consumption in DDDs by country, year (2016-2023) and class, 67 countries
(IQVIA MIDAS). Population: World Bank SP.POP.TOTL (API JSON). Output unit:
DDD per 1000 inhabitants per day (DID), mean over the years with data.

    python scripts/build_consumption_table.py <sd01.xlsx> <worldbank.json> <project_dir>

Only drug classes the AMR output uses are written (see CLASS_MAP); country
names are mapped to the project's metadata spelling (epi_metadata.tsv), and
unmatched names are reported. Metronidazole (NITROIMIDAZOLE) is not in this
dataset (ATC P01AB/J01XD is not broken out), so that class has no row.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pandas as pd

# Dataset class -> AMR drug_class of this pipeline.
CLASS_MAP = {
    "Macrolides And Similar Types": "MACROLIDE",
    "Fluoroquinolones": "QUINOLONE",
    "Tetracyclines And Combinations": "TETRACYCLINE",
    "Rifampicin/Rifamycin": "RIFAMYCIN",
    "Broad Spectrum Penicillins": "BETA-LACTAM",
}
# Dataset spelling -> metadata spelling, where title-casing is not enough.
COUNTRY_MAP = {
    "UNITED STATES": "USA",
    "VIETNAM": "Viet Nam",
    "TÜRKIYE": "Turkey",
    "SOUTH  KOREA": "South Korea",
    "UNITED KINGDOM": "United Kingdom",
    "UNITED ARAB EMIRATES": "United Arab Emirates",
    "CZECH REPUBLIC": "Czech Republic",
    "HONG KONG": "Hong Kong",
    "NEW ZEALAND": "New Zealand",
    "SAUDI ARABIA": "Saudi Arabia",
    "SOUTH AFRICA": "South Africa",
    "PUERTO RICO": "Puerto Rico",
}
# Dataset spelling -> World Bank ISO3, where the World Bank name differs.
ISO3 = {
    "USA": "USA", "Viet Nam": "VNM", "Turkey": "TUR", "South Korea": "KOR", "Russia": "RUS",
    "Hong Kong": "HKG", "Egypt": "EGY", "Slovakia": "SVK", "Czech Republic": "CZE", "Puerto Rico": "PRI",
}
# Not in the World Bank database: mid-year population (Taiwan DGBAS,
# 23.3-23.6 million over 2016-2023).
POPULATION_OVERRIDE = {"Taiwan": 23_450_000}
SKIP = {"CENTRAL AMERICA", "WEST AFRICA"}  # regional aggregates, no single country


def country_name(raw: str) -> str:
    return COUNTRY_MAP.get(raw, raw.strip().title())


def load_population(path: Path) -> tuple[dict[tuple[str, int], float], dict[tuple[str, int], float]]:
    """({(iso3, year): pop}, {(world bank name, year): pop})"""
    records = json.loads(path.read_text(encoding="utf-8"))[1]
    by_iso, by_name = {}, {}
    for r in records:
        if r["value"] is None:
            continue
        year = int(r["date"])
        by_iso[(r["countryiso3code"], year)] = float(r["value"])
        by_name[(r["country"]["value"], year)] = float(r["value"])
    return by_iso, by_name


def main() -> None:
    xlsx, wb_json, project = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    table = pd.read_excel(xlsx, header=2).iloc[:, 1:]
    years = [c for c in table.columns if isinstance(c, int)]
    by_iso, by_name = load_population(wb_json)
    with (project / "output" / "epidemiology" / "epi_metadata.tsv").open(encoding="utf-8") as handle:
        project_countries = {row["country"] for row in csv.DictReader(handle, delimiter="\t") if row.get("country")}

    rows, by_year, unmatched, no_population = [], [], set(), set()
    for _, record in table.iterrows():
        raw, cls = str(record["Country"]), record["Class"]
        if raw in SKIP or cls not in CLASS_MAP:
            continue
        country = country_name(raw)
        if country not in project_countries:
            unmatched.add(country)
        dids = []
        for year in years:
            ddd = record[year]
            # Look up by ISO3 only for listed names: World Bank aggregates
            # (regions, income groups) carry an empty ISO3 code.
            population = POPULATION_OVERRIDE.get(country) or (
                by_iso.get((ISO3[country], year)) if country in ISO3 else by_name.get((country, year)))
            if pd.isna(ddd) or not population:
                if not population:
                    no_population.add(country)
                continue
            did = float(ddd) / (population * 365) * 1000
            dids.append(did)
            by_year.append((country, CLASS_MAP[cls], year, did))
        if dids:
            rows.append((country, CLASS_MAP[cls], sum(dids) / len(dids), len(dids)))

    target = project / "input" / "antibiotic_consumption.tsv"
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8") as out:
        out.write("country\tdrug_class\tconsumption\tunit\tyears\tsource\n")
        for country, cls, did, n in sorted(rows):
            out.write(f"{country}\t{cls}\t{did:.4f}\tDDD per 1000 inhabitants per day\t{n}\t"
                      "Klein et al. 2024 PNAS (IQVIA MIDAS 2016-2023); World Bank population\n")
    with (project / "input" / "antibiotic_consumption_by_year.tsv").open("w", encoding="utf-8") as out:
        out.write("country\tdrug_class\tyear\tconsumption\n")
        for country, cls, year, did in sorted(by_year):
            out.write(f"{country}\t{cls}\t{year}\t{did:.4f}\n")
    print(f"{target}: {len(rows)} rows, {len({r[0] for r in rows})} countries")
    print("not in this project's metadata:", ", ".join(sorted(unmatched)) or "none")
    print("no population for:", ", ".join(sorted(no_population)) or "none")


if __name__ == "__main__":
    main()
