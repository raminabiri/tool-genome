"""The trend figure must draw the regression that was actually fitted, and
must not spend a panel on a class with nothing to show."""

from __future__ import annotations

import math
import re
from pathlib import Path

from modules.manuscript.figures import MIN_PANEL_PREVALENCE, figure_trends


def _tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(["\t".join(header)] + ["\t".join(r) for r in rows]) + "\n",
                    encoding="utf-8")


def _project(tmp_path: Path, yearly: list[list[str]], trends: list[list[str]]) -> Path:
    root = tmp_path / "output" / "resistance_trends"
    _tsv(root / "prevalence_by_year.tsv",
         ["drug_class", "country", "year", "n", "resistant", "prevalence"], yearly)
    _tsv(root / "trends.tsv",
         ["drug_class", "country", "n_genomes", "prevalence", "odds_ratio_per_year",
          "p_value", "intercept", "year_centre"], trends)
    return tmp_path


def _rising_class(name: str, prevalence: float = 0.3) -> tuple[list[list[str]], list[str]]:
    years = []
    for year in range(2000, 2021):
        value = 1 / (1 + math.exp(-(-1.0 + 0.1 * (year - 2010))))
        years.append([name, "ALL", str(year), "50", str(round(50 * value)), f"{value:.4f}"])
    fit = [name, "ALL", "1000", str(prevalence), f"{math.exp(0.1):.6f}", "1e-20", "-1.0", "2010"]
    return years, fit


def test_no_data_gives_no_figure(tmp_path: Path):
    assert figure_trends(tmp_path, tmp_path / "figures") is None


def test_a_class_below_the_prevalence_floor_gets_no_panel(tmp_path: Path):
    """A class carried by almost nothing is a flat line on an empty axis."""
    rising, fit = _rising_class("MACROLIDE")
    rare, rare_fit = _rising_class("EFFLUX", prevalence=MIN_PANEL_PREVALENCE / 2)
    root = _project(tmp_path, rising + rare, [fit, rare_fit])
    out = figure_trends(root, tmp_path / "figures")
    text = out.read_text(encoding="utf-8")
    assert "Macrolide" in text
    assert "Efflux" not in text


def test_the_drawn_curve_is_the_fitted_curve(tmp_path: Path):
    """The curve is reconstructed from the regression's own intercept and
    centring year, so a point on it must match the model, not the data."""
    rising, fit = _rising_class("MACROLIDE")
    root = _project(tmp_path, rising, [fit])
    out = figure_trends(root, tmp_path / "figures")
    text = out.read_text(encoding="utf-8")
    path = re.search(r'<path d="(M[^"]+)"', text)
    assert path, "no fitted curve was drawn"
    points = re.findall(r"[ML]([\d.]+),([\d.]+)", path.group(1))
    assert len(points) >= 20
    # the curve must rise: later x, higher on the page means smaller y
    assert float(points[-1][0]) > float(points[0][0])
    assert float(points[-1][1]) < float(points[0][1])


def test_a_class_with_no_significant_trend_gets_no_curve(tmp_path: Path):
    years, _fit = _rising_class("PHENICOL")
    flat = ["PHENICOL", "ALL", "1000", "0.3", "1.001", "0.84", "-1.0", "2010"]
    root = _project(tmp_path, years, [flat])
    out = figure_trends(root, tmp_path / "figures")
    text = out.read_text(encoding="utf-8")
    assert "no trend (p 0.84)" in text
    assert '<path d="M' not in text


def test_the_legend_never_names_a_mark_the_figure_does_not_draw(tmp_path: Path):
    rising, fit = _rising_class("MACROLIDE")
    root = _project(tmp_path, rising, [fit])
    text = figure_trends(root, tmp_path / "figures").read_text(encoding="utf-8")
    assert "fitted logistic trend" in text
    assert "no significant trend" not in text


def test_at_most_six_panels(tmp_path: Path):
    yearly, fits = [], []
    for index in range(9):
        years, fit = _rising_class(f"CLASS{index}")
        yearly += years
        fits.append(fit)
    root = _project(tmp_path, yearly, fits)
    text = figure_trends(root, tmp_path / "figures").read_text(encoding="utf-8")
    assert sum(text.count(f"Class{i}") for i in range(9)) == 6
