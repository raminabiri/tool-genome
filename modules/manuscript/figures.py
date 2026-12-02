"""Manuscript figures, drawn from the project's own output -- any organism.

One function per figure, each returning the file it wrote or None when the
inputs for it are not on disk yet, so a project that stopped after AMR gets
the figures it can support and no empty panels.

Form before colour, as the project's visualisation guidance requires: counts
by name are bars, a count against a count on one scale is a dot plot with a
legend, a relationship between two measures is a scatter in small multiples
(one panel per drug class, never one panel with six colours), and a
distribution over positions is a strip. No panel carries two y-scales.
"""

from __future__ import annotations

import math

import csv
from collections import Counter
from dataclasses import dataclass
from math import log10
from pathlib import Path

from modules.manuscript.palette_check import check_palette
from modules.manuscript.svg import (
    CATEGORICAL_SLOTS,
    SURFACE,
    categorical,
    INK,
    INK_SOFT,
    MARK_SOFT,
    PALETTE,
    SCATTER_PALETTE,
    Figure,
    Panel,
    nice_ticks,
    scale,
)

FIGURE_DIR = "figures"

# A class carried by fewer than this fraction of genomes gets no panel of its
# own: a flat line on an empty axis is not a result.
MIN_PANEL_PREVALENCE = 0.01


def _rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _int(value: str | None) -> int:
    try:
        return int(float(value))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return 0


def _float(value: str | None) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _bars(figure: Figure, panel: Panel, items: list[tuple[str, float]], colour: str,
          value_title: str, fmt=lambda v: f"{v:g}") -> None:
    """Horizontal bars, longest first, with the value at the end of each."""
    if not items:
        return
    high = max(value for _label, value in items)
    to_x = scale((0, high), (panel.left, panel.right - 34))
    step = panel.height / len(items)
    thickness = min(step - 4, 16)
    for index, (label, value) in enumerate(items):
        y = panel.top + index * step + (step - thickness) / 2
        figure.rect(panel.left, y, to_x(value) - panel.left, thickness, colour, radius=4)
        figure.text(panel.left - 7, y + thickness / 2 + 3, label, 9, INK_SOFT, anchor="end")
        figure.text(to_x(value) + 5, y + thickness / 2 + 3, fmt(value), 9, INK_SOFT)
    figure.line(panel.left, panel.top, panel.left, panel.bottom, MARK_SOFT, 1)
    figure.text(panel.left + panel.width / 2, panel.bottom + 18, value_title, 10, INK_SOFT,
                anchor="middle")


def figure_dataset(project_root: Path, out_dir: Path) -> Path | None:
    """Where the genomes come from, and when they were collected."""
    epi = _rows(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    if not epi:
        return None
    countries = Counter(r["country"] for r in epi if r.get("country"))
    years = Counter(r["collection_date"][:4] for r in epi
                    if len(r.get("collection_date") or "") >= 4
                    and r["collection_date"][:4].isdigit())
    if not countries:
        return None
    top = countries.most_common(15)
    rest = sum(countries.values()) - sum(count for _c, count in top)

    figure = Figure(880, 430)
    left = Panel(120, 60, 300, 330)
    figure.panel_title(left, "a", f"Genomes per country (top 15 of {len(countries)})")
    items = [(name, count) for name, count in top]
    if rest:
        items.append((f"other ({len(countries) - len(top)} countries)", rest))
    _bars(figure, left, items, PALETTE[0], "genomes")

    if years:
        right = Panel(520, 60, 320, 330)
        figure.panel_title(right, "b", "Genomes per collection year")
        ordered = sorted(years.items())
        high = max(years.values())
        to_y = scale((0, high), (right.bottom, right.top))
        ticks = nice_ticks(0, high, 4)
        figure.y_axis(right, to_y, ticks, "genomes")
        step = right.width / len(ordered)
        thickness = max(min(step - 1.5, 14), 1.0)
        for index, (year, count) in enumerate(ordered):
            x = right.left + index * step + (step - thickness) / 2
            figure.rect(x, to_y(count), thickness, right.bottom - to_y(count), PALETTE[0],
                        radius=min(4, thickness / 2))
        for index, (year, _count) in enumerate(ordered):
            if int(year) % 5 == 0:
                x = right.left + index * step + step / 2
                figure.text(x, right.bottom + 15, year, 9, INK_SOFT, anchor="middle")
        figure.line(right.left, right.bottom, right.right, right.bottom, MARK_SOFT, 1)
        figure.text(right.left + right.width / 2, right.bottom + 34, "collection year", 10,
                    INK_SOFT, anchor="middle")
    return figure.save(out_dir / "figure1_dataset.svg", "Genome collection")


def figure_emergence(project_root: Path, out_dir: Path) -> Path | None:
    """Independent gains against carriers, and how many gains stayed local."""
    origins = _rows(project_root / "output" / "resistance_emergence" / "determinant_origins.tsv")
    if not origins:
        return None
    geography = {r["determinant"]: r for r in
                 _rows(project_root / "output" / "resistance_emergence" / "determinant_geography.tsv")}
    ordered = sorted(origins, key=lambda r: -_int(r.get("carriers_in_tree")))
    figure = Figure(880, 60 + 26 * len(ordered) + 80)
    height = 26 * len(ordered)
    left = Panel(150, 60, 300, height)
    figure.panel_title(left, "a", "Carriers and independent gains on the tree")
    high = max(_int(r.get("carriers_in_tree")) for r in ordered)
    to_x = scale((0, high), (left.left, left.right))
    figure.x_axis(left, to_x, nice_ticks(0, high, 5), "genomes")
    for index, row in enumerate(ordered):
        y = left.top + index * 26 + 13
        carriers, gains = _int(row.get("carriers_in_tree")), _int(row.get("gains"))
        figure.text(left.left - 9, y + 3, row.get("determinant", ""), 9, INK_SOFT, anchor="end")
        figure.line(to_x(min(gains, carriers)), y, to_x(max(gains, carriers)), y, MARK_SOFT, 2)
        figure.circle(to_x(carriers), y, 4.5, PALETTE[0])
        figure.circle(to_x(gains), y, 4.5, PALETTE[1])
    figure.legend_row(left.left, left.bottom + 52,
                      [("carriers", PALETTE[0]), ("independent gains", PALETTE[1])], gap=130)

    if geography:
        right = Panel(560, 60, 250, height)
        figure.panel_title(right, "b", "Gains confined to a single country")
        to_pct = scale((0, 100), (right.left, right.right - 30))
        figure.x_axis(right, to_pct, [0, 50, 100], "% of gains", lambda v: f"{v:g}%")
        for index, row in enumerate(ordered):
            geo = geography.get(row.get("determinant", ""))
            if not geo:
                continue
            gains = _int(geo.get("gains"))
            single = _int(geo.get("gains_single_country"))
            y = right.top + index * 26 + 13
            if not gains or not _int(geo.get("countries")):
                # No country metadata: absent data is not a 100% result.
                figure.text(right.left, y + 3, "no country metadata", 9, MARK_SOFT)
                continue
            share = 100 * single / gains
            figure.rect(right.left, y - 7, to_pct(share) - right.left, 14, PALETTE[2], radius=4)
            figure.text(to_pct(share) + 5, y + 3, f"{share:.0f}% ({geo.get('countries', '')} countries)",
                        9, INK_SOFT)
    return figure.save(out_dir / "figure2_emergence.svg", "Repeated emergence")


def figure_validation(project_root: Path, out_dir: Path) -> Path | None:
    """Genotypic calls against measured MICs, and the effect of carrying more
    than one determinant."""
    from modules.manuscript.draft import measured_by_determinant_count, measured_vs_genotypic, read_organism

    agreements = measured_vs_genotypic(project_root)
    if not agreements:
        return None
    counted = measured_by_determinant_count(project_root, read_organism(project_root))
    figure = Figure(880, 460)
    left = Panel(120, 60, 300, 290)
    figure.panel_title(left, "a", "Genotypic call against measured susceptibility")
    to_y = scale((0, 100), (left.bottom, left.top))
    figure.y_axis(left, to_y, [0, 25, 50, 75, 100], "% of genomes", lambda v: f"{v:g}")
    step = left.width / len(agreements)
    for index, row in enumerate(agreements):
        base = left.left + index * step
        for offset, (value, colour) in enumerate((
                (row.sensitivity, PALETTE[0]), (row.specificity, PALETTE[1]))):
            if value is None:
                continue
            width = step / 2 - 8
            x = base + 4 + offset * (width + 2)
            figure.rect(x, to_y(100 * value), width, left.bottom - to_y(100 * value), colour, radius=4)
            figure.bar_value(x + width / 2, to_y(100 * value), left, f"{100 * value:.0f}")
        figure.text(base + step / 2, left.bottom + 14, row.drug_class, 8, INK_SOFT,
                    anchor="end", rotate=-35)
    figure.legend_row(left.left, left.bottom + 62,
                      [("sensitivity", PALETTE[0]), ("specificity", PALETTE[1])])

    if counted:
        right = Panel(540, 60, 290, 290)
        figure.panel_title(right, "b", "Measured resistance by determinants carried")
        to_y2 = scale((0, 100), (right.bottom, right.top))
        figure.y_axis(right, to_y2, [0, 25, 50, 75, 100], "% resistant", lambda v: f"{v:g}")
        classes = [(cls, rows) for cls, (rows, _p) in counted.items() if len(rows) > 1]
        if classes:
            step2 = right.width / len(classes)
            for index, (cls, rows) in enumerate(classes):
                base = right.left + index * step2
                for offset, row in enumerate(rows[:3]):
                    if not row.genomes:
                        continue
                    share = 100 * row.measured_resistant / row.genomes
                    width = step2 / 3 - 4
                    x = base + 2 + offset * (width + 2)
                    figure.rect(x, to_y2(share), width, right.bottom - to_y2(share),
                                PALETTE[offset], radius=4)
                    figure.bar_value(x + width / 2, to_y2(share), right, f"{share:.0f}")
                figure.text(base + step2 / 2, right.bottom + 14, cls, 8, INK_SOFT,
                            anchor="end", rotate=-35)
            figure.legend_row(right.left, right.bottom + 62,
                              [("no determinant", PALETTE[0]), ("one", PALETTE[1]),
                               ("two or more", PALETTE[2])], gap=95)
    return figure.save(out_dir / "figure5_validation.svg", "Genotype against phenotype")


def figure_consumption(project_root: Path, out_dir: Path) -> Path | None:
    """Country resistance against national consumption, one panel per drug
    class -- small multiples rather than six colours in one panel."""
    root = project_root / "output" / "resistance_emergence"
    points = _rows(root / "consumption_by_country.tsv")
    if not points:
        return None
    stats = {r["drug_class"]: r for r in _rows(root / "consumption_association.tsv")
             if r.get("subset") == "all"}
    by_class: dict[str, list[tuple[float, float, str]]] = {}
    for row in points:
        consumption, prevalence = _float(row.get("consumption")), _float(row.get("prevalence"))
        if consumption is None or prevalence is None:
            continue
        by_class.setdefault(row.get("drug_class", ""), []).append(
            (consumption, 100 * prevalence, row.get("country", "")))
    classes = [(cls, values) for cls, values in sorted(by_class.items()) if len(values) >= 4]
    if not classes:
        return None
    columns = min(len(classes), 3)
    rows_n = (len(classes) + columns - 1) // columns
    width, height = 110 + columns * 250, 70 + rows_n * 250
    figure = Figure(width, height)
    for index, (cls, values) in enumerate(classes):
        column, row_index = index % columns, index // columns
        panel = Panel(100 + column * 250, 70 + row_index * 250, 180, 170)
        stat = stats.get(cls, {})
        rho, p = _float(stat.get("spearman_rho")), _float(stat.get("spearman_p"))
        subtitle = (f"rho {rho:.2f}, p {p:.3g} ({len(values)} countries)"
                    if rho is not None and p is not None else f"{len(values)} countries")
        figure.panel_title(panel, cls.title(), subtitle)
        xs = [v[0] for v in values]
        to_x = scale((0, max(xs)), (panel.left, panel.right))
        to_y = scale((0, 100), (panel.bottom, panel.top))
        figure.y_axis(panel, to_y, [0, 50, 100], "% resistant" if column == 0 else "",
                      lambda v: f"{v:g}")
        figure.x_axis(panel, to_x, nice_ticks(0, max(xs), 3), "consumption (DID)")
        for consumption, prevalence, _country in values:
            figure.circle(to_x(consumption), to_y(prevalence), 4, SCATTER_PALETTE[0])
    return figure.save(out_dir / "figure4_consumption.svg", "Consumption and resistance")


def figure_gwas(project_root: Path, out_dir: Path) -> Path | None:
    """Where the significant variants sit: one dot per hit, grouped by the
    gene it falls in, with catalogued sites marked."""
    hits = _rows(project_root / "output" / "gwas" / "hits_annotated.tsv")
    if not hits:
        return None
    genes: dict[str, list[tuple[float, bool]]] = {}
    for row in hits:
        p = _float(row.get("lrt_pvalue"))
        gene = row.get("gene_product") or row.get("catalog_gene") or "unassigned"
        if p is None:
            continue
        # p underflows to 0 for the strongest hits; cap at the smallest
        # representable value so the point is drawn at the top, not dropped.
        value = -log10(p) if p > 0 else 320.0
        genes.setdefault(gene[:38], []).append((value, bool(row.get("known_site"))))
    ordered = sorted(genes.items(), key=lambda kv: -len(kv[1]))[:14]
    if not ordered:
        return None
    figure = Figure(900, 460)
    panel = Panel(90, 70, 780, 250)
    figure.panel_title(panel, "", "Significant variants by the gene they fall in")
    high = max(value for _gene, values in ordered for value, _known in values)
    to_y = scale((0, high), (panel.bottom, panel.top))
    figure.y_axis(panel, to_y, nice_ticks(0, high, 5), "-log10 p")
    step = panel.width / len(ordered)
    for index, (gene, values) in enumerate(ordered):
        centre = panel.left + index * step + step / 2
        spread = min(step / 2 - 6, 16)
        for offset, (value, known) in enumerate(sorted(values)):
            jitter = ((offset % 7) - 3) / 3 * spread
            figure.circle(centre + jitter, to_y(value), 3.5,
                          PALETTE[1] if known else PALETTE[0], stroke_width=1)
        figure.text(centre, panel.bottom + 14, gene, 8, INK_SOFT, anchor="end", rotate=-35)
    figure.legend_row(panel.left, panel.bottom + 130,
                      [("variant", PALETTE[0]), ("on a catalogued resistance site", PALETTE[1])],
                      gap=150)
    if any(value >= 320 for _gene, values in ordered for value, _known in values):
        # The strongest p values underflow to zero in double precision; the
        # figure must say so rather than imply an exact height.
        y = to_y(320.0)
        figure.line(panel.left, y, panel.right, y, MARK_SOFT, 1, dash="3 3")
        figure.text(panel.right, y - 6, "p below double precision", 8, INK_SOFT, anchor="end")
    return figure.save(out_dir / "figure3_gwas.svg", "Association results")


def _layout(tree, order: list[int]) -> tuple[dict[int, float], dict[int, float], float]:
    """x by distance from the root, y by tip order; internal nodes centred."""
    depth: dict[int, float] = {0: 0.0}
    for node in reversed(order):  # root first
        for child in tree.children[node]:
            depth[child] = depth[node] + max(tree.length[child], 0.0)
    y: dict[int, float] = {}
    counter = 0
    for node in order:  # children before parents
        if not tree.children[node]:
            y[node] = float(counter)
            counter += 1
        else:
            kids = tree.children[node]
            y[node] = sum(y[k] for k in kids) / len(kids)
    return depth, y, float(counter)


def figure_tree(project_root: Path, out_dir: Path, determinants: int = 6) -> Path | None:
    """The core-genome tree with determinant carriage beside it.

    Tips are not labelled -- at this scale a label per genome is unreadable
    and the point of the panel is the pattern: whether carriage sits in a
    few clades or is scattered over the whole tree.
    """
    from modules.epidemiology.resistance_emergence import (
        EXCLUSIONS_FILE,
        drop_determinants,
        midpoint_root,
        parse_newick,
        read_exclusions,
    )
    from modules.epidemiology.resistance_trends import (
        DEFAULT_EVIDENCE_LEVELS,
        resistance_by_genome,
    )

    treefile = project_root / "output" / "phylogeny" / "tree.treefile"
    if not treefile.is_file():
        return None
    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
    order = tree.postorder
    depth, y_of, tip_count = _layout(tree, order)
    if tip_count < 4:
        return None
    amr = project_root / "output" / "amr"
    resistance = resistance_by_genome(_rows(amr / "amr_hits.tsv"),
                                      _rows(amr / "point_mutation_calls.tsv"),
                                      DEFAULT_EVIDENCE_LEVELS)
    resistance, _excluded = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    tip_index = tree.tips()
    carriage: dict[str, set[int]] = {}
    for genome, classes in resistance.items():
        node = tip_index.get(genome)
        if node is None:
            continue
        for found in classes.values():
            for determinant in found:
                carriage.setdefault(determinant, set()).add(node)
    top = sorted(carriage.items(), key=lambda kv: -len(kv[1]))[:determinants]
    if not top:
        return None

    tip_gap = max(min(900 / tip_count, 3.0), 0.55)
    plot_height = tip_count * tip_gap
    column_width = 13
    matrix_width = len(top) * column_width
    figure = Figure(760 + matrix_width, plot_height + 150)
    panel = Panel(60, 90, 560, plot_height)
    figure.panel_title(panel, "", f"Core-genome tree of {int(tip_count)} genomes, "
                                 f"with carriage of the {len(top)} most common determinants")
    max_depth = max(depth.values()) or 1.0
    to_x = scale((0, max_depth), (panel.left, panel.right))
    to_y = scale((0, tip_count - 1), (panel.top, panel.bottom))
    segments = []
    for node in order:
        if node == 0:
            continue
        parent = tree.parent[node]
        x1, x2 = to_x(depth[parent]), to_x(depth[node])
        y1, y2 = to_y(y_of[parent]), to_y(y_of[node])
        segments.append(f"M{x1:.1f},{y1:.1f}L{x1:.1f},{y2:.1f}L{x2:.1f},{y2:.1f}")
    figure.path("".join(segments), INK_SOFT, 0.35)

    # One hue for the whole matrix. Each column carries its own label directly
    # above it, so colour here would encode nothing that position does not
    # already encode -- and cycling a palette across more columns than it has
    # hues gives two determinants the same colour, which does mislead.
    for column, (determinant, nodes) in enumerate(top):
        x = panel.right + 24 + column * column_width
        colour = categorical(0)
        figure.text(x + 4, panel.top - 8, determinant, 8, INK_SOFT, anchor="start", rotate=-55)
        for node in nodes:
            figure.rect(x, to_y(y_of[node]) - tip_gap / 2, column_width - 3,
                        max(tip_gap, 1.1), colour)
    scale_length = max_depth / 5
    bar_y = panel.bottom + 26
    figure.line(panel.left, bar_y, to_x(scale_length), bar_y, INK, 1.5)
    figure.text(panel.left, bar_y + 13, f"{scale_length:.3g} substitutions per site", 8, INK_SOFT)
    return figure.save(out_dir / "figure0_tree.svg", "Core-genome tree")


def figure_trends(project_root: Path, out_dir: Path) -> Path | None:
    """Genotypic resistance against collection year, one panel per drug class.

    Small multiples rather than one panel with five hues: the classes differ
    by an order of magnitude in prevalence, so a shared y-axis would flatten
    the rare ones into the baseline, and five lines in one frame is exactly
    where colour stops being readable.

    Each point is a year, drawn with its area proportional to how many
    genomes that year holds, because a single-genome year and a 400-genome
    year must not look alike. The fitted odds ratio per year is printed on
    the panel, so the picture and the test cannot disagree.
    """
    root = project_root / "output" / "resistance_trends"
    yearly = _rows(root / "prevalence_by_year.tsv")
    if not yearly:
        return None
    fits = {r["drug_class"]: r for r in _rows(root / "trends.tsv") if r.get("country") == "ALL"}

    by_class: dict[str, list[tuple[int, float, int]]] = {}
    for row in yearly:
        if row.get("country") != "ALL":
            continue
        year, n = _int(row.get("year")), _int(row.get("n"))
        prevalence = _float(row.get("prevalence"))
        if not year or not n or prevalence is None:
            continue
        by_class.setdefault(row.get("drug_class", ""), []).append((year, 100 * prevalence, n))

    # Panels are a scarce resource: a class carried by almost no genome is a
    # flat line at zero that teaches nothing, so significance and then size of
    # the rise decide who gets one, and the leading panel is the result the
    # Results text leads with.
    def fitted(cls: str) -> tuple[int, float]:
        fit = fits.get(cls, {})
        p_value = _float(fit.get("p_value"))
        odds = _float(fit.get("odds_ratio_per_year")) or 0.0
        return (1 if p_value is not None and p_value < 0.05 else 0, odds)

    classes = [(cls, points) for cls, points in by_class.items()
               if len(points) >= 5 and _float(fits.get(cls, {}).get("p_value")) is not None
               and (_float(fits.get(cls, {}).get("prevalence")) or 0) >= MIN_PANEL_PREVALENCE]
    classes.sort(key=lambda item: (-fitted(item[0])[0], -fitted(item[0])[1]))
    classes = classes[:6]
    if not classes:
        return None

    columns = min(len(classes), 3)
    rows_n = (len(classes) + columns - 1) // columns
    figure = Figure(110 + columns * 250, 80 + rows_n * 250)
    all_years = [year for _cls, points in classes for year, _p, _n in points]
    span = (min(all_years), max(all_years))
    biggest = max(n for _cls, points in classes for _y, _p, n in points) or 1

    for index, (cls, points) in enumerate(classes):
        column, row_index = index % columns, index // columns
        panel = Panel(100 + column * 250, 80 + row_index * 250, 180, 170)
        fit = fits.get(cls, {})
        odds, p_value = _float(fit.get("odds_ratio_per_year")), _float(fit.get("p_value"))
        significant = p_value is not None and p_value < 0.05
        subtitle = (f"{'+' if odds > 1 else ''}{(odds - 1) * 100:.1f}%/year, p {p_value:.2g}"
                    if odds and p_value is not None else "not fitted")
        if odds and p_value is not None and not significant:
            subtitle = f"no trend (p {p_value:.2g})"
        figure.panel_title(panel, cls.title(), subtitle)

        ceiling = max(max(prevalence for _y, prevalence, _n in points), 5.0)
        to_x = scale(span, (panel.left, panel.right))
        to_y = scale((0, ceiling), (panel.bottom, panel.top))
        ticks = nice_ticks(0, ceiling, 3)
        figure.y_axis(panel, to_y, ticks, "% resistant" if column == 0 else "", lambda v: f"{v:g}")
        figure.x_axis(panel, to_x, nice_ticks(span[0], span[1], 3), "collection year",
                      lambda v: f"{int(v)}")

        for year, prevalence, n in sorted(points):
            # area, not radius, carries the sample size
            radius = 1.6 + 4.4 * (n / biggest) ** 0.5
            figure.circle(to_x(year), to_y(prevalence), radius,
                          categorical(0) if significant else MARK_SOFT)

        # The curve drawn is the curve that was fitted: the regression's own
        # intercept and centring year come from trends.tsv, so the picture
        # cannot quietly disagree with the test printed above it.
        intercept = _float(fit.get("intercept"))
        centre = _float(fit.get("year_centre"))
        if odds and significant and intercept is not None and centre is not None:
            slope = math.log(odds)
            first = min(year for year, _p, _n in points)
            last = max(year for year, _p, _n in points)
            steps = 60
            path = []
            for step in range(steps + 1):
                year = first + (last - first) * step / steps
                value = 100 / (1 + math.exp(-(intercept + slope * (year - centre))))
                path.append(f"{'M' if step == 0 else 'L'}{to_x(year):.1f},"
                            f"{to_y(min(value, ceiling)):.1f}")
            figure.path("".join(path), categorical(1), 2)

    # Only what the figure actually draws: a legend entry with nothing to
    # point at sends the reader looking for a mark that is not there.
    entries = []
    if any(_float(fits.get(cls, {}).get("p_value")) < 0.05 for cls, _points in classes):
        entries.append(("year with a fitted rise", categorical(0)))
        entries.append(("fitted logistic trend", categorical(1)))
    if any(_float(fits.get(cls, {}).get("p_value")) >= 0.05 for cls, _points in classes):
        entries.append(("no significant trend", MARK_SOFT))
    entries.append(("point area = genomes that year", MARK_SOFT))
    figure.legend_row(100, 80 + rows_n * 250 - 24, entries, gap=175)
    return figure.save(out_dir / "figure6_trends.svg", "Resistance over time")


def figure_protein_lm(project_root: Path, out_dir: Path) -> Path | None:
    """What the loss-of-function calls get right against measured phenotype.

    Two panels, because the interesting comparison is between predictors
    rather than inside one. Panel a is sensitivity against specificity, so a
    predictor that buys sensitivity by calling everything positive sits
    visibly in the corner where it belongs. Panel b is the 2x2 outcome of
    each predictor as a stacked bar, which is the same information a reader
    would otherwise have to reconstruct from four numbers in a table.
    """
    rows = _rows(project_root / "output" / "protein_lm" / "lof_validation.tsv")
    if not rows:
        return None

    figure = Figure(940, 110 + 46 * len(rows) + 56)
    left = Panel(110, 70, 240, 240)
    figure.panel_title(left, "a", "Sensitivity against specificity")
    to_x = scale((0, 1), (left.left, left.right))
    to_y = scale((0, 1), (left.bottom, left.top))
    figure.y_axis(left, to_y, [0, 0.5, 1.0], "sensitivity", lambda v: f"{v:g}")
    figure.x_axis(left, to_x, [0, 0.5, 1.0], "specificity", lambda v: f"{v:g}")
    # the diagonal a coin would sit on
    figure.line(to_x(0), to_y(1), to_x(1), to_y(0), MARK_SOFT, 1)

    # Colour separates what the model contributed from what the sequence
    # already showed -- the one comparison the panel exists to make.
    evidences = []
    for row in rows:
        if row.get("evidence") not in evidences:
            evidences.append(row.get("evidence"))
    # Numbered, not named: six labels on a 240px square collide whatever the
    # offsets, and the numbers key straight to the rows of panel b.
    for index, row in enumerate(rows, start=1):
        sensitivity = _float(row.get("sensitivity")) or 0.0
        specificity = _float(row.get("specificity")) or 0.0
        colour = categorical(evidences.index(row.get("evidence")))
        figure.circle(to_x(specificity), to_y(sensitivity), 6, colour)
        figure.text(to_x(specificity), to_y(sensitivity) + 3, str(index), 8, SURFACE,
                    anchor="middle")
    figure.legend_row(left.left - 10, left.bottom + 46,
                      [(name, categorical(index)) for index, name in enumerate(evidences)],
                      gap=140)

    right = Panel(500, 70, 330, 46 * len(rows))
    figure.panel_title(right, "b", f"Calls against measured phenotype (n = {rows[0].get('genomes', '')})")
    total = _int(rows[0].get("genomes")) or 1
    to_w = scale((0, total), (right.left, right.right))
    parts = [("true_positive", "correctly called resistant"),
             ("false_positive", "susceptible, called resistant"),
             ("false_negative", "resistant, missed"),
             ("true_negative", "correctly called susceptible")]
    for index, row in enumerate(rows):
        y = right.top + index * 46
        figure.text(right.left - 8, y + 12, f"{index + 1}. " + row.get("predictor", ""),
                    8, INK, anchor="end")
        x = right.left
        for slot, (field, _label) in enumerate(parts):
            count = _int(row.get(field)) or 0
            width = to_w(count) - right.left
            if width <= 0:
                continue
            # a 2px gap between segments, as the mark spec asks
            figure.rect(x, y + 18, max(width - 2, 1), 14, categorical(slot))
            x += width
        figure.text(right.right + 6, y + 29,
                    f"PPV {100 * (_float(row.get('ppv')) or 0):.0f}%", 8, INK_SOFT, anchor="start")
    base = right.top + 46 * len(rows) + 20
    entries = [(label, categorical(slot)) for slot, (_f, label) in enumerate(parts)]
    figure.legend_row(right.left, base, entries[:2], gap=200)
    figure.legend_row(right.left, base + 18, entries[2:], gap=200)
    return figure.save(out_dir / "figure7_protein_lm.svg", "Loss-of-function calls against phenotype")


def figure_recombination(project_root: Path, out_dir: Path) -> Path | None:
    summary = _rows(project_root / "output" / "recombination" / "recombination_summary.tsv")
    origins = _rows(project_root / "output" / "recombination" / "origins_vs_recombination.tsv")
    if not summary or not origins:
        return None

    result = summary[0]
    ordered = sorted(origins, key=lambda row: -_int(row.get("carriers_raw")))
    if not ordered:
        return None

    changed = sum(row.get("survives") != "survives the correction" for row in ordered)
    figure = Figure(1040, 480)
    left = Panel(170, 90, 300, 220)
    ratio = _float(result.get("r_over_m"))
    branches = _int(result.get("branches"))
    ratio_label = f"{ratio:g}" if ratio is not None else "n/a"
    figure.panel_title(left, "a", f"Recombination signal; r/m {ratio_label} across {branches} branches")
    fractions = [
        ("Whole-tree union", 100 * (_float(result.get("recombinant_fraction")) or 0)),
        ("Median branch", 100 * (_float(result.get("branch_fraction_median")) or 0)),
        ("Maximum branch", 100 * (_float(result.get("branch_fraction_max")) or 0)),
    ]
    _bars(figure, left, fractions, PALETTE[0], "alignment sites (%)", lambda value: f"{value:.2f}%")

    right = Panel(620, 90, 340, 26 * len(ordered))
    figure.panel_title(
        right,
        "b",
        f"Resistance origins before/after correction; {changed} pattern(s) changed",
    )
    max_gains = max(
        1,
        *(_int(row.get("gains_raw")) for row in ordered),
        *(_int(row.get("gains_filtered")) for row in ordered),
    )
    to_x = scale((0, max_gains), (right.left, right.right))
    figure.x_axis(right, to_x, nice_ticks(0, max_gains, 4), "independent gains")
    for index, row in enumerate(ordered):
        y = right.top + index * 26 + 13
        raw = _int(row.get("gains_raw"))
        filtered = _int(row.get("gains_filtered"))
        figure.text(right.left - 8, y + 3, row.get("determinant", ""), 8, INK_SOFT, anchor="end")
        figure.line(to_x(raw), y, to_x(filtered), y, MARK_SOFT, 2)
        figure.circle(to_x(raw), y, 4, PALETTE[0])
        figure.circle(to_x(filtered), y, 4, PALETTE[1])
    figure.legend_row(
        right.left,
        right.bottom + 35,
        [("original tree", PALETTE[0]), ("recombination-filtered tree", PALETTE[1])],
        gap=190,
    )
    return figure.save(out_dir / "figure8_recombination.svg", "Recombination correction")


def figure_pangenome(project_root: Path, out_dir: Path) -> Path | None:
    stats = _rows(project_root / "output" / "pangenomics" / "pangenome_stats.tsv")
    if not stats:
        return None
    counts = [
        ("Core", _int(stats[0].get("core_genes")), PALETTE[0]),
        ("Soft core", _int(stats[0].get("soft_core_genes")), PALETTE[1]),
        ("Shell", _int(stats[0].get("shell_genes")), PALETTE[2]),
        ("Cloud", _int(stats[0].get("cloud_genes")), PALETTE[3]),
    ]
    max_count = max((value for _label, value, _colour in counts), default=0)
    if max_count == 0:
        return None

    numbers = {
        row.get("key", ""): row.get("value", "")
        for row in _rows(project_root / "output" / "manuscript" / "numbers.tsv")
    }
    figure = Figure(1040, 430)
    left = Panel(145, 90, 390, 240)
    total = sum(value for _label, value, _colour in counts)
    figure.panel_title(left, "a", f"Gene-family occupancy; {total} total")
    to_x = scale((0, max_count), (left.left, left.right - 42))
    for index, (label, value, colour) in enumerate(counts):
        y = left.top + index * 52 + 8
        figure.text(left.left - 10, y + 10, label, 10, INK_SOFT, anchor="end")
        figure.rect(left.left, y, to_x(value) - left.left, 22, colour, radius=4)
        figure.text(to_x(value) + 6, y + 15, f"{value:,}", 9, INK_SOFT)
    figure.line(left.left, left.top, left.left, left.bottom, MARK_SOFT, 1)
    figure.text(left.left + left.width / 2, left.bottom + 20, "gene families", 10, INK_SOFT,
                anchor="middle")

    right = Panel(635, 90, 330, 240)
    figure.panel_title(right, "b", "Singletons: assembly-fragment warning")
    metrics = (
        ("Median singleton length", numbers.get("singleton_median_nt"), " nt"),
        ("Median core-family length", numbers.get("core_median_nt"), " nt"),
        ("Singletons shorter than 300 nt", numbers.get("singleton_short_pct"), ""),
        ("Singletons annotated hypothetical", numbers.get("singleton_hypothetical_pct"), ""),
    )
    for index, (label, value, suffix) in enumerate(metrics):
        if not value:
            continue
        shown = f"{value}{suffix}" if suffix else (
            value if value.endswith("%") else f"{value}%"
        )
        y = right.top + 34 + index * 43
        figure.text(right.left, y, label, 9, INK_SOFT)
        figure.text(right.right, y, shown, 10, INK, anchor="end")
    return figure.save(out_dir / "figure9_pangenome.svg", "Pangenome occupancy and singleton diagnostics")


def figure_sequence_typing(project_root: Path, out_dir: Path) -> Path | None:
    calls = _rows(project_root / "output" / "typing" / "mlst_calls.tsv")
    if not calls:
        return None
    unresolved = sum(row.get("st", "").strip() in {"", "-", "NA", "None"} for row in calls)
    assigned = len(calls) - unresolved
    total = len(calls)
    high = max(assigned, unresolved, 1)
    figure = Figure(760, 300)
    panel = Panel(190, 90, 420, 120)
    figure.panel_title(panel, "", f"Seven-locus MLST assignment across {total:,} genomes")
    to_x = scale((0, high), (panel.left, panel.right - 55))
    for index, (label, value, colour) in enumerate((
        ("ST assigned", assigned, PALETTE[0]),
        ("Unresolved", unresolved, MARK_SOFT),
    )):
        y = panel.top + index * 48 + 4
        figure.text(panel.left - 10, y + 12, label, 10, INK_SOFT, anchor="end")
        figure.rect(panel.left, y, to_x(value) - panel.left, 26, colour, radius=4)
        figure.text(to_x(value) + 6, y + 17, f"{value:,}", 10, INK_SOFT)
    figure.line(panel.left, panel.top, panel.left, panel.bottom, MARK_SOFT, 1)
    figure.text(panel.left + panel.width / 2, panel.bottom + 20, "genomes", 10, INK_SOFT,
                anchor="middle")
    return figure.save(out_dir / "figure10_sequence_typing.svg", "Sequence typing results")


@dataclass(frozen=True)
class FigureSummary:
    output_dir: Path
    written: tuple[str, ...]
    skipped: tuple[str, ...]
    palette_failures: int = 0
    palette_warnings: int = 0


def run_figures(project_root: Path) -> FigureSummary:
    """Every figure the project's data supports."""
    out_dir = project_root / "output" / "manuscript" / FIGURE_DIR
    builders = (
        figure_tree,
        figure_dataset,
        figure_emergence,
        figure_gwas,
        figure_consumption,
        figure_validation,
        figure_trends,
        figure_protein_lm,
        figure_recombination,
        figure_pangenome,
        figure_sequence_typing,
    )
    written, skipped = [], []
    for builder in builders:
        try:
            result = builder(project_root, out_dir)
        except (OSError, ValueError, KeyError, IndexError) as exc:  # one bad panel must not stop the rest
            skipped.append(f"{builder.__name__}: {exc}")
            continue
        (written if result else skipped).append(result.name if result else builder.__name__)

    # The palette is checked on every run, not once by hand: a figure that a
    # colour-blind reader cannot read is a figure the journal will send back,
    # and the check is arithmetic, so there is no reason to trust memory.
    report = check_palette(PALETTE[:CATEGORICAL_SLOTS], SURFACE)
    scatter = check_palette(SCATTER_PALETTE, SURFACE, adjacent_only=False)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "palette_check.tsv").write_text(
        "# categorical slots used in order\n" + report.as_table()
        + "# scatter palette, every pair in play at once\n" + scatter.as_table(),
        encoding="utf-8")
    failures = len(report.failures) + len(scatter.failures)
    warnings = (len(report.conditional) + len(scatter.conditional)
                + sum(1 for c in report.contrasts if c.status == "WARN"))
    return FigureSummary(out_dir, tuple(written), tuple(skipped), failures, warnings)
