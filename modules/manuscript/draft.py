"""Manuscript draft -- for ANY organism, from whatever output is on disk.

Writes the parts of a paper that are decidable from the data: Methods
(what was run, on what, with which parameters and thresholds) and Results
(the numbers, with their source file). It does not write the parts that
need a library and a judgement -- the biological interpretation, the
literature context, the clinical claim -- and it never silently invents
them: every sentence that a human must check carries a review mark.

    one mark   verify a number or a tool version against the source file
    two marks  a methodological choice the author must own (a threshold,
               an exclusion, a model)
    three marks  a claim this pipeline CANNOT support on its own
               (causality, novelty, clinical relevance, literature)

The marks are also written as a checklist (one row per mark, with what to
check and where the number came from) and every number used in the text
is written to numbers.tsv with its source file, so a reviewer can audit
the draft without rerunning anything.

Sections appear only when their input exists: a project that stopped
after AMR gets a dataset + resistance paper, not empty headings.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from statistics import median

from modules.amr.point_mutations import catalog_dir_for, load_catalog
from modules.epidemiology.resistance_emergence import (
    EXCLUSIONS_FILE,
    drop_determinants,
    read_exclusions,
)
from modules.epidemiology.resistance_trends import (
    DEFAULT_EVIDENCE_LEVELS,
    MISSING_FILE,
    resistance_by_genome,
)
from modules.phylogenomics.population_structure import LINEAGE_RANGE, is_country
from modules.phylogenomics.recombination import OUTPUT_DIR as RECOMBINATION_DIR
from modules.manuscript.tool_versions import VERSIONS_FILE, run_tool_versions
from modules.manuscript.completion import (
    AUDIT_FILE,
    BRIEF_FILE,
    COMPLETION_FILE,
    audit_completion,
    completion_brief,
    write_audit,
)
from modules.manuscript.review_packet import build_packet, read_findings
from modules.pangenomics.ppanggolin_screen import describe_parameters as ppanggolin_parameters
from modules.phylogenomics.iqtree_screen import parse_run_details
from modules.qc.filtering import CRITERIA_FILE
from modules.ml_prediction.lof_validation import VALIDATION_FILE
from modules.ml_prediction.protein_lm import LLR_THRESHOLD
from modules.utils.association import fisher_exact_greater_p

MARK = "⚑"  # flag
LEVEL_MEANING = {
    1: "verify this number or version against the source file",
    2: "a methodological choice the author must own",
    3: "a claim the pipeline cannot support -- needs the literature or an experiment",
}

# Every mark carries a KIND as well as a level, because the level only says
# how urgent a passage is, not what doing something about it involves. The
# kind splits one long list into the work the pipeline can still do and the
# work only the author can, which is the difference between a to-do list and
# a wall of flags.
KIND_MEANING = {
    "A": "ANALYSIS -- more computation, a test or more data would settle this; the pipeline can do it",
    "K": "COMPARISON -- needs checking against published work on this species",
    "C": "CITATION -- needs a reference",
    "W": "WRITING -- a decision or an explanation only the author can give",
    "X": "UNSUPPORTED -- the data do not carry this claim as written; a reviewer will challenge it",
    "S": "SUGGESTED -- raised by a review of the draft, not by the pipeline; verify before acting",
    "D": "DRAFTED PROSE -- written by hand or by a model in the completion file, not generated "
         "from the data; every number and every reference in it is the author's to confirm",
}
KIND_OWNER = {
    # A review's findings are a reading of the draft, not a measurement of it.
    # They are the author's to judge, and they are listed last, because an
    # unverified suggestion must never outrank something the pipeline measured.
    "S": "author, after verifying the suggestion",
    "D": "author, who owns every sentence of it",
    "A": "pipeline",
    "K": "author, with the literature",
    "C": "author, with the literature",
    "W": "author",
    "X": "author",
}
KIND_ORDER = ("X", "A", "K", "C", "W", "S", "D")
MEASURED_FILE = "measured_phenotypes.tsv"
MANUSCRIPT_FILE = "manuscript.md"
CHECKLIST_FILE = "review_checklist.tsv"
NUMBERS_FILE = "numbers.tsv"


@dataclass(frozen=True)
class ReviewNote:
    marker_id: str
    level: int
    kind: str
    section: str
    claim: str
    what_to_check: str
    source: str

    @property
    def tag(self) -> str:
        """The inline mark: kind letter and urgency digit, e.g. [X3]."""
        return f"[{self.kind}{self.level}]"


@dataclass(frozen=True)
class NumberUsed:
    key: str
    value: str
    source: str


@dataclass
class Draft:
    """Accumulates the markdown, the review marks and the numbers used."""

    lines: list[str] = field(default_factory=list)
    notes: list[ReviewNote] = field(default_factory=list)
    numbers: list[NumberUsed] = field(default_factory=list)
    section: str = ""
    _marks: int = 0

    def heading(self, text: str, level: int = 2) -> None:
        self.section = text
        self.lines.extend(["", f"{'#' * level} {text}", ""])

    def para(self, text: str) -> None:
        self.lines.extend([text, ""])

    def bullet(self, text: str) -> None:
        self.lines.append(f"- {text}")

    def blank(self) -> None:
        self.lines.append("")

    def mark(self, level: int, claim: str, what_to_check: str, source: str = "",
             kind: str = "W") -> str:
        """Records a note in the checklist and returns the inline mark.

        `kind` is one of KIND_MEANING: what the passage needs, as opposed to
        `level`, which is only how badly it needs it."""
        if kind not in KIND_MEANING:
            raise ValueError(f"unknown mark kind {kind!r} -- expected one of {sorted(KIND_MEANING)}")
        self._marks += 1
        marker_id = f"R{self._marks:02d}"
        note = ReviewNote(marker_id, level, kind, self.section, claim, what_to_check, source)
        self.notes.append(note)
        return f"{MARK * level} {note.tag} [{marker_id}]"

    def number(self, key: str, value: object, source: str) -> str:
        self.numbers.append(NumberUsed(key, str(value), source))
        return str(value)


# ----------------------------------------------------------------- readers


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


def read_organism(project_root: Path) -> str:
    config = project_root / "config" / "project.yaml"
    if config.is_file():
        for line in config.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.strip().startswith("organism:"):
                return line.split(":", 1)[1].strip().strip("\"'").replace("_", " ")
    return project_root.name.replace("_", " ")


def sampling_years(epi_rows: list[dict[str, str]]) -> list[str]:
    """Four-digit collection years, from whichever date column the project's
    metadata actually carries (collection_date, decimal_year or year)."""
    years = []
    for row in epi_rows:
        for key in ("year", "collection_date", "decimal_year"):
            value = (row.get(key) or "").strip()
            if len(value) >= 4 and value[:4].isdigit():
                years.append(value[:4])
                break
    return sorted(years)


def read_pangenome_bins(path: Path) -> dict[str, int]:
    bins: dict[str, int] = {}
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            parts = line.split("\t")
            if len(parts) >= 3:
                bins[parts[0]] = _int(parts[2])
    return bins


def singleton_length_profile(matrix_csv: Path) -> dict[str, float] | None:
    """Are the one-genome gene families real genes or assembly debris?

    A draft assembly ends contigs mid-gene, and a gene predictor turns
    each stub into its own ORF, so the cloud of a large draft-genome set
    fills with short hypothetical singletons. Comparing their length and
    annotation with the core's is the cheapest way to see it.
    """
    if not matrix_csv.is_file():
        return None
    with matrix_csv.open(newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if not header or "No. isolates" not in header:
            return None
        i_iso = header.index("No. isolates")
        i_len = next((j for j, h in enumerate(header) if "Avg group size nuc" in h), None)
        i_ann = header.index("Annotation") if "Annotation" in header else None
        singles: list[float] = []
        core: list[float] = []
        hypothetical = 0
        total_genomes = 0
        for row in reader:
            isolates = _int(row[i_iso])
            total_genomes = max(total_genomes, isolates)
            length = _float(row[i_len]) if i_len is not None else None
            if isolates == 1:
                singles.append(length or 0.0)
                if i_ann is not None and ("hypothetical" in row[i_ann].lower() or not row[i_ann].strip()):
                    hypothetical += 1
            elif length is not None and isolates >= 0.99 * total_genomes:
                core.append(length)
    if not singles:
        return None
    return {
        "singletons": float(len(singles)),
        "median_nt": median(singles),
        "core_median_nt": median(core) if core else 0.0,
        "short_fraction": sum(1 for x in singles if 0 < x < 300) / len(singles),
        "hypothetical_fraction": hypothetical / len(singles),
    }


def esm_cutoff_sensitivity(path: Path, threshold: float = LLR_THRESHOLD
                           ) -> list[tuple[str, int, list[tuple[float, int]]]]:
    """Per gene: how many intact genomes are called damaging, at the chosen
    cut-off and at stricter ones.

    Language-model scores pile up around the usual -7, so the count of
    damaging calls can move several-fold between -7 and -10. A draft that
    quotes one cut-off hides that the threshold, not the biology, decides
    the headline number.
    """
    cutoffs = [threshold, threshold - 3, threshold - 7]
    per_gene: dict[str, list[float]] = {}
    for row in _rows(path):
        if row.get("status") != "intact":
            continue
        worst = _float(row.get("llr_min"))
        if worst is not None:
            per_gene.setdefault(row.get("gene", ""), []).append(worst)
    return [(gene, len(scores), [(c, sum(1 for s in scores if s < c)) for c in cutoffs])
            for gene, scores in sorted(per_gene.items())]


def _p90(values: list[float]) -> float:
    ordered = sorted(values)
    return ordered[min(int(0.9 * len(ordered)), len(ordered) - 1)]


def lof_assembly_quality(point_calls: Path, qc_report: Path
                         ) -> dict[str, dict[str, tuple[int, float, float, float]]]:
    """Per loss-of-function site, the assembly quality of each call group:
    {site: {status: (genomes, median contigs, median N50, 90th-percentile
    contigs)}}.

    A truncation called mostly in fragmented assemblies is a calling
    artefact; one spread evenly over good and bad assemblies is biology the
    author has to explain. The medians answer that, and the 90th percentile
    catches the other case -- a group whose middle looks normal while its
    tail is shattered, which is what a gene "missing" from a draft assembly
    looks like.
    """
    quality = {}
    for row in _rows(qc_report):
        contigs, n50 = _float(row.get("sequence_count")), _float(row.get("N50"))
        if contigs is not None and n50 is not None:
            quality[row.get("genome_id", "")] = (contigs, n50)
    groups: dict[str, dict[str, list[tuple[float, float]]]] = {}
    for row in _rows(point_calls):
        site = row.get("site_id", "")
        if not site.endswith("_LoF") or row.get("genome_id", "") not in quality:
            continue
        status = row.get("status", "")
        groups.setdefault(site, {}).setdefault(status, []).append(quality[row["genome_id"]])
    return {site: {status: (len(values), median([v[0] for v in values]), median([v[1] for v in values]),
                            _p90([v[0] for v in values]))
                   for status, values in statuses.items()}
            for site, statuses in groups.items()}


@dataclass(frozen=True)
class PhenotypeAgreement:
    drug_class: str
    genomes: int
    measured_resistant: int
    genotype_resistant: int
    true_positive: int
    false_positive: int
    false_negative: int

    @property
    def sensitivity(self) -> float | None:
        return self.true_positive / self.measured_resistant if self.measured_resistant else None

    @property
    def specificity(self) -> float | None:
        negatives = self.genomes - self.measured_resistant
        return (negatives - self.false_positive) / negatives if negatives else None


def measured_vs_genotypic(project_root: Path,
                          evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS
                          ) -> list[PhenotypeAgreement]:
    """Genotypic calls against measured susceptibility, where a project has
    any.

    A pipeline's resistance call is a prediction. If the project supplies
    measured phenotypes for even a subset of its genomes --
    input/measured_phenotypes.tsv with genome_id, drug_class and phenotype
    ("resistant"/"susceptible", any case) -- then the prediction can be
    scored on that subset instead of only caveated, per drug class.
    """
    measured_path = project_root / "input" / MEASURED_FILE
    rows = _rows(measured_path)
    if not rows:
        return []
    amr = project_root / "output" / "amr"
    resistance = resistance_by_genome(_rows(amr / "amr_hits.tsv"),
                                      _rows(amr / "point_mutation_calls.tsv"), evidence_levels)
    # Score the determinant set the project actually uses: a determinant it
    # excluded from its analyses must not be credited (or blamed) here.
    resistance, _excluded = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    per_class: dict[str, list[tuple[str, bool]]] = {}
    for row in rows:
        phenotype = (row.get("phenotype") or "").strip().lower()
        drug_class = (row.get("drug_class") or "").strip().upper()
        genome = (row.get("genome_id") or "").strip()
        if not genome or not drug_class or phenotype not in ("resistant", "susceptible"):
            continue
        per_class.setdefault(drug_class, []).append((genome, phenotype == "resistant"))
    agreements = []
    for drug_class, entries in sorted(per_class.items()):
        measured_resistant = sum(1 for _, resistant in entries if resistant)
        called = {genome for genome, _ in entries if drug_class in resistance.get(genome, {})}
        true_positive = sum(1 for genome, resistant in entries if resistant and genome in called)
        false_positive = sum(1 for genome, resistant in entries if not resistant and genome in called)
        agreements.append(PhenotypeAgreement(
            drug_class, len(entries), measured_resistant, len(called), true_positive, false_positive,
            measured_resistant - true_positive))
    return agreements


def determinant_levels(organism: str) -> dict[str, str]:
    """{site_id: "low"|"high"} from the organism's mutation catalogue.

    A site graded "low" shifts the MIC without reliably crossing a clinical
    breakpoint on its own (16S 926-928 in H. pylori is the textbook case).
    Calling that "resistant" with no qualifier overstates it; the counts
    below let the text say low-level where that is what the data shows.
    """
    directory = catalog_dir_for(organism)
    if directory is None:
        return {}
    return {entry.site_id: (entry.level or "high") for entry in load_catalog(directory).entries}


@dataclass(frozen=True)
class DeterminantCountRow:
    drug_class: str
    determinants: str
    genomes: int
    measured_resistant: int


def measured_by_determinant_count(project_root: Path, organism: str,
                                  evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS
                                  ) -> dict[str, tuple[list[DeterminantCountRow], float | None]]:
    """Per drug class: measured resistance by how many determinants a genome
    carries, and the Fisher p for carriers against non-carriers.

    This is the test that separates a determinant which merely shifts the
    MIC from one that crosses the breakpoint -- and it shows whether
    carrying two of them is worse than carrying one, which is exactly the
    question a graded catalogue raises.
    """
    measured = _rows(project_root / "input" / MEASURED_FILE)
    if not measured:
        return {}
    amr = project_root / "output" / "amr"
    resistance = resistance_by_genome(_rows(amr / "amr_hits.tsv"),
                                      _rows(amr / "point_mutation_calls.tsv"), evidence_levels)
    resistance, _excluded = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    result: dict[str, tuple[list[DeterminantCountRow], float | None]] = {}
    by_class: dict[str, list[tuple[int, bool]]] = {}
    for row in measured:
        phenotype = (row.get("phenotype") or "").strip().lower()
        drug_class = (row.get("drug_class") or "").strip().upper()
        genome = (row.get("genome_id") or "").strip()
        if phenotype not in ("resistant", "susceptible") or not drug_class or not genome:
            continue
        carried = len(resistance.get(genome, {}).get(drug_class, ()))
        by_class.setdefault(drug_class, []).append((carried, phenotype == "resistant"))
    for drug_class, entries in sorted(by_class.items()):
        buckets: dict[str, list[bool]] = {}
        for carried, resistant in entries:
            label = str(carried) if carried < 2 else "2 or more"
            buckets.setdefault(label, []).append(resistant)
        rows = [DeterminantCountRow(drug_class, label, len(values), sum(values))
                for label, values in sorted(buckets.items(),
                                            key=lambda kv: (kv[0] == "2 or more", kv[0]))]
        carrier_r = sum(1 for carried, resistant in entries if carried and resistant)
        carrier_s = sum(1 for carried, resistant in entries if carried and not resistant)
        none_r = sum(1 for carried, resistant in entries if not carried and resistant)
        none_s = sum(1 for carried, resistant in entries if not carried and not resistant)
        p = (fisher_exact_greater_p(carrier_r, carrier_s, none_r, none_s)
             if (carrier_r + carrier_s) and (none_r + none_s) else None)
        result[drug_class] = (rows, p)
    return result


def island_contig_breaks(path: Path) -> tuple[int, int]:
    """(islands, islands whose start and end sit on different contigs)."""
    rows = _rows(path)
    broken = sum(1 for r in rows if r.get("end_contig") and r.get("end_contig") != r.get("contig"))
    return len(rows), broken


def loss_of_function_profile(path: Path) -> list[tuple[str, int, int]]:
    """Per loss-of-function site: (site, resistant calls, missing calls).

    A truncation called in a large share of genomes is either real biology
    or a systematic calling artefact; either way the author must look.
    """
    counts: dict[str, list[int]] = {}
    for row in _rows(path):
        site = row.get("site_id", "")
        if not site.endswith("_LoF"):
            continue
        entry = counts.setdefault(site, [0, 0])
        if row.get("status") == "resistant":
            entry[0] += 1
        elif row.get("status") == "missing":
            entry[1] += 1
    return sorted(((site, r, m) for site, (r, m) in counts.items()), key=lambda x: -x[1])


# ----------------------------------------------------------------- sections


def write_front_matter(draft: Draft, organism: str, project_root: Path) -> None:
    qc = _rows(project_root / "output" / "qc" / "qc_report.tsv")
    passed = sum(1 for r in qc if r.get("status", "").upper().startswith("PASS"))
    epi = _rows(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    # "missing" and "not determined" sit in the country column of real NCBI
    # metadata; counting them as countries inflates the figure in the abstract.
    countries = {r.get("country", "") for r in epi if is_country(r.get("country", ""))}
    years = sampling_years(epi)
    draft.lines.extend([
        f"# Genomic epidemiology of antimicrobial resistance in *{organism}*",
        "",
        f"Draft generated by genomepipe on {date.today().isoformat()} from this project's own",
        "output files. Review marks: "
        f"{MARK} verify a number, {MARK * 2} a methodological choice, "
        f"{MARK * 3} a claim the pipeline cannot support.",
        "",
    ])
    draft.heading("Abstract")
    title_note = draft.mark(3, "Framing of the study and its novelty",
                            "Rewrite the framing and the claim of novelty against the current literature; "
                            "the pipeline knows its own numbers, not the field.", "", kind="K")
    draft.para(f"**Background.** {title_note} Antimicrobial resistance in *{organism}* was examined in "
               f"{draft.number('genomes_qc_pass', passed, 'output/qc/qc_report.tsv')} publicly available "
               f"genome assemblies"
               + (f" from {draft.number('countries', len(countries), 'output/epidemiology/epi_metadata.tsv')} "
                  f"countries collected between {years[0]} and {years[-1]}" if countries and years else "")
               + ".")
    draft.para("**Methods, Results and Conclusions.** Filled from the sections below once the author has "
               "checked them; the numbers in this abstract are regenerated from the same source files as "
               "the Results section.")


def write_tool_versions(draft: Draft, project_root: Path) -> None:
    """The version table, read off the environments rather than typed in.

    Where two environments hold different versions of the same tool, the one
    that did the work is named and the others are listed as a discrepancy --
    a reader who finds two versions on the machine needs to know which one
    produced the numbers."""
    rows = _rows(project_root / "output" / "manuscript" / VERSIONS_FILE)
    if not rows:
        note = draft.mark(1, "Tool versions were not collected",
                          "Run the version collector (modules/manuscript/tool_versions.py) so the "
                          "Methods names a real version for every tool, instead of leaving them blank.",
                          "output/manuscript/tool_versions.tsv", kind="A")
        draft.para(f"No tool versions were recorded for this run. {note}")
        return

    missing = [row for row in rows if not row.get("version")]
    conflicts = [row for row in rows if row.get("other_versions")]

    draft.para("Software versions were read from the package metadata of the environments that ran each "
               "step, not recorded by hand. Each tool is listed with the environment that did its work.")
    draft.lines.append("| tool | version | role | environment |")
    draft.lines.append("|---|---|---|---|")
    for row in rows:
        version = row.get("version") or "not installed"
        draft.lines.append(f"| {row['tool']} | {version} | {row.get('role', '')} | "
                           f"`{row.get('environment', '')}` |")
    draft.blank()
    draft.number("tools_versioned", len(rows) - len(missing),
                 "output/manuscript/" + VERSIONS_FILE)

    if conflicts:
        note = draft.mark(
            1, "The same tool is installed at different versions in different environments",
            "The version named above is the one in the environment that ran the step. Confirm that "
            "each step really used the environment listed, because another version of the same tool "
            "is present on this machine and a reader who finds it will ask which one produced the "
            "numbers.", "output/manuscript/" + VERSIONS_FILE, kind="A")
        listed = "; ".join(f"{row['tool']} ({row['other_versions']})" for row in conflicts[:6])
        draft.para(
            f"{draft.number('tools_with_version_conflicts', len(conflicts), 'output/manuscript/' + VERSIONS_FILE)} "
            f"of these tools are also installed at a different version in another environment on the "
            f"same machine: {listed}"
            + ("; the rest are in the table's discrepancy column" if len(conflicts) > 6 else "")
            + f". {note}")

    if missing:
        note = draft.mark(1, "A tool named in the Methods is not installed",
                          "Either the step that uses this tool was not run, or it ran from somewhere "
                          "the collector does not look. Resolve which, and remove the tool from the "
                          "Methods if it took no part in this analysis.",
                          "output/manuscript/" + VERSIONS_FILE, kind="A")
        draft.para("Not found on this machine: "
                   + ", ".join(row["tool"] for row in missing) + f". {note}")


def write_methods(draft: Draft, organism: str, project_root: Path) -> None:
    out = project_root / "output"
    draft.heading("Methods")
    cite_note = draft.mark(1, "Primary citation for every tool named in the Methods",
                           "Each tool named below needs its primary publication cited at first mention, "
                           "and the pipeline itself needs a citable reference (a preprint DOI or an "
                           "archived release). The pipeline reads the tool names and versions off the "
                           "environments that ran them, but it does not know their papers.", "", kind="C")
    draft.para(f"All analyses were run with the genomepipe pipeline. {cite_note}")
    write_tool_versions(draft, project_root)

    qc = _rows(out / "qc" / "qc_report.tsv")
    if qc:
        n50s = [v for v in (_float(r.get("N50")) for r in qc) if v]
        failed = [r for r in qc if not r.get("status", "").upper().startswith("PASS")]
        draft.heading("Genome selection and quality control", 3)
        criteria = _rows(out / "qc" / CRITERIA_FILE)
        applied = [r for r in criteria if r.get("value") not in ("", "not applied")]
        unapplied = [r for r in criteria if r.get("value") == "not applied"]
        if criteria:
            qc_note = draft.mark(
                2, "No numeric assembly thresholds were applied",
                "The acceptance rules the run used are listed below exactly as the pipeline applied "
                "them. Decide whether leaving the numeric thresholds unset is right for this species "
                "and defend it, or set them and rerun -- a reviewer will ask what an assembly had to "
                "meet to enter the analysis.",
                "output/qc/" + CRITERIA_FILE, kind="W") if unapplied and not any(
                    r.get("criterion", "").startswith("minimum") for r in applied) else ""
        else:
            qc_note = draft.mark(2, "QC thresholds were not recorded",
                                 "Record the acceptance criteria the run applied so the Methods can "
                                 "state them, instead of describing them from memory.",
                                 "output/qc/qc_report.tsv", kind="A")
        draft.para(f"{draft.number('genomes_screened', len(qc), 'output/qc/qc_report.tsv')} assemblies were "
                   f"screened; {draft.number('genomes_failed', len(failed), 'output/qc/qc_report.tsv')} "
                   f"{'assembly' if len(failed) == 1 else 'assemblies'} failed quality control and "
                   f"{'was' if len(failed) == 1 else 'were'} excluded. {qc_note} "
                   f"Median N50 of the retained assemblies was "
                   f"{draft.number('median_n50', f'{median(n50s):,.0f}' if n50s else 'NA', 'output/qc/qc_report.tsv')} bp. "
                   "Near-identical assemblies were collapsed so that one genome per redundancy group entered "
                   "the analyses.")
        if criteria:
            draft.para("Acceptance criteria applied to each assembly, as recorded by the run: "
                       + "; ".join(f"{r['criterion']} = {r['value']}" for r in criteria) + ".")

    annotation_dirs = len(list((out / "annotation").glob("*/"))) if (out / "annotation").is_dir() else 0
    if annotation_dirs:
        draft.heading("Annotation", 3)
        draft.para(f"Each assembly was annotated with Bakta. "
                   f"{draft.number('annotated_genomes', annotation_dirs, 'output/annotation/')} genomes have "
                   "an annotation directory on disk; gene predictions (GFF3 and protein FASTA) from this step "
                   "feed the pangenome and the protein-level analyses.")

    amr = _rows(out / "amr" / "amr_report.tsv")
    if amr:
        draft.heading("Resistance determinants", 3)
        catalog_note = draft.mark(2, "Mutation catalogue and evidence levels",
                                  "Confirm which catalogue entries were accepted (evidence level) and cite "
                                  "the primary source of each resistance mutation used.",
                                  "modules/amr/mutation_catalogs/", kind="W")
        draft.para(f"Acquired resistance genes were called with AMRFinderPlus, and resistance-conferring point "
                   f"mutations with this pipeline's curated catalogue for the species. {catalog_note} "
                   f"{draft.number('amr_screened', len(amr), 'output/amr/amr_report.tsv')} genomes were screened. "
                   "A genome was called resistant to a drug class if it carried at least one accepted "
                   "determinant for that class; this is a genotypic phenotype, not a measured MIC.")

    variants = _rows(out / "variants" / "variant_summary.tsv")
    core_stats = _rows(out / "variants" / "core_genome_stats.tsv")
    if variants or core_stats:
        draft.heading("Core-genome alignment", 3)
        reference = Path(variants[0].get("reference", "")).stem if variants else ""
        aligned = [v for v in (_float(r.get("aligned")) for r in core_stats) if v]
        length = _float(core_stats[0].get("length")) if core_stats else None
        draft.para("Reads-free variant calling against a single complete reference "
                   f"({reference or 'see output/variants'}) with Snippy produced a core-genome alignment of "
                   f"{draft.number('core_genomes', len(core_stats) or len(variants), 'output/variants/core_genome_stats.tsv')} "
                   "genomes"
                   + (f"; a median of {median(aligned):,.0f} bp of the {length:,.0f} bp reference aligned per "
                      f"genome" if aligned and length else "") + ".")

    tree = out / "phylogeny" / "tree.treefile"
    if tree.is_file():
        draft.heading("Phylogenomics", 3)
        # Read off IQ-TREE's own report rather than restated from the call
        # that was meant to be made: the two can differ.
        details = parse_run_details(next(iter(sorted((out / "phylogeny").glob("*.iqtree"))), None))
        if details.get("model"):
            selection = details.get("model_selection")
            draft.para(
                "A maximum-likelihood phylogeny was inferred with IQ-TREE from the core-genome SNP "
                "alignment under "
                + draft.number("substitution_model", details["model"], "output/phylogeny/tree.iqtree")
                + (f", selected by {selection}" if selection else ", fixed rather than selected by "
                   "ModelFinder")
                + (", with " + draft.number("bootstrap_replicates", details["support"],
                                            "output/phylogeny/tree.iqtree")
                   + " of " + details.get("support_method", "bootstrap")
                   if details.get("support") else "")
                + (f". The alignment held {details['input']}" if details.get("input") else "")
                + ". The tree was midpoint-rooted for all downstream ancestral-state work.")
        else:
            model_note = draft.mark(2, "The substitution model and support scheme were not recorded",
                                    "IQ-TREE's report is missing or unreadable, so the Methods cannot "
                                    "state the model that was used. Keep the report beside the tree.",
                                    "output/phylogeny/", kind="A")
            draft.para("A maximum-likelihood phylogeny was inferred with IQ-TREE from the core-genome "
                       f"SNP alignment. {model_note} The tree was midpoint-rooted for all downstream "
                       "ancestral-state work.")

    signal = _rows(out / "epidemiology" / "temporal_signal.tsv")
    if signal:
        row = signal[0]
        draft.heading("Temporal signal", 3)
        note = draft.mark(2, "Whether the tree supports a dated analysis",
                          "Report this diagnostic and its verdict. If the signal is weak, say that no "
                          "dated or phylodynamic analysis was attempted, and why -- it is a result, not a "
                          "gap.", "output/epidemiology/temporal_signal.tsv", kind="W")
        draft.para(
            "Before any dated analysis, root-to-tip distance was regressed on sampling date for the "
            f"{draft.number('dated_tips', row.get('dated_tips', ''), 'output/epidemiology/temporal_signal.tsv')} "
            f"genomes with a collection date, spanning {row.get('sampling_span_years', '')} years: slope "
            f"{row.get('slope_per_year', '')} substitutions per site per year, R2 "
            f"{draft.number('temporal_r_squared', row.get('r_squared', ''), 'output/epidemiology/temporal_signal.tsv')}"
            + (f", implying a root in {row.get('implied_root_year', '')}"
               if row.get("implied_root_year") else "")
            + f". Verdict: {row.get('verdict', '')}. {note}")
        rate_note = draft.mark(2, "Published substitution rate for this species",
                               "Cite the published molecular-clock rate for this species and give this "
                               "slope as a multiple of it. A slope orders of magnitude away from the "
                               "published rate is the clearest single argument that the regression is "
                               "fitting noise, and it needs the published figure to be made.",
                               "output/epidemiology/temporal_signal.tsv", kind="C")
        draft.para("The slope above has to be read against the rate published for this species. "
                   f"{rate_note}")

    bins = read_pangenome_bins(out / "pangenomics" / "summary_statistics.txt")
    if bins:
        draft.heading("Pangenome", 3)
        draft.para("Gene families were built with PPanGGOLiN and binned by carriage frequency. "
                   + "; ".join(f"{name}: {value}" for name, value in ppanggolin_parameters())
                   + ". Counts are reported in the Results; families seen in a single genome are "
                     "reported separately because in draft assemblies they are dominated by gene "
                     "fragments (see Limitations).")

    origins = _rows(out / "resistance_emergence" / "determinant_origins.tsv")
    if origins:
        draft.heading("Repeated emergence versus clonal spread", 3)
        test_note = draft.mark(2, "Parsimony test and its null",
                               "State the number of permutations, the rooting and the clonal cut-offs "
                               "(gains ratio and p) used here, and justify them.",
                               "output/resistance_emergence/determinant_origins.tsv", kind="W")
        draft.para("For each determinant carried by enough genomes, presence on the tree was reconstructed by "
                   "Fitch parsimony and the number of independent gains compared with a null built by "
                   f"shuffling carrier labels across the tips. {test_note} A determinant was called clonal "
                   "when it arose in significantly fewer independent events than the null and the ratio of "
                   "observed to expected gains stayed below the cut-off; otherwise it was called repeated "
                   "emergence.")
        excluded = _rows(out / "resistance_emergence" / "excluded_determinants.tsv")
        if excluded:
            drop_note = draft.mark(3, "Excluded determinants",
                                   "Each excluded determinant needs its justification written into the "
                                   "Methods and defended; an exclusion that changes a result must be reported "
                                   "as a sensitivity analysis.",
                                   "output/resistance_emergence/excluded_determinants.tsv", kind="W")
            draft.para(f"The following determinants were excluded from this analysis. {drop_note}")
            for row in sorted(excluded, key=lambda r: r.get("determinant", "")):
                reason = (row.get("reason") or "no reason recorded").rstrip(".")
                draft.bullet(f"**{row.get('determinant', '')}**: {reason}.")
            draft.blank()

    consumption = _rows(out / "resistance_emergence" / "consumption_association.tsv")
    if consumption:
        draft.heading("Antibiotic consumption", 3)
        eco_note = draft.mark(3, "Country-level consumption as an exposure",
                              "Country-level consumption cannot be linked to an individual genome's "
                              "resistance; state the ecological-inference limit and cite the consumption "
                              "data source and its year coverage.",
                              "input/antibiotic_consumption.tsv", kind="X")
        draft.para("National antibiotic consumption was matched to each genome's country of origin, and the "
                   "association with genotypic resistance tested both across countries (Spearman correlation "
                   "of country-level prevalence with consumption) and across genomes (logistic regression "
                   f"with an odds ratio per unit of consumption). {eco_note} Multiple testing across drug "
                   "classes was handled by Bonferroni correction.")

    gwas = _rows(out / "gwas" / "gwas_summary.tsv")
    if gwas:
        draft.heading("Population-aware association study", 3)
        pheno_note = draft.mark(2, "GWAS phenotype definition",
                                "The phenotype is the pipeline's own genotypic resistance call, so any variant "
                                "tagging a catalogue determinant is rediscovered by construction. Confirm "
                                "which determinants define each phenotype and whether that is acceptable for "
                                "the claim being made.", "output/gwas/phenotypes.tsv", kind="W")
        draft.para("Unitigs were called from the assemblies with unitig-caller and tested against each drug "
                   "class with pyseer's linear mixed model, using a phylogenetic similarity matrix from the "
                   "midpoint-rooted core tree to absorb population structure. Significance used a Bonferroni "
                   f"threshold over the number of unique presence/absence patterns tested. {pheno_note}")

    protein_lm = _rows(out / "protein_lm" / "gene_summary.tsv")
    if protein_lm:
        draft.heading("Protein language model scoring", 3)
        esm_note = draft.mark(3, "Protein language model scores as evidence of function",
                              "An ESM log-likelihood ratio is a computational prediction, not a measured "
                              "effect; do not describe a low score as a resistance mutation without "
                              "experimental or MIC support.", "output/protein_lm/gene_summary.tsv", kind="X")
        draft.para("Missense changes in the catalogue's loss-of-function genes were scored with ESM-2 as the "
                   "log-likelihood ratio of the observed residue against the wild type, and changes below the "
                   f"cut-off were flagged as likely damaging. {esm_note}")


def write_population_structure(draft: Draft, out: Path, lineages: list[dict[str, str]]) -> None:
    """The lineage assignment, how its group count was chosen, whether the
    groups agree with geography, and how skewed the tree's sampling is.

    The sampling skew belongs here rather than in Limitations, because every
    geographic statement later in the Results is a statement about this
    composition and has to be read next to it."""
    taxa = draft.number("tree_taxa", len(lineages), "output/phylogeny/lineage_assignments.tsv")
    n_lineages = len({r.get("lineage_id", "") for r in lineages} - {""})
    n_clusters = len({r.get("cluster_id", "") for r in lineages} - {""})

    if not n_lineages:
        note = draft.mark(1, "Lineage assignment produced no values",
                          "lineage_assignments.tsv has a row per genome but every lineage and cluster "
                          "field is empty, so no population structure is reported. Rerun the assignment "
                          "step or drop the claim.", "output/phylogeny/lineage_assignments.tsv", kind="A")
        draft.para(f"The core-genome tree contained {taxa} genomes. No lineage or cluster assignment is "
                   f"available for them. {note}")
        return

    choices = {row.get("level", ""): row for row in _rows(out / "phylogeny" / "grouping_choice.tsv")}
    lineage_choice = choices.get("lineage", {})
    draft.para(
        f"The core-genome tree contained {taxa} genomes, resolving into "
        f"{draft.number('lineages', n_lineages, 'output/phylogeny/grouping_choice.tsv')} lineages and "
        f"{draft.number('clusters', n_clusters, 'output/phylogeny/grouping_choice.tsv')} finer clusters. "
        "No lineage threshold was assumed: average-linkage clustering of all pairwise patristic "
        "distances was run at every group count from "
        f"{LINEAGE_RANGE[0]} to {LINEAGE_RANGE[1]} and the count was chosen by the silhouette score"
        + (", which peaked at "
           + draft.number("lineage_silhouette", f"{float(lineage_choice['silhouette']):.3f}",
                          "output/phylogeny/grouping_choice.tsv")
           if lineage_choice.get("silhouette") else "")
        + ". The whole curve is in `silhouette_curve.tsv`.")

    chaining = (_rows(out / "phylogeny" / "threshold_choice.tsv") or [{}])[0].get("reason", "")
    if "chain" in chaining:
        draft.para(
            "A single-linkage distance threshold -- the method a lineage cut-off implies -- cannot "
            f"define lineages in this dataset: {chaining}. That is reported rather than tuned away, "
            "and is why the clustering above uses average linkage. The full single-linkage "
            "cluster-count curve is in `cluster_threshold_curve.tsv`.")

    geo = {row.get("level", ""): row for row in _rows(out / "phylogeny" / "population_geography.tsv")}
    lineage_geo = geo.get("lineage", {})
    if lineage_geo:
        ari = f"{float(lineage_geo['adjusted_rand']):.3f}" if lineage_geo.get("adjusted_rand") else ""
        compare_note = draft.mark(
            2, "Lineage grouping against the published population scheme",
            "These lineages come from distance clustering of this dataset alone; they are not the "
            "published, named populations of this species. Map each one onto the published scheme "
            "and name them with their published names, or state plainly that they are dataset-"
            "specific groups.", "output/phylogeny/lineage_composition.tsv", kind="K")
        draft.para(
            f"The grouping was tested against geography, which is an external check the clustering "
            f"never saw: across the "
            f"{draft.number('lineage_geo_genomes', lineage_geo.get('genomes_with_continent', ''), 'output/phylogeny/population_geography.tsv')} "
            f"genomes with a usable country, the adjusted Rand index between lineage and continent was "
            f"{draft.number('lineage_continent_ari', ari, 'output/phylogeny/population_geography.tsv')} "
            f"and {float(lineage_geo.get('purity', 0)) * 100:.0f} per cent of genomes sat in their "
            f"lineage's dominant continent -- {lineage_geo.get('verdict', '')}. {compare_note}")

        composition = _rows(out / "phylogeny" / "lineage_composition.tsv")
        if composition:
            continents = [k for k in composition[0] if k not in {"lineage_id", "genomes"}]
            draft.para("Lineage composition by continent:")
            draft.lines.append("| lineage | genomes | " + " | ".join(continents) + " |")
            draft.lines.append("|---" * (len(continents) + 2) + "|")
            for row in composition:
                draft.lines.append(f"| {row['lineage_id']} | {row['genomes']} | "
                                   + " | ".join(row.get(c, "0") for c in continents) + " |")
            draft.blank()

    bias = _rows(out / "phylogeny" / "sampling_bias.tsv")
    if bias:
        dropped = [row for row in bias if row.get("genomes_in_tree") == "0"]
        starved = [row for row in bias
                   if row.get("genomes_in_tree") != "0" and float(row.get("representation_ratio") or 1) < 0.25]
        # the countries that matter are the ones the tree lost MOST genomes from,
        # not whichever zero-ratio country happens to sort first
        worst = sorted(dropped + starved,
                       key=lambda row: -int(row.get("genomes_all") or 0))
        worst_named = ", ".join(
            f"{row['country']} ({row['genomes_all']} genomes in the collection, "
            f"{row['genomes_in_tree']} in the tree)"
            for row in worst[:3] if row.get("genomes_all"))
        bias_note = draft.mark(
            3, "The tree is a biased subset, so absence of spread may be absence of sampling",
            "The tree is built on the complete-assembly subset, which is not a random sample of the "
            "collection. State this where the geographic result is claimed, not only in the "
            "limitations, and say for which countries the analysis had no power to see spread at "
            "all. Consider repeating the geographic analysis on a sample matched to the full "
            "collection's country composition.", "output/phylogeny/sampling_bias.tsv", kind="X")
        draft.para(
            f"The tree's country composition is not the collection's. Of the "
            f"{draft.number('bias_countries', len(bias), 'output/phylogeny/sampling_bias.tsv')} countries "
            f"represented in the full collection, "
            f"{draft.number('countries_absent_from_tree', len(dropped), 'output/phylogeny/sampling_bias.tsv')} "
            f"contribute no genome to the tree at all and "
            f"{draft.number('countries_starved_in_tree', len(starved), 'output/phylogeny/sampling_bias.tsv')} "
            f"more are represented at under a quarter of their share of the collection"
            + (f". The most under-represented are {worst_named}" if worst_named else "")
            + f". For those countries this analysis has no power to detect cross-border spread, so a "
            f"negative result there is not evidence against it. {bias_note}")


def write_prevalence_trend(draft: Draft, out: Path) -> None:
    """Whether genotypic resistance rose over the sampling period.

    A paper about the emergence of resistance has to say whether resistance
    rose, and by how much per year, not only what its overall prevalence was.
    The pipeline already fits the logistic regression of resistance on
    collection year (modules/epidemiology/resistance_trends.py); this reads
    the fit rather than describing the counts again.
    """
    rows = [row for row in _rows(out / "resistance_trends" / "trends.tsv")
            if row.get("country") == "ALL" and row.get("p_value")]
    if not rows:
        return

    def rate(row: dict[str, str]) -> float:
        return _float(row.get("odds_ratio_per_year")) or 0.0

    rising = sorted((r for r in rows if _float(r.get("p_value")) < 0.05 and rate(r) > 1),
                    key=lambda r: -rate(r))
    falling = [r for r in rows if _float(r.get("p_value")) < 0.05 and rate(r) < 1]
    flat = [r for r in rows if _float(r.get("p_value")) >= 0.05]

    bias_note = draft.mark(
        3, "A rising trend in public genomes may be rising interest, not rising resistance",
        "Genomes were not sampled to measure prevalence: which isolates get sequenced changes "
        "over time, and resistant isolates attract sequencing. State this as the central threat to "
        "the temporal claim, and if possible repeat the fit within a single country and a single "
        "sequencing programme, where the sampling frame is closer to constant.",
        "output/resistance_trends/trends.tsv", kind="X")

    draft.para(
        "Resistance was regressed on collection year for each class by logistic regression, giving "
        "the change in the odds of resistance per year across the "
        f"{draft.number('trend_genomes', rows[0].get('n_genomes', ''), 'output/resistance_trends/trends.tsv')} "
        f"dated genomes from {rows[0].get('first_year', '')} to {rows[0].get('last_year', '')}. "
        f"{bias_note}")

    for row in rising + falling:
        cls = row.get("drug_class", "")
        direction = "rose" if rate(row) > 1 else "fell"
        percent = abs(rate(row) - 1) * 100
        draft.bullet(
            f"**{cls}** {direction}: odds ratio "
            f"{draft.number(f'trend_or_{cls}', row.get('odds_ratio_per_year', ''), 'output/resistance_trends/trends.tsv')} "
            f"per year (95 per cent confidence interval {row.get('or_ci_low', '')} to "
            f"{row.get('or_ci_high', '')}, p = "
            f"{draft.number(f'trend_p_{cls}', row.get('p_value', ''), 'output/resistance_trends/trends.tsv')}), "
            f"that is {percent:.1f} per cent per year, from a prevalence of "
            f"{100 * (_float(row.get('prevalence')) or 0):.1f} per cent over the whole period")
    draft.blank()

    if flat:
        draft.para("No significant change over time: "
                   + ", ".join(sorted(r.get("drug_class", "") for r in flat))
                   + ". For the classes whose prevalence is near zero this is a statement about "
                     "power, not about stability.")

    thin = [r for r in (rising + falling) if (_float(r.get("prevalence")) or 0) < 0.01]
    if thin:
        note = draft.mark(
            2, "A significant trend on a near-absent phenotype",
            "A class carried by well under one per cent of genomes can reach significance on a "
            "handful of calls. Either report these with their absolute counts beside the odds "
            "ratio or leave them out of the narrative.", "output/resistance_trends/trends.tsv",
            kind="W")
        draft.para("Significant but carried by under one per cent of genomes: "
                   + ", ".join(sorted(r.get("drug_class", "") for r in thin)) + f". {note}")


def write_recombination(draft: Draft, project_root: Path) -> None:
    """Whether the tree-based claims survive a recombination correction.

    When the correction has not been run this says so and marks it, rather
    than staying silent: for a recombining species an uncorrected tree is the
    first thing a reviewer challenges, and a missing analysis that nobody
    mentions reads as one nobody thought of.
    """
    out = project_root / "output" / RECOMBINATION_DIR
    rows = _rows(out / "recombination_summary.tsv")
    if not rows:
        note = draft.mark(
            3, "The tree has not been corrected for recombination",
            "Every claim made from the tree -- independent origins, local emergence, the lineage "
            "scheme -- assumes shared sequence means shared ancestry. In a recombining species it "
            "can mean a recent import instead. Run the recombination phase and re-test the "
            "convergence result on the filtered tree, or state in the Limitations that the "
            "correction was not done and why.", "output/recombination/", kind="A")
        draft.para("No recombination correction was applied to the tree used for the analyses above. "
                   f"{note}")
        return

    row = rows[0]
    union = _float(row.get("recombinant_fraction")) or 0.0
    per_branch = _float(row.get("branch_fraction_median")) or 0.0
    source = "output/recombination/recombination_summary.tsv"
    draft.para(
        "Recombination was detected with Gubbins, which flags stretches carrying an unusually "
        "dense set of substitutions on a single branch and removes them before rebuilding the "
        "tree. It found "
        f"{draft.number('recombination_blocks', row.get('blocks', ''), source)} imported block(s) "
        f"across {draft.number('recombination_branches', row.get('branches', ''), source)} branches.")
    scale_note = draft.mark(
        2, "Two different recombination fractions, which must not be conflated",
        "The union is the share of the alignment imported on ANY branch anywhere in the tree; "
        "for a recombining species it approaches the whole genome and says nothing about whether "
        "a tree is usable. The per-branch figure is what decides that. Quote the per-branch "
        "number wherever the tree's validity is at issue.", source, kind="W")
    draft.para(
        "Two fractions follow from that and they mean different things. Taken as a union over the "
        "whole tree, "
        f"{draft.number('recombinant_fraction_union', f'{100 * union:.1f}%', source)} of the "
        "alignment sits inside at least one imported block. But a typical single branch carries "
        f"only {draft.number('recombinant_fraction_branch', f'{100 * per_branch:.2f}%', source)} "
        f"of its own genome as imported sequence (at most "
        f"{100 * (_float(row.get('branch_fraction_max')) or 0):.1f}% on any branch), and the "
        f"genome-wide r/m is "
        f"{draft.number('r_over_m', row.get('r_over_m', ''), source)} -- that is, recombination "
        f"contributes {row.get('r_over_m', '')} times as much substitution as point mutation. "
        f"{scale_note}")
    draft.para(f"Verdict: {row.get('verdict', '')}.")

    comparison = _rows(out / "origins_vs_recombination.tsv")
    if not comparison:
        note = draft.mark(2, "Recombination was measured but the claims were not re-tested",
                          "Re-run the independent-origins test on the recombination-filtered tree and "
                          "report both answers. Measuring recombination without re-testing leaves the "
                          "original claim exactly where it was.", "output/recombination/", kind="A")
        draft.para(f"The tree-based results were not re-tested on the filtered tree. {note}")
        return

    survived = [r for r in comparison if r.get("survives") == "survives the correction"]
    changed = [r for r in comparison if r.get("survives") != "survives the correction"]
    note = draft.mark(
        3, "What the recombination correction does to the central claim",
        "State both answers, not the more convenient one. A determinant whose repeated emergence "
        "survives the correction is strong evidence; one that changes must be reported as changing, "
        "and the paper's claim has to follow the corrected tree.",
        "output/recombination/origins_vs_recombination.tsv", kind="X")
    source = "output/recombination/origins_vs_recombination.tsv"
    # The correction runs on a subsample, so the raw tree is pruned to the same
    # tips before the two are compared -- otherwise the comparison measures the
    # subsampling rather than the recombination.
    origins = _rows(project_root / "output" / "resistance_emergence" / "determinant_origins.tsv")
    untestable = max(len(origins) - len(comparison), 0)
    draft.para(
        "The independent-origins test was then re-run on the recombination-filtered tree. Both "
        "runs used the same determinants, the same exclusion list, the same permutation null and "
        "the same set of genomes -- the uncorrected tree was pruned to the tips the correction "
        "kept -- so that the topology was the only difference between them. Of "
        f"{draft.number('origins_retested', len(comparison), source)} determinants with enough "
        f"carriers to test at that size, "
        f"{draft.number('origins_surviving_recombination', len(survived), source)} kept their "
        f"pattern and "
        f"{draft.number('origins_changing_recombination', len(changed), source)} changed. {note}")
    if untestable:
        power = draft.mark(
            2, "Determinants the correction could not re-test",
            "These fell below the carrier threshold in the subsample the correction was run on, "
            "so the correction says nothing about them either way. Do not present them as having "
            "survived it.", source, kind="W")
        draft.para(
            f"{draft.number('origins_untestable_after_correction', untestable, source)} further "
            f"determinant(s) carried too few genomes in the subsample to be re-tested, and are "
            f"neither confirmed nor overturned by the correction. {power}")

    if changed:
        draft.para("Determinants whose pattern changed once imported sequence was removed:")
        for entry in sorted(changed, key=lambda r: -abs(_int(r.get("gains_change")) or 0))[:8]:
            draft.bullet(
                f"**{entry.get('determinant', '')}** ({entry.get('drug_class', '')}): "
                f"{entry.get('gains_raw', '')} independent gains on the raw tree, "
                f"{entry.get('gains_filtered', '')} on the filtered tree "
                f"({entry.get('pattern_raw', '')} to {entry.get('pattern_filtered', '')})")
        draft.blank()


def write_geographic_power(draft: Draft, project_root: Path,
                           geography: list[dict[str, str]]) -> None:
    """How many clades really did cross a border, and whether the tree could
    have shown one at all.

    Two different numbers get confused here and the confusion is costly. The
    count above is of DETERMINANTS whose gains were mostly confined; it is
    not a count of clades, and a determinant can be classed as locally
    emerging while some of its clades still span countries. Both are stated,
    because "none crossed a border" and "most gains stayed put" are different
    claims and only one of them is true here.
    """
    rows = _rows(project_root / "output" / "resistance_emergence" / "geographic_power.tsv")
    if not rows:
        return

    multi_clades = sum(_int(r.get("gains_multi_country")) or 0 for r in rows)
    total_clades = sum(_int(r.get("gains")) or 0 for r in rows)
    expected = sum(_float(r.get("expected_multi_collection_sampling")) or 0.0 for r in rows)
    blind = [r for r in rows if r.get("detectable") == "no"]

    count_note = draft.mark(
        2, "Clades that crossed a border are not the same count as determinants that did",
        "Do not write that no resistance crossed a border: the determinant-level classification "
        "above counts determinants whose gains were MOSTLY confined, and multi-country clades do "
        "exist underneath it. Quote the clade count wherever the claim is made.",
        "output/resistance_emergence/geographic_power.tsv", kind="X")
    draft.para(
        f"Counted as clades rather than as determinants, "
        f"{draft.number('multi_country_clades', multi_clades, 'output/resistance_emergence/geographic_power.tsv')} "
        f"of {draft.number('clades_total', total_clades, 'output/resistance_emergence/geographic_power.tsv')} "
        f"independent gains spanned more than one country. Holding the tree and the carriage fixed "
        f"and reshuffling only the country labels, drawn from the whole collection's country "
        f"composition, "
        f"{draft.number('multi_country_clades_expected', f'{expected:.1f}', 'output/resistance_emergence/geographic_power.tsv')} "
        f"would be expected by chance. {count_note}")

    if blind:
        note = draft.mark(
            3, "For some determinants a single-country result carries no information",
            "Each determinant listed here produced only single-genome gains, so a multi-country "
            "clade was arithmetically impossible however much spread had occurred. Exclude them "
            "from any statement about local emergence rather than counting them as supporting it.",
            "output/resistance_emergence/geographic_power.tsv", kind="X")
        draft.para(
            f"{draft.number('geography_no_power', len(blind), 'output/resistance_emergence/geographic_power.tsv')} "
            f"of {len(rows)} determinants could not have shown cross-border spread even if it had "
            f"happened: "
            + ", ".join(sorted(r.get("determinant", "") for r in blind))
            + f". {note}")


def write_missing_calls(draft: Draft, out: Path) -> None:
    """How much of the prevalence rests on reading a missing site as a
    susceptible one.

    The resistance call set records only the sites that came back resistant,
    so a site that could not be located leaves no trace and the genome joins
    the susceptible denominator. Genes go unlocatable in the most fragmented
    assemblies, so this is a directional bias, not noise. The size of it is
    measurable: prevalence over every screened genome against prevalence over
    only the genomes where every site for that class was read.
    """
    rows = [r for r in _rows(out / "resistance_trends" / MISSING_FILE)
            if _int(r.get("genomes_with_missing_site"))]
    if not rows:
        return

    worst = max(rows, key=lambda r: abs(_float(r.get("prevalence_shift")) or 0.0))
    shift = abs(_float(worst.get("prevalence_shift")) or 0.0) * 100
    note = draft.mark(
        2, "An unreadable site is counted as a susceptible one",
        "State that a genome whose site could not be located is counted as susceptible, and give "
        "the sensitivity figures below. If the shift were large the phenotype definition would "
        "have to change; it is small here, and saying so is what makes the definition defensible.",
        "output/resistance_trends/" + MISSING_FILE, kind="W")
    draft.para(
        "A resistance call needs the site to be found. Where an assembly was too fragmented for a "
        "site to be located the genome carries no call there and enters the susceptible "
        "denominator, which is a directional assumption rather than a neutral one. Its size was "
        "measured by recomputing prevalence over only the genomes in which every site for a class "
        f"was read. The largest shift was {worst.get('drug_class', '')}, at "
        f"{draft.number('missing_data_max_shift', f'{shift:.2f}', 'output/resistance_trends/' + MISSING_FILE)} "
        f"percentage points. {note}")
    for row in sorted(rows, key=lambda r: -(_int(r.get("genomes_with_missing_site")) or 0)):
        draft.bullet(
            f"**{row.get('drug_class', '')}**: "
            f"{row.get('genomes_with_missing_site', '')} of {row.get('genomes_screened', '')} genomes "
            f"({100 * (_float(row.get('fraction_missing')) or 0):.1f}%) had at least one unreadable "
            f"site; prevalence {100 * (_float(row.get('prevalence_all_genomes')) or 0):.2f}% over all "
            f"screened genomes against "
            f"{100 * (_float(row.get('prevalence_complete_only')) or 0):.2f}% over the completely "
            f"read ones")
    draft.blank()


def _fmt_p(value: object) -> str:
    """Two significant figures. A p value printed to seventeen digits reads as
    precision the test does not have."""
    number = _float(value)
    return f"{number:.2g}" if number is not None else str(value or "")


def write_lof_validation(draft: Draft, project_root: Path) -> None:
    """The model's calls against measured susceptibility.

    This is the one place the protein-language-model axis can stop being a
    prediction and become a measurement, and it answers the objection the
    rest of that section carries: a log-likelihood ratio is not evidence of
    resistance until something independent says so.
    """
    rows = _rows(project_root / "output" / "protein_lm" / VALIDATION_FILE)
    if not rows:
        return

    best = max(rows, key=lambda r: (_float(r.get("ppv")) or 0, _float(r.get("specificity")) or 0))
    sequence_only = [r for r in rows if r.get("evidence") == "sequence only"]
    model_based = [r for r in rows if r.get("evidence") != "sequence only"]

    draft.para(
        f"These calls were held against measured susceptibility for the "
        f"{draft.number('lof_validation_genomes', rows[0].get('genomes', ''), 'output/protein_lm/' + VALIDATION_FILE)} "
        f"genomes in this collection with a measured "
        f"{rows[0].get('drug_class', '').lower()} phenotype, of which "
        f"{rows[0].get('measured_resistant', '')} were resistant. No cut-off was tuned against the "
        f"phenotype; the calls are as the scoring phase produced them. This result is shown in "
        f"Figure 8.")

    for row in rows:
        draft.bullet(
            f"**{row.get('predictor', '')}** ({row.get('evidence', '')}): sensitivity "
            f"{100 * (_float(row.get('sensitivity')) or 0):.0f} per cent, specificity "
            f"{100 * (_float(row.get('specificity')) or 0):.0f} per cent, positive predictive value "
            f"{100 * (_float(row.get('ppv')) or 0):.0f} per cent, odds ratio "
            f"{row.get('odds_ratio', '')}, p = "
            f"{_fmt_p(row.get('p_value'))} -- {row.get('reading', '')}")
    draft.blank()

    if sequence_only and model_based:
        best_sequence = max(sequence_only, key=lambda r: _float(r.get("ppv")) or 0)
        best_model = max(model_based, key=lambda r: _float(r.get("ppv")) or 0)
        note = draft.mark(
            2, "How much the language model adds over reading the sequence",
            "A truncation is visible in the sequence and owes nothing to the model. Compare the "
            "two rows before describing the model as the thing that found these genomes, and say "
            "in the text which part of the performance is the model's.",
            "output/protein_lm/" + VALIDATION_FILE, kind="W")
        draft.para(
            "The comparison that matters is between what the sequence already shows and what the "
            "model adds. The best purely sequence-based call "
            f"({best_sequence.get('predictor', '')}) reaches a positive predictive value of "
            f"{draft.number('lof_ppv_sequence', f"{100 * (_float(best_sequence.get('ppv')) or 0):.0f}%", 'output/protein_lm/' + VALIDATION_FILE)} "
            f"at {100 * (_float(best_sequence.get('sensitivity')) or 0):.0f} per cent sensitivity, "
            f"while the best call using the model ({best_model.get('predictor', '')}) reaches "
            f"{draft.number('lof_ppv_model', f"{100 * (_float(best_model.get('ppv')) or 0):.0f}%", 'output/protein_lm/' + VALIDATION_FILE)} "
            f"at {100 * (_float(best_model.get('sensitivity')) or 0):.0f} per cent. {note}")

    weak = [r for r in rows if (_float(r.get("specificity")) or 0) < 0.5]
    if weak:
        note = draft.mark(
            3, "A predictor that calls most susceptible genomes positive",
            "Each predictor listed here has specificity below one half: it labels the majority of "
            "genomes that are measurably susceptible as losses of function. Do not use these as "
            "evidence of resistance anywhere in the paper, whatever their p value -- a low p on a "
            "non-specific test means only that the groups differ, not that the call is usable.",
            "output/protein_lm/" + VALIDATION_FILE, kind="X")
        draft.para(
            "Not every call survives this: "
            + ", ".join(r.get("predictor", "") for r in weak)
            + f" label more than half of the measurably susceptible genomes positive. {note}")


def write_results(draft: Draft, organism: str, project_root: Path) -> None:
    out = project_root / "output"
    draft.heading("Results")

    epi = _rows(out / "epidemiology" / "epi_metadata.tsv")
    if epi:
        draft.heading("Dataset", 3)
        countries: dict[str, int] = {}
        years = sampling_years(epi)
        for row in epi:
            if is_country(row.get("country", "")):
                countries[row["country"]] = countries.get(row["country"], 0) + 1
        top = sorted(countries.items(), key=lambda kv: -kv[1])[:5]
        draft.para(f"{draft.number('epi_genomes', len(epi), 'output/epidemiology/epi_metadata.tsv')} genomes "
                   f"carried usable metadata, from "
                   f"{draft.number('epi_countries', len(countries), 'output/epidemiology/epi_metadata.tsv')} "
                   f"countries"
                   + (f" and sampled between {min(years)} and {max(years)}" if years else "")
                   + ". The most represented countries were "
                   + ", ".join(f"{name} (n={count})" for name, count in top) + ".")
        gap_note = draft.mark(2, "Sampling bias of public genome collections",
                              "Public assemblies are not a random sample of the species: say so explicitly, "
                              "and state how the country imbalance above was handled in every country-level "
                              "analysis.", "output/epidemiology/epi_metadata.tsv", kind="A")
        draft.para(f"Sampling is uneven across countries and years. {gap_note}")

    prevalence = _rows(out / "resistance_trends" / "prevalence_by_year.tsv")
    if prevalence:
        draft.heading("Resistance prevalence", 3)
        # The table holds per-country rows AND the pipeline's own "ALL"
        # aggregate per year; summing both counts every genome twice.
        aggregate = [r for r in prevalence if r.get("country") == "ALL"]
        totals: dict[str, list[int]] = {}
        for row in (aggregate or prevalence):
            entry = totals.setdefault(row.get("drug_class", ""), [0, 0])
            entry[0] += _int(row.get("n"))
            entry[1] += _int(row.get("resistant"))
        draft.para("Genotypic resistance across the dated genomes was:")
        for cls, (n, resistant) in sorted(totals.items(), key=lambda kv: -kv[1][1]):
            if not n:
                continue
            draft.bullet(f"**{cls}**: {draft.number(f'prevalence_{cls}', f'{100 * resistant / n:.1f}%', 'output/resistance_trends/prevalence_by_year.tsv')} "
                         f"({resistant}/{n} genomes)")
        draft.blank()
        zero = [cls for cls, (n, resistant) in totals.items() if n and not resistant]
        if zero:
            draft.para(f"No genome carried an accepted determinant for: {', '.join(sorted(zero))}. These "
                       "classes have no variation and cannot enter any association test.")
        write_prevalence_trend(draft, out)
        write_missing_calls(draft, out)

    agreements = measured_vs_genotypic(project_root)
    if agreements:
        draft.heading("Genotypic calls against measured susceptibility", 3)
        note = draft.mark(2, "Scope of the phenotype comparison",
                          "State which genomes carry measured phenotypes, which guideline's breakpoints were "
                          "used and who measured them; a subset's agreement does not transfer to the rest of "
                          "the collection.", f"input/{MEASURED_FILE}", kind="W")
        draft.para(f"Where measured susceptibility is available, the genotypic call can be scored rather "
                   f"than only caveated. {note}")
        for row in agreements:
            sensitivity = f"{100 * row.sensitivity:.0f}%" if row.sensitivity is not None else "NA"
            specificity = f"{100 * row.specificity:.0f}%" if row.specificity is not None else "NA"
            draft.bullet(
                f"**{row.drug_class}** ({row.genomes} genomes with a measured result): measured resistant "
                f"{draft.number(f'measured_{row.drug_class}', row.measured_resistant, f'input/{MEASURED_FILE}')}, "
                f"called resistant "
                f"{draft.number(f'called_{row.drug_class}', row.genotype_resistant, 'output/amr/')}; "
                f"sensitivity {sensitivity}, specificity {specificity} "
                f"({row.false_positive} called without a measured resistance, "
                f"{row.false_negative} measured resistant with no determinant)")
        draft.blank()

    counted = measured_by_determinant_count(project_root, organism)
    levels = determinant_levels(organism)
    low_level = {site for site, level in levels.items() if level == "low"}
    if counted:
        draft.heading("How much resistance one determinant buys", 3)
        note = draft.mark(2, "Grading of determinants",
                          "State which catalogue sites are graded low-level and on what evidence, and use "
                          "'low-level' rather than 'resistant' for a genome whose only determinant is one of "
                          "them.", "modules/amr/mutation_catalogs/", kind="K")
        draft.para("Measured resistance by the number of determinants a genome carries. A site that only "
                   f"shifts the MIC behaves differently from one that crosses the breakpoint. {note}")
        for drug_class, (rows, p) in counted.items():
            parts = ", ".join(
                f"{row.determinants}: {draft.number(f'mic_{drug_class}_{row.determinants}', row.measured_resistant, f'input/{MEASURED_FILE}')}"
                f"/{row.genomes} resistant ({100 * row.measured_resistant / row.genomes:.1f}%)"
                for row in rows if row.genomes)
            tail = f"; carriers vs non-carriers p = {p:.2g}" if p is not None else ""
            draft.bullet(f"**{drug_class}** -- {parts}{tail}")
        draft.blank()
        if low_level:
            draft.para("Catalogue sites graded low-level here: " + ", ".join(sorted(low_level)) + ".")

    mlst = _rows(out / "typing" / "mlst_calls.tsv")
    if mlst:
        draft.heading("Sequence typing", 3)
        unresolved = sum(1 for r in mlst if r.get("st", "-") in ("-", "", "ND"))
        note = draft.mark(2, "Unresolved sequence types",
                          "Decide how the unresolved STs are presented: in a diverse, recombining species a "
                          "high share of novel or partial alleles is expected, and should be reported as "
                          "such rather than as a failure.", "output/typing/mlst_calls.tsv", kind="W")
        draft.para(f"MLST assigned a sequence type to "
                   f"{draft.number('mlst_assigned', len(mlst) - unresolved, 'output/typing/mlst_calls.tsv')} of "
                   f"{draft.number('mlst_total', len(mlst), 'output/typing/mlst_calls.tsv')} genomes; "
                   f"{draft.number('mlst_unresolved', unresolved, 'output/typing/mlst_calls.tsv')} remained "
                   f"unresolved. {note}")

    lineages = _rows(out / "phylogeny" / "lineage_assignments.tsv")
    if lineages:
        draft.heading("Population structure", 3)
        write_population_structure(draft, out, lineages)

    bins = read_pangenome_bins(out / "pangenomics" / "summary_statistics.txt")
    if bins:
        draft.heading("Pangenome", 3)
        parts = ", ".join(f"{label.lower()} {draft.number(label, count, 'output/pangenomics/summary_statistics.txt')}"
                          for label, count in bins.items() if label != "Total genes")
        draft.para(f"The pangenome of the analysed genomes comprised {parts}.")
        profile = singleton_length_profile(out / "pangenomics" / "gene_presence_absence.csv")
        if profile:
            frag_note = draft.mark(2, "Single-genome gene families",
                                   "These families are short and mostly hypothetical, which is what contig-end "
                                   "fragments look like. Either filter them by length before reporting any "
                                   "cloud or pangenome-size number, or state the artefact explicitly.",
                                   "output/pangenomics/gene_presence_absence.csv", kind="A")
            draft.para(f"{draft.number('singletons', int(profile['singletons']), 'output/pangenomics/gene_presence_absence.csv')} "
                       "families were seen in a single genome. Their median length was "
                       f"{draft.number('singleton_median_nt', f'{profile['median_nt']:.0f}', 'output/pangenomics/gene_presence_absence.csv')} bp "
                       f"against {draft.number('core_median_nt', f'{profile['core_median_nt']:.0f}', 'output/pangenomics/gene_presence_absence.csv')} bp "
                       f"for core families; {draft.number('singleton_short_pct', f'{100 * profile['short_fraction']:.1f}%', 'output/pangenomics/gene_presence_absence.csv')} "
                       f"were shorter than 300 bp and "
                       f"{draft.number('singleton_hypothetical_pct', f'{100 * profile['hypothetical_fraction']:.1f}%', 'output/pangenomics/gene_presence_absence.csv')} "
                       f"were annotated as hypothetical. {frag_note}")

    origins = _rows(out / "resistance_emergence" / "determinant_origins.tsv")
    if origins:
        draft.heading("Repeated emergence of resistance", 3)
        clonal = [r for r in origins if r.get("pattern", "").startswith("clonal")]
        repeated = [r for r in origins if r.get("pattern", "").startswith("repeated")]
        draft.para(f"{draft.number('determinants_tested', len(origins), 'output/resistance_emergence/determinant_origins.tsv')} "
                   "determinants were carried by enough genomes to test. Of these, "
                   f"{draft.number('repeated_determinants', len(repeated), 'output/resistance_emergence/determinant_origins.tsv')} "
                   "showed repeated independent emergence and "
                   f"{draft.number('clonal_determinants', len(clonal), 'output/resistance_emergence/determinant_origins.tsv')} "
                   f"{'was' if len(clonal) == 1 else 'were'} consistent with clonal spread.")
        top = max(origins, key=lambda r: _int(r.get("carriers_in_tree")))
        interp_note = draft.mark(3, "Biological reading of the convergence result",
                                 "State what repeated emergence means for this species and this drug, and "
                                 "whether the dominant determinant's independent gains are consistent with "
                                 "published population genetics of the species.",
                                 "output/resistance_emergence/determinant_origins.tsv", kind="K")
        draft.para(f"The most widely carried determinant, **{top.get('determinant', '')}** "
                   f"({top.get('drug_class', '')}), was present in "
                   f"{draft.number('top_determinant_carriers', top.get('carriers_in_tree', ''), 'output/resistance_emergence/determinant_origins.tsv')} "
                   f"genomes and arose in "
                   f"{draft.number('top_determinant_gains', top.get('gains', ''), 'output/resistance_emergence/determinant_origins.tsv')} "
                   f"independent events (observed/expected gains "
                   f"{draft.number('top_determinant_ratio', top.get('gains_ratio', ''), 'output/resistance_emergence/determinant_origins.tsv')} "
                   f"against a null of {top.get('expected_gains_random', '')} expected when carriage is "
                   f"shuffled over the tips, permutation p = "
                   f"{draft.number('top_determinant_p', top.get('p_clonal', ''), 'output/resistance_emergence/determinant_origins.tsv')}, "
                   f"largest single clade {top.get('largest_clade', '')} genomes), i.e. it emerged repeatedly "
                   f"rather than spreading from one ancestor. {interp_note}")

    geography = _rows(out / "resistance_emergence" / "determinant_geography.tsv")
    structure = _rows(out / "resistance_emergence" / "country_structure.tsv")
    if geography:
        draft.heading("Recombination and whether the tree supports these claims", 3)
        write_recombination(draft, project_root)

        draft.heading("Whether each emergence stayed in one country", 3)
        if structure:
            row = structure[0]
            draft.para(
                "The tree itself is geographically structured: reconstructing the country of each tip needs a "
                f"minimum of {draft.number('country_changes', row.get('country_changes', ''), 'output/resistance_emergence/country_structure.tsv')} "
                f"changes across {row.get('tips_with_country', '')} genomes from "
                f"{row.get('countries', '')} countries, against "
                f"{draft.number('country_changes_random', row.get('expected_changes_random', ''), 'output/resistance_emergence/country_structure.tsv')} "
                f"when the countries are shuffled over the tips (ratio {row.get('changes_ratio', '')}, "
                f"p {row.get('p_structured', '')}).")
        local = [r for r in geography if r.get("pattern") == "local emergence"]
        crossing = [r for r in geography if r.get("pattern") == "cross-border spread"]
        unknown = [r for r in geography if r.get("pattern") == "no country metadata"]
        frame_note = draft.mark(3, "Local emergence versus spread -- the paper's central claim",
                                "If almost every independent gain stays inside one country, the story is "
                                "repeated local emergence under local selection, not the spread of resistant "
                                "lineages. State which of the two the paper claims, and make the title and "
                                "abstract match it.", "output/resistance_emergence/determinant_geography.tsv", kind="X")
        draft.para(
            f"Of {draft.number('geography_determinants', len(geography), 'output/resistance_emergence/determinant_geography.tsv')} "
            f"determinants, "
            f"{draft.number('geography_local', len(local), 'output/resistance_emergence/determinant_geography.tsv')} "
            "had nine in ten or more of their independent gains confined to a single country and "
            f"{draft.number('geography_crossing', len(crossing), 'output/resistance_emergence/determinant_geography.tsv')} "
            "showed mostly cross-border clades"
            + (f" ({len(unknown)} had no country metadata and are not counted)" if unknown else "")
            + f". {frame_note}")
        write_geographic_power(draft, project_root, geography)
        for row in sorted(geography, key=lambda r: -_int(r.get("carriers_in_tree")))[:6]:
            gains = _int(row.get("gains"))
            single = _int(row.get("gains_single_country"))
            if not gains:
                continue
            draft.bullet(
                f"**{row.get('determinant', '')}** ({row.get('drug_class', '')}): {gains} independent gains "
                f"across {row.get('countries', '')} countries, "
                f"{draft.number('local_gains_' + row.get('determinant', ''), single, 'output/resistance_emergence/determinant_geography.tsv')} "
                f"of them inside a single country ({100 * single / gains:.0f}%)"
                + (f"; its widest cross-border clade holds {row.get('largest_multi_country_clade', '')} "
                   f"genomes ({row.get('largest_multi_country_countries', '')})"
                   if _int(row.get("largest_multi_country_clade")) else ""))
        draft.blank()

    consumption = _rows(out / "resistance_emergence" / "consumption_association.tsv")
    if consumption:
        draft.heading("Antibiotic consumption and resistance", 3)
        survivors = [r for r in consumption
                     if (_float(r.get("spearman_p")) or 1) <= (_float(r.get("bonferroni_alpha")) or 0)]
        draft.para(f"{draft.number('consumption_rows', len(consumption), 'output/resistance_emergence/consumption_association.tsv')} "
                   "drug-class/subset combinations were tested against national consumption.")
        if survivors:
            for row in survivors:
                draft.bullet(f"{row.get('drug_class', '')} ({row.get('subset', 'all')}): rho "
                             f"{row.get('spearman_rho', '')}, p {row.get('spearman_p', '')}")
            draft.blank()
        else:
            null_note = draft.mark(2, "No consumption association survives correction",
                                   "Report this as a negative result with the power it had, rather than "
                                   "quoting the uncorrected p values; decide whether the uncorrected trends "
                                   "are reported at all.",
                                   "output/resistance_emergence/consumption_association.tsv", kind="W")
            draft.para(f"No association survived Bonferroni correction. {null_note}")

    gwas = _rows(out / "gwas" / "gwas_summary.tsv")
    if gwas:
        draft.heading("Variants associated beyond population structure", 3)
        tested = [r for r in gwas if _int(r.get("patterns"))]
        skipped = [r for r in gwas if not _int(r.get("patterns"))]
        draft.para(f"{draft.number('gwas_classes_tested', len(tested), 'output/gwas/gwas_summary.tsv')} drug "
                   f"classes had enough cases and controls to test"
                   + (f"; {', '.join(r.get('phenotype', '') for r in skipped)} did not" if skipped else "")
                   + ".")
        for row in tested:
            draft.bullet(f"**{row.get('phenotype', '')}**: {row.get('cases', '')} cases vs "
                         f"{row.get('controls', '')} controls, "
                         f"{draft.number('gwas_hits_' + row.get('phenotype', ''), row.get('hits', ''), 'output/gwas/gwas_summary.tsv')} "
                         f"unitigs below the Bonferroni-corrected significance threshold of p = {row.get('threshold', '')}")
        draft.blank()
        annotated = _rows(out / "gwas" / "hits_annotated.tsv")
        if annotated:
            known = [r for r in annotated if r.get("known_site")]
            sites: dict[str, int] = {}
            for row in known:
                sites[row["known_site"]] = sites.get(row["known_site"], 0) + 1
            control_note = draft.mark(1, "Known-site recovery as a positive control",
                                      "Check each recovered site against the catalogue coordinates quoted in "
                                      "the Methods.", "output/gwas/hits_annotated.tsv", kind="A")
            draft.para("Mapping the significant unitigs back to the reference genes recovered the "
                       f"established resistance sites, which serves as a positive control: {control_note}")
            for site, count in sorted(sites.items(), key=lambda kv: -kv[1]):
                draft.bullet(f"{site}: {draft.number('hits_' + site, count, 'output/gwas/hits_annotated.tsv')} unitigs")
            draft.blank()
        lineage = _rows(out / "gwas" / "top_hits_lineage_test.tsv")
        if lineage:
            name_note = draft.mark(1, "Gene names in the hit table are the project's own annotation",
                                   "A gene can carry more than one product name across genomes, so check that "
                                   "each label below is the gene you mean before quoting it.",
                                   "output/gwas/hits_annotated.tsv", kind="A")
            draft.para("The top hits were also tested on the tree with the same parsimony test used for the "
                       "catalogue determinants, to separate a repeatedly arising variant from one riding a "
                       f"single lineage. {name_note}")
            for row in lineage:
                draft.bullet(f"{row.get('unitig_label', '')} ({row.get('drug_class', '')}): "
                             f"{row.get('carriers_in_tree', '')} carriers, {row.get('gains', '')} independent "
                             f"gains, ratio {row.get('gains_ratio', '')} -- {row.get('verdict', '')}")
            draft.blank()

    protein_lm = _rows(out / "protein_lm" / "gene_summary.tsv")
    if protein_lm:
        draft.heading("Protein language model scores", 3)
        draft.para("Per gene, across the screened genomes:")
        for row in protein_lm:
            gene = row.get("gene", "")
            draft.bullet(
                f"**{gene}**: "
                f"{draft.number(f'esm_truncation_{gene}', row.get('truncation', ''), 'output/protein_lm/gene_summary.tsv')} "
                f"with a truncation, "
                f"{draft.number(f'esm_missense_lof_{gene}', row.get('missense_lof', ''), 'output/protein_lm/gene_summary.tsv')} "
                f"intact but carrying a substitution scored as damaging, "
                f"{row.get('no_lof', '')} intact with no damaging change, "
                f"{row.get('missing', '')} where the gene could not be located")
        draft.blank()
        sensitivity = esm_cutoff_sensitivity(out / "protein_lm" / "genome_gene_scores.tsv")
        if sensitivity:
            cut_note = draft.mark(2, "The damaging-missense cut-off decides the headline number",
                                  "Report the counts at more than one cut-off, or justify this one against "
                                  "measured MICs; the score distribution is dense around it.",
                                  "output/protein_lm/genome_gene_scores.tsv", kind="W")
            draft.para(f"The call depends strongly on where the cut-off is put. {cut_note} Intact genomes "
                       "called damaging:")
            for gene, total, counts in sensitivity:
                parts = ", ".join(
                    f"{draft.number(f'esm_{gene}_at_{c:.0f}', count, 'output/protein_lm/genome_gene_scores.tsv')} "
                    f"at LLR < {c:.0f} ({100 * count / total:.0f}%)" for c, count in counts)
                draft.bullet(f"**{gene}** ({total} intact genomes with a substitution): {parts}")
            draft.blank()
        write_lof_validation(draft, project_root)


def write_discussion(draft: Draft, organism: str, project_root: Path) -> None:
    draft.heading("Discussion")
    frame_note = draft.mark(3, "Discussion",
                            "Written by the author: what these numbers mean for the species, how they sit "
                            "against published work, and what follows for treatment or surveillance. The "
                            "pipeline deliberately leaves this empty rather than guessing.", "", kind="W")
    draft.para(f"{frame_note} The findings to discuss, in the order the Results present them, are listed "
               "below as prompts; replace each with the argument it deserves.")
    for prompt in (
        "What the resistance prevalence across this collection does and does not say about the species, "
        "given that the phenotype is genotypic.",
        "Whether repeated independent emergence or clonal spread dominates, and what that implies for "
        "surveillance (watching selection pressure versus tracking a lineage).",
        "Why the consumption association behaves as it does, including the countries whose consumption "
        "figures are doubtful.",
        "Which association hits are credible beyond the known sites, and what experiment would test them.",
    ):
        draft.bullet(prompt)
    draft.blank()


def write_limitations(draft: Draft, project_root: Path) -> None:
    out = project_root / "output"
    draft.heading("Limitations")
    draft.para("These limitations were detected in this project's own output; each is a real property of "
               "the data, not boilerplate.")

    if _rows(out / "amr" / "amr_report.tsv"):
        agreements = measured_vs_genotypic(project_root)
        if agreements:
            # A measured subset turns the caveat into a number: say how far
            # the call is off, per class, instead of only that it might be.
            note = draft.mark(2, "Genotypic calls scored only on the genomes with measured phenotypes",
                              "Carry the per-class sensitivity and specificity into every statement about "
                              "resistance, and say that the rest of the collection has no measured result.",
                              f"input/{MEASURED_FILE}", kind="W")
            worst = max(agreements, key=lambda a: abs(a.genotype_resistant - a.measured_resistant))
            draft.bullet(
                f"Resistance was inferred from determinants. On the {worst.genomes} genomes with measured "
                f"results the call is closest for some classes and far off for others -- {worst.drug_class} "
                f"was called in {worst.genotype_resistant} against {worst.measured_resistant} measured. "
                f"{note}")
        else:
            note = draft.mark(3, "Genotypic resistance is not measured resistance",
                              "No MIC or disc-diffusion result supports any resistance call here. Either "
                              "obtain phenotypic data for a subset -- a published collection whose genomes "
                              "are already in this set is the cheapest route -- or state throughout that "
                              "every resistance figure is a genotype prediction.", "output/amr/", kind="X")
            draft.bullet(f"Resistance was inferred from determinants, never measured. {note}")

    excluded = _rows(out / "resistance_emergence" / "excluded_determinants.tsv")
    phenotypes = out / "gwas" / "phenotypes.tsv"
    if excluded and phenotypes.is_file():
        # Each phase records the determinants it dropped; only a mismatch is
        # a problem, and after the association study started applying the
        # same list there is usually none.
        gwas_excluded = {r.get("determinant", "") for r in _rows(out / "gwas" / "excluded_determinants.tsv")}
        missing = sorted({r.get("determinant", "") for r in excluded} - gwas_excluded)
        if missing:
            note = draft.mark(3, "A determinant excluded from one analysis but kept in another",
                              "These determinants are dropped from the emergence analysis but still define "
                              "the association study's phenotype, so the two analyses do not describe the "
                              "same phenotype. Rerun the association study with the same exclusions, or "
                              "report the inconsistency.",
                              "output/resistance_emergence/excluded_determinants.tsv", kind="W")
            draft.bullet(f"{', '.join(missing)} excluded from the emergence analysis but still inside the "
                         f"association phenotype. {note}")

    profile = singleton_length_profile(out / "pangenomics" / "gene_presence_absence.csv")
    if profile and profile["short_fraction"] > 0.3:
        note = draft.mark(2, "Pangenome inflated by assembly fragments",
                          "Report the pangenome with a minimum gene length, or exclude single-genome "
                          "families, and say which choice was made.",
                          "output/pangenomics/gene_presence_absence.csv", kind="A")
        draft.bullet(f"{100 * profile['short_fraction']:.0f}% of the single-genome gene families are shorter "
                     f"than 300 bp, so the cloud and total pangenome size are inflated by contig-end "
                     f"fragments. {note}")

    islands, broken = island_contig_breaks(out / "virulence" / "pathogenicity_islands.tsv")
    if islands and broken / islands > 0.1:
        note = draft.mark(2, "Island coordinates crossing contig boundaries",
                          "Either restrict island calls to those contained in one contig or drop the island "
                          "analysis from the paper; coordinates spanning a contig junction are not real "
                          "intervals.", "output/virulence/pathogenicity_islands.tsv", kind="A")
        draft.bullet(f"{broken} of {islands} predicted genomic islands ({100 * broken / islands:.1f}%) start "
                     f"and end on different contigs. {note}")

    calls_path = out / "amr" / "point_mutation_calls.tsv"
    lof = loss_of_function_profile(calls_path)
    quality = lof_assembly_quality(calls_path, out / "qc" / "qc_report.tsv")
    genomes = len(_rows(out / "amr" / "amr_report.tsv")) or 1
    for site, resistant, missing in lof:
        groups = quality.get(site, {})
        called, intact = groups.get("resistant"), groups.get("wild_type")
        if resistant / genomes > 0.2:
            # Same assembly quality in both groups means fragmentation does
            # not explain the call, which makes it a biological question.
            artefact = bool(called and intact and called[1] > 1.5 * intact[1])
            evidence = ""
            if called and intact:
                evidence = (f" The called genomes have a median of {called[1]:.0f} contigs ({called[3]:.0f} "
                            f"at the 90th percentile, N50 {called[2]:,.0f} bp) against {intact[1]:.0f} "
                            f"({intact[3]:.0f}, {intact[2]:,.0f} bp) for the intact ones, so assembly "
                            f"fragmentation "
                            + ("explains much of it" if artefact else "does not explain it") + ".")
            note = draft.mark(3 if artefact else 2, f"{site} truncation called in a large share of genomes",
                              "Check these calls against the literature for this gene: a dispensable gene can "
                              "truly be truncated this often, but a resistance claim needs more than the call."
                              if not artefact else
                              "The call tracks assembly quality, so treat it as unreliable and recall it from "
                              "better assemblies before using it.", "output/amr/point_mutation_calls.tsv",
                              kind="A" if artefact else "K")
            draft.bullet(f"{site} loss of function was called in {resistant} of {genomes} genomes "
                         f"({100 * resistant / genomes:.1f}%).{evidence} {note}")
        absent = groups.get("missing")
        if missing and missing / genomes > 0.01:
            evidence = ""
            if absent and intact:
                evidence = (f" Their assemblies are the most broken in the set: median {absent[1]:.0f} "
                            f"contigs and {absent[3]:.0f} at the 90th percentile, against {intact[1]:.0f} "
                            f"and {intact[3]:.0f} where the gene was found.")
            note = draft.mark(2, f"{site} absent from fragmented assemblies",
                              "Treat an absent gene in a fragmented assembly as missing data, not as wild "
                              "type and not as loss of function.", "output/amr/point_mutation_calls.tsv", kind="A")
            draft.bullet(f"{site} could not be located in {missing} genomes.{evidence} {note}")

    for gene, total, counts in esm_cutoff_sensitivity(out / "protein_lm" / "genome_gene_scores.tsv"):
        primary, strict = counts[0], counts[1]
        if total and primary[1] / total > 0.4:
            note = draft.mark(3, f"{gene}: most intact genomes called damaging by the model",
                              "A prediction that calls the majority of genomes damaging cannot carry a "
                              "resistance claim on its own. Either validate the cut-off against measured "
                              "MICs or present the scores as a ranking, not as calls.",
                              "output/protein_lm/genome_gene_scores.tsv", kind="X")
            draft.bullet(f"{gene}: {100 * primary[1] / total:.0f}% of intact genomes are called damaging at "
                         f"LLR < {primary[0]:.0f}, but only {100 * strict[1] / total:.0f}% at "
                         f"LLR < {strict[0]:.0f}, so the threshold drives the result. {note}")

    annotation_dirs = len(list((out / "annotation").glob("*/"))) if (out / "annotation").is_dir() else 0
    summary_rows = len(_rows(out / "annotation" / "annotation_summary.tsv"))
    if annotation_dirs and summary_rows and summary_rows < annotation_dirs:
        note = draft.mark(1, "Annotation summary covers fewer genomes than were annotated",
                          "The per-genome annotation directories are the truth here; regenerate the summary "
                          "before quoting any annotation count.", "output/annotation/", kind="A")
        draft.bullet(f"annotation_summary.tsv lists {summary_rows} genomes while {annotation_dirs} annotation "
                     f"directories exist, so the summary was overwritten by a later partial run. {note}")

    if _rows(out / "resistance_emergence" / "determinant_geography.tsv"):
        note = draft.mark(2, "Parsimony counts a minimum, and sampling is uneven",
                          "The country reconstruction gives the fewest changes that explain the tree, so "
                          "cross-border movement is a lower bound; and a country with few genomes cannot "
                          "show a cross-border clade at all. Say both.",
                          "output/resistance_emergence/determinant_geography.tsv", kind="W")
        draft.bullet("Gains confined to one country may simply reflect which countries were sampled, and "
                     f"parsimony reports the minimum number of country changes. {note}")

    epi = _rows(out / "epidemiology" / "epi_metadata.tsv")
    qc = _rows(out / "qc" / "qc_report.tsv")
    if epi and qc and len(epi) < len(qc):
        note = draft.mark(2, "Metadata coverage",
                          "State how many genomes entered each metadata-dependent analysis, and whether the "
                          "genomes without a country or a date differ systematically from the rest.",
                          "output/epidemiology/epi_metadata.tsv", kind="W")
        draft.bullet(f"Only {len(epi)} of {len(qc)} genomes carry usable country/date metadata, so every "
                     f"country- or year-level analysis uses a subset. {note}")
    draft.blank()


def write_back_matter(draft: Draft, project_root: Path) -> None:
    draft.heading("Data and code availability")
    note = draft.mark(2, "Accessions and deposition",
                      "List the accession of every genome used (or the accession list as a supplementary "
                      "file) and state where the pipeline's configuration for this project is deposited.", "", kind="W")
    draft.para(f"All genomes are public assemblies; the accession list is in this project's input manifest. "
               f"{note} The pipeline source is versioned; project data and results are kept out of the code "
               "repository.")
    figures = sorted((project_root / "output" / "manuscript" / "figures").glob("*.svg"))
    draft.heading("Figures")
    if figures:
        # Every figure the Results points at must exist, and every figure that
        # exists should be pointed at. Both directions are checked here rather
        # than left to the author to notice.
        registered = {name for name, _number, _panel in FIGURE_FOR_SECTION.values()}
        on_disk = {path.name for path in figures}
        orphaned = sorted(on_disk - registered)
        missing = sorted(registered - on_disk)

        note = draft.mark(1, "Figure captions and print-size check",
                          "Check each panel at print size and give every figure the caption the "
                          "journal wants; the files are vector SVG and convert to PDF or EPS "
                          "without loss.", "output/manuscript/figures/", kind="W")
        palette = _rows(project_root / "output" / "manuscript" / "figures" / "palette_check.tsv")
        failed = [r for r in palette if r.get("status") == "FAIL"]
        draft.para(
            f"Drawn from this project's own output; "
            f"{draft.number('figures_written', len(figures), 'output/manuscript/figures/')} files, "
            f"all referenced from the Results. {note}"
            + (f" Colour separation was checked for normal and dichromatic vision and for contrast "
               f"against the figure background: {len(failed)} pair(s) failed."
               if palette else ""))
        for path in figures:
            section = next((title for title, (name, _n, _p) in FIGURE_FOR_SECTION.items()
                            if name == path.name), "")
            draft.bullet(f"`{path.name}`" + (f" -- {section}" if section else ""))

        if missing:
            gap = draft.mark(2, "A figure the Results cites is not on disk",
                             "The Results points at a figure file that was not written -- the figure "
                             "builder was skipped or failed. Regenerate the figures before "
                             "submission.", "output/manuscript/figures/", kind="A")
            draft.para("Cited but not generated: " + ", ".join(f"`{n}`" for n in missing) + f". {gap}")
        if orphaned:
            spare = draft.mark(1, "A figure exists that no Results section cites",
                               "Either cite it from the section it belongs to by registering it, or "
                               "move it to the supplementary material. An uncited figure is one a "
                               "reviewer will ask about.", "output/manuscript/figures/", kind="W")
            draft.para("Generated but uncited: " + ", ".join(f"`{n}`" for n in orphaned)
                       + f". {spare}")
    else:
        draft.para("No figures have been generated yet.")
    draft.blank()
    draft.heading("Tables to prepare")
    for item in (
        "Table 1: the dataset -- genomes per country and per year.",
        "Table 2: determinants on the tree, with carriers, independent gains, the clonal test and "
        "the share of gains confined to one country.",
        "Table 3: association results per drug class, with the catalogued sites recovered.",
        "Table 4: genotypic calls against measured susceptibility, per drug class.",
    ):
        draft.bullet(item)
    draft.blank()


# ----------------------------------------------------------------- entry point


@dataclass(frozen=True)
class ManuscriptSummary:
    output_dir: Path
    headings: int
    marks_by_level: dict[int, int]
    numbers: int
    marks_by_kind: dict[str, int] = field(default_factory=dict)


# ------------------------------------------- rigour of the Results sections

# Which figure belongs to which Results subsection. Declared in one place so
# the Results text and the figure files cannot drift apart, and so a
# subsection with no figure is visible as a gap rather than hidden.
FIGURE_FOR_SECTION = {
    "Dataset": ("figure1_dataset.svg", 1, ""),
    "Resistance prevalence": ("figure6_trends.svg", 7, ""),
    "Protein language model scores": ("figure7_protein_lm.svg", 8, ""),
    "Population structure": ("figure0_tree.svg", 2, ""),
    "Genotypic calls against measured susceptibility": ("figure5_validation.svg", 3, "a"),
    # The same figure's second panel is the determinant-dose result, so that
    # subsection points at the panel rather than going unillustrated.
    "How much resistance one determinant buys": ("figure5_validation.svg", 3, "b"),
    "Repeated emergence of resistance": ("figure2_emergence.svg", 4, "a"),
    # Panel b of the same figure is exactly the single-country question, which
    # is the paper's central claim and must not go unillustrated.
    "Whether each emergence stayed in one country": ("figure2_emergence.svg", 4, "b"),
    "Antibiotic consumption and resistance": ("figure4_consumption.svg", 5, ""),
    "Variants associated beyond population structure": ("figure3_gwas.svg", 6, ""),
    "Recombination and whether the tree supports these claims": ("figure8_recombination.svg", 9, ""),
    "Pangenome": ("figure9_pangenome.svg", 10, ""),
    "Sequence typing": ("figure10_sequence_typing.svg", 11, ""),
}

# Subsections that describe the collection rather than test anything. They
# still say so in the text -- a reader must not have to guess whether a
# passage is a claim -- and the author is asked to confirm the intent. This
# list is not a way to silence the check: a subsection that makes any claim
# about resistance does not belong here.
DESCRIPTIVE_SECTIONS = frozenset({"Dataset", "Pangenome", "Sequence typing"})

# What counts as a test statistic. A count or a percentage is not one: a
# Results subsection that reports only "n of m genomes carried X" has
# described the data without testing anything, and a reviewer will say so.
_STATISTIC = re.compile(
    r"\bp\s*(?:=|<|>|value|\d)|\bR2\b|\bR\^?2\b|significance threshold"
    r"|odds ratio|\bOR\s*=|95\s*per cent confidence|95%\s*CI|confidence interval"
    r"|Spearman|Pearson|adjusted Rand|silhouette|sensitivity|specificity"
    r"|Fisher|Bonferroni|permutation|against a null|when .* shuffled",
    re.IGNORECASE)
_FIGURE_REF = re.compile(r"\bFigure\s+\d+", re.IGNORECASE)


def results_subsections(lines: list[str]) -> list[tuple[str, int, int]]:
    """(title, first line, last line) for each `###` block inside Results."""
    try:
        start = lines.index("## Results")
    except ValueError:
        return []
    end = next((i for i in range(start + 1, len(lines))
                if lines[i].startswith("## ")), len(lines))
    heads = [i for i in range(start, end) if lines[i].startswith("### ")]
    spans = []
    for position, head in enumerate(heads):
        stop = heads[position + 1] if position + 1 < len(heads) else end
        spans.append((lines[head][4:].strip(), head, stop))
    return spans


def enforce_results_rigour(draft: Draft) -> None:
    """Every Results subsection must carry a test statistic and point at a
    figure. Where one is missing the subsection is marked, so the gap appears
    in the author's list instead of surviving to a reviewer.

    This runs after the Results are written, and edits the text in reverse
    order so that earlier line numbers stay valid.
    """
    spans = results_subsections(draft.lines)
    held = draft.section
    for title, head, stop in reversed(spans):
        body = "\n".join(draft.lines[head + 1:stop])
        draft.section = title
        additions: list[str] = []

        figure = FIGURE_FOR_SECTION.get(title)
        if figure and not _FIGURE_REF.search(body):
            name, number, panel = figure
            where = f"Figure {number}{panel}" if panel else f"Figure {number}"
            additions.append(f"This result is shown in {where} (`{name}`).")
        elif not figure:
            note = draft.mark(2, "No figure supports this subsection",
                              "Either make a figure for this result and register it in "
                              "FIGURE_FOR_SECTION, or fold the subsection into one that has a "
                              "figure. A Results subsection with no figure is usually a "
                              "paragraph that belongs somewhere else.",
                              "output/manuscript/figures/", kind="A")
            additions.append(f"No figure accompanies this subsection. {note}")

        if not _STATISTIC.search(body):
            if title in DESCRIPTIVE_SECTIONS:
                note = draft.mark(1, "Subsection declared descriptive",
                                  "This subsection is reported as describing the collection rather than "
                                  "testing a hypothesis, so it carries no statistic by design. Confirm "
                                  "that is what you intend here, and that nothing in it reads as a "
                                  "claim.", "", kind="W")
                additions.append("This subsection is descriptive: it reports what the collection "
                                 f"contains and makes no statistical claim. {note}")
            else:
                note = draft.mark(2, "No test statistic in this subsection",
                                  "This subsection reports counts without testing anything. Add the "
                                  "test and its statistic, or add the subsection to "
                                  "DESCRIPTIVE_SECTIONS if it genuinely makes no claim.", "", kind="A")
                additions.append(f"This subsection reports no test statistic. {note}")

        if additions:
            draft.lines[stop:stop] = additions + [""]
    draft.section = held


def write_review_findings(draft: Draft, project_root: Path) -> None:
    """Findings returned by a reviewer, rendered as marks.

    They are rendered, never applied: a returned file is data about the
    draft, not an instruction to it. Nothing here edits a sentence, changes a
    number or adds a citation -- each finding becomes a mark the author
    accepts or rejects, which is the same path every other mark takes.
    """
    findings, freshness = read_findings(project_root)
    if not findings:
        return

    draft.heading("Raised by review", 3)
    draft.para(
        f"{len(findings)} finding(s) came back from a review of the draft"
        + (f", {freshness}" if freshness else "")
        + ". A review is a reading, not a measurement: it is not reproducible, so none of it has "
          "been written into the text. Each finding is a mark below, to accept or reject.")
    held = draft.section
    for finding in findings:
        # The mark is filed under the section the finding is ABOUT, not under
        # this one, so the checklist sorts it next to the text it concerns.
        draft.section = finding.section
        note = draft.mark(finding.severity, finding.claim,
                          finding.what_to_check
                          + (f' Quoted from the draft: "{finding.quote}"' if finding.quote else "")
                          + (" (This was returned against an earlier draft, so check the quoted "
                             "sentence is still there.)" if finding.stale else ""),
                          finding.source, kind="S")
        draft.bullet(f"**{finding.section}** -- {finding.claim} {note}")
    draft.section = held
    draft.blank()


def write_completion_audit(draft: Draft, project_root: Path) -> None:
    """What the written sections contain, and what the machine found in them.

    The prose itself stays in its own file -- it is not reproduced here and
    never enters the generated manuscript. What enters is the audit: a number
    that is not in numbers.tsv, and anything shaped like a citation. Those are
    the two failures a careful human reader cannot be relied on to catch, the
    first because an invented number looks like every other number in the
    sentence, and the second because a plausible reference is the easiest
    thing in the world to invent and the hardest to notice.
    """
    audit = audit_completion(project_root)
    completion_brief(project_root)
    if audit is None:
        note = draft.mark(
            2, "The sections that need writing have not been written",
            f"The pipeline leaves the interpretation, the framing and the comparison with "
            f"published work to a person. `{BRIEF_FILE}` lists what is missing and the evidence "
            f"for each; the prose goes in `{COMPLETION_FILE}`, which is audited on the next run "
            f"and never merged into this manuscript.",
            "output/manuscript/" + BRIEF_FILE, kind="W")
        draft.heading("Sections still to be written", 3)
        draft.para(
            "The Discussion, the framing, the comparison with published work and the clinical "
            f"implications are not generated: they need a library and a judgement. {note}")
        return

    draft.heading("Drafted prose and its audit", 3)
    draft.para(
        f"{draft.number('completion_words', audit.words, 'output/manuscript/' + COMPLETION_FILE)} "
        f"words have been drafted in `{COMPLETION_FILE}`, covering "
        + (", ".join(audit.sections) if audit.sections else "no section")
        + ". That file is kept separate from this manuscript and is not generated from the "
          "data, so every sentence in it is the author's to own. It was checked mechanically "
          "against the numbers this pipeline recorded.")

    if audit.missing_sections:
        note = draft.mark(2, "Sections that still have no prose",
                          "Write them, or decide deliberately that the paper does not need "
                          f"them. `{BRIEF_FILE}` lists the evidence available for each.",
                          "output/manuscript/" + BRIEF_FILE, kind="W")
        draft.para("Not yet written: " + ", ".join(audit.missing_sections) + f". {note}")

    if audit.unverified_numbers:
        note = draft.mark(
            3, "A number in the drafted prose is not one this pipeline produced",
            "Each number below appears in the written sections but not in numbers.tsv. Either "
            "it came from the literature -- in which case it needs a reference and should be "
            "marked as external -- or it was computed somewhere the pipeline cannot see, or it "
            "is wrong. A number that cannot be traced to a source file must not reach a "
            "reviewer.", "output/manuscript/" + AUDIT_FILE, kind="D")
        draft.para(
            f"{draft.number('completion_unverified_numbers', len(audit.unverified_numbers), 'output/manuscript/' + AUDIT_FILE)} "
            f"number(s) in the drafted prose do not appear in `{NUMBERS_FILE}`. {note}")
        for row in audit.unverified_numbers[:10]:
            draft.bullet(f"**{row.detail}** in *{row.section}*: \"{row.excerpt}\"")
        draft.blank()

    if audit.citations:
        note = draft.mark(
            3, "The drafted prose contains something shaped like a citation",
            "The completion file is meant to carry `[CITE: ...]` placeholders, not references. "
            "Check every one of these against the actual paper before it goes anywhere: a "
            "reference that was generated rather than read is wrong far more often than it "
            "looks, and it is unrecoverable once submitted.",
            "output/manuscript/" + AUDIT_FILE, kind="D")
        draft.para(
            f"{draft.number('completion_citations', len(audit.citations), 'output/manuscript/' + AUDIT_FILE)} "
            f"passage(s) look like a reference rather than a placeholder. {note}")
        for row in audit.citations[:10]:
            draft.bullet(f"`{row.detail}` in *{row.section}*: \"{row.excerpt}\"")
        draft.blank()

    if audit.clean:
        draft.para("No untraceable number and nothing citation-shaped was found in the drafted "
                   "prose. That is a check on its numbers, not on its reasoning.")
    if audit.placeholders:
        draft.para(
            f"{draft.number('completion_placeholders', audit.placeholders, 'output/manuscript/' + COMPLETION_FILE)} "
            f"`[CITE: ...]` placeholder(s) are waiting for a reference the author supplies.")


def write_review_summary(draft: Draft) -> None:
    """Every marked passage, grouped by what it needs rather than by where it
    sits in the text -- so the author's list and the pipeline's list are two
    separate lists, not one long one."""
    draft.heading("Review summary")
    draft.para(f"Each mark reads `{MARK}`-per-urgency then `[KIND+urgency]`, for example "
               f"`{MARK * 3} [X3]`. The kind says what the passage needs, the digit how badly. "
               f"The full list with sources is in `{CHECKLIST_FILE}`; every number in the text "
               f"is in `{NUMBERS_FILE}` with its source file.")

    draft.heading("What the marks mean", 3)
    draft.lines.append("| mark | meaning | who acts | count |")
    draft.lines.append("|---|---|---|---|")
    for kind in KIND_ORDER:
        count = sum(1 for n in draft.notes if n.kind == kind)
        draft.lines.append(f"| `[{kind}]` | {KIND_MEANING[kind]} | {KIND_OWNER[kind]} | {count} |")
    draft.blank()
    for level in (3, 2, 1):
        count = sum(1 for n in draft.notes if n.level == level)
        draft.bullet(f"{MARK * level} ({count}): {LEVEL_MEANING[level]}")
    draft.blank()

    pipeline_work = [n for n in draft.notes if KIND_OWNER[n.kind] == "pipeline"]
    if pipeline_work:
        draft.heading("Still the pipeline's to do", 3)
        draft.para("These need computation, not a decision. Nothing here is waiting on the author.")
        for note in sorted(pipeline_work, key=lambda n: (-n.level, n.marker_id)):
            draft.bullet(f"**[{note.marker_id}] {MARK * note.level} {note.tag} {note.section} -- "
                         f"{note.claim}.** {note.what_to_check}"
                         + (f" (source: {note.source})" if note.source else ""))
        draft.blank()

    author_work = [n for n in draft.notes if KIND_OWNER[n.kind] != "pipeline"]
    if author_work:
        draft.heading("The author's to do", 3)
        draft.para("Hardest first. An unsupported claim comes before a missing citation, because "
                   "rewording a claim can remove the need for the citation.")
        by_kind = {kind: [n for n in author_work if n.kind == kind] for kind in KIND_ORDER}
        for kind in KIND_ORDER:
            notes = by_kind.get(kind) or []
            if not notes:
                continue
            draft.para(f"**`[{kind}]` -- {KIND_MEANING[kind]}**")
            for note in sorted(notes, key=lambda n: (-n.level, n.marker_id)):
                draft.bullet(f"**[{note.marker_id}] {MARK * note.level} {note.tag} {note.section} -- "
                             f"{note.claim}.** {note.what_to_check}"
                             + (f" (source: {note.source})" if note.source else ""))
            draft.blank()


def _write_tsv(path: Path, header: tuple[str, ...], rows: list[tuple[str, ...]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run_manuscript_draft(project_root: Path) -> ManuscriptSummary:
    """Writes manuscript.md plus its review checklist and number audit."""
    organism = read_organism(project_root)
    # Collected here rather than read from an older file: a version table that
    # lags the environment is worse than none.
    run_tool_versions(project_root)
    draft = Draft()
    write_front_matter(draft, organism, project_root)
    write_methods(draft, organism, project_root)
    write_results(draft, organism, project_root)
    enforce_results_rigour(draft)
    write_discussion(draft, organism, project_root)
    write_limitations(draft, project_root)
    write_back_matter(draft, project_root)
    write_review_findings(draft, project_root)
    write_completion_audit(draft, project_root)
    write_review_summary(draft)

    out_dir = project_root / "output" / "manuscript"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / MANUSCRIPT_FILE).write_text("\n".join(draft.lines).rstrip() + "\n", encoding="utf-8")
    _write_tsv(out_dir / CHECKLIST_FILE,
               ("marker_id", "tag", "kind", "kind_meaning", "who_acts", "marks", "level",
                "section", "claim", "what_to_check", "source"),
               [(n.marker_id, n.tag, n.kind, KIND_MEANING[n.kind], KIND_OWNER[n.kind],
                 MARK * n.level, str(n.level), n.section, n.claim, n.what_to_check, n.source)
                for n in sorted(draft.notes,
                                key=lambda n: (KIND_ORDER.index(n.kind), -n.level, n.marker_id))])
    _write_tsv(out_dir / NUMBERS_FILE, ("key", "value", "source"),
               [(n.key, n.value, n.source) for n in draft.numbers])
    # Built from the draft that was just written, so the packet a reviewer
    # picks up is never a run behind the manuscript it asks about.
    build_packet(project_root)
    completion = audit_completion(project_root)
    if completion is not None:
        write_audit(completion, out_dir / AUDIT_FILE)
    return ManuscriptSummary(
        out_dir,
        sum(1 for line in draft.lines if line.startswith("#")),
        {level: sum(1 for n in draft.notes if n.level == level) for level in (1, 2, 3)},
        len(draft.numbers),
        {kind: sum(1 for n in draft.notes if n.kind == kind) for kind in KIND_ORDER},
    )
