"""The parts of the paper a pipeline cannot write -- and a machine check on them.

Some sections are not decidable from the data: what the findings mean, how
they sit against the literature, what follows for treatment. Those have to be
written by someone. This module makes room for that writing WITHOUT letting it
contaminate the generated manuscript, and then audits it.

    completion_brief()   the pipeline states which sections are missing, what
                         numbers are available for each, and the rules
    audit_completion()   every number in the written prose is checked against
                         numbers.tsv, and anything citation-shaped is flagged

The audit is the point. A person checking references one by one will catch an
invented citation, because a citation announces itself. An invented NUMBER
announces nothing -- it sits in a sentence looking exactly like the forty real
numbers around it, and no amount of careful reading finds it reliably. So the
numbers are checked mechanically, against the only list of numbers the
pipeline will vouch for.

Nothing here is merged into manuscript.md. The completion is a separate file;
the generated manuscript stays regenerable, and what a person wrote stays
theirs.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

COMPLETION_FILE = "manuscript_completion.md"
BRIEF_FILE = "completion_brief.md"
AUDIT_FILE = "completion_audit.tsv"

# Sections the pipeline deliberately leaves empty, with what it can offer the
# writer for each. Keyed by the heading the completion file should use.
SECTIONS = {
    "Discussion": (
        "What these results mean for this species, and what follows from them.",
        ("resistance_emergence/determinant_origins.tsv",
         "resistance_emergence/geographic_power.tsv",
         "resistance_trends/trends.tsv",
         "phylogeny/population_geography.tsv"),
    ),
    "Framing and novelty": (
        "What question this paper answers that was open before, in one paragraph.",
        ("manuscript/numbers.tsv",),
    ),
    "Comparison with published work": (
        "How each main result sits against what is already published for this species.",
        ("resistance_trends/trends.tsv", "phylogeny/lineage_composition.tsv"),
    ),
    "Clinical and surveillance implications": (
        "What a clinician or a surveillance programme should do differently, if anything.",
        ("resistance_trends/trends.tsv", "manuscript/genotype_vs_measured_mic.md"),
    ),
}

# A number worth checking: at least two significant figures, or a percentage,
# or scientific notation. Years and small counts are excluded deliberately --
# flagging "one of the four lineages" as an unverified statistic would bury
# the real findings in noise.
_NUMBER = re.compile(r"(?<![\w.])(\d+\.\d+(?:e[+-]?\d+)?|\d{2,}(?:,\d{3})*(?:\.\d+)?)\s*(%|per cent)?")
_YEAR = re.compile(r"^(19|20)\d{2}$")

# Anything shaped like a reference. The completion must carry placeholders,
# not citations: a fabricated reference that survives to submission is not
# recoverable, and the model writing this cannot be trusted to tell a real
# one from an invented one.
# No \b before "(": a word boundary cannot exist between a space and an
# opening bracket, so "(2019)" slipped through every author-year citation.
_CITATION = re.compile(
    r"doi\s*:|doi\.org/|PMID\s*:?\s*\d|\bet al\.?|"
    r"\((?:19|20)\d{2}[a-z]?\)|"                      # (2019), (2019a)
    r"[A-Z][a-z]+\s+(?:and|&)\s+[A-Z][a-z]+\s*,?\s*\(?(?:19|20)\d{2}|"
    r"[A-Z][a-z]+\s+(?:19|20)\d{2}\b|"                # Smith 2019
    r"\[\d{1,3}(?:\s*[,-]\s*\d{1,3})*\]",            # [12], [3-5]
    re.IGNORECASE)
PLACEHOLDER = re.compile(r"\[CITE:[^\]]*\]")


@dataclass(frozen=True)
class AuditRow:
    kind: str
    section: str
    detail: str
    excerpt: str


@dataclass(frozen=True)
class CompletionAudit:
    path: Path
    words: int
    sections: tuple[str, ...]
    missing_sections: tuple[str, ...]
    unverified_numbers: tuple[AuditRow, ...]
    citations: tuple[AuditRow, ...]
    placeholders: int

    @property
    def clean(self) -> bool:
        return not self.unverified_numbers and not self.citations


def known_numbers(project_root: Path) -> set[str]:
    """Every number the pipeline will vouch for, in the forms it writes them.

    Both the raw value and a comma-stripped form are kept, because the draft
    writes 123,360 where the source file holds 123360 and a writer may copy
    either."""
    path = project_root / "output" / "manuscript" / "numbers.tsv"
    values: set[str] = set()
    if not path.is_file():
        return values
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            value = (row.get("value") or "").strip()
            if not value:
                continue
            for form in {value, value.replace(",", ""), value.rstrip("%").strip()}:
                if not form:
                    continue
                values.add(form)
                # a value written to fewer decimals is still the same number
                try:
                    number = float(form)
                except ValueError:
                    continue
                for digits in (0, 1, 2, 3):
                    values.add(f"{number:.{digits}f}")
                    values.add(f"{number:.{digits}f}".rstrip("0").rstrip("."))
    return values


def _sections_of(text: str) -> dict[str, str]:
    """{heading: body} for each `## ` section."""
    out: dict[str, str] = {}
    current = ""
    for line in text.splitlines():
        if line.startswith("## "):
            current = line[3:].strip()
            out[current] = ""
        elif current:
            out[current] += line + "\n"
    return out


def audit_completion(project_root: Path) -> CompletionAudit | None:
    """Check the written prose against what the pipeline measured."""
    path = project_root / "output" / "manuscript" / COMPLETION_FILE
    if not path.is_file():
        return None
    text = path.read_text(encoding="utf-8", errors="replace")
    sections = _sections_of(text)
    vouched = known_numbers(project_root)

    unverified: list[AuditRow] = []
    citations: list[AuditRow] = []
    for heading, body in sections.items():
        for line in body.splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith(("<!--", ">")):
                continue
            for match in _NUMBER.finditer(stripped):
                raw = match.group(1)
                if _YEAR.match(raw.replace(",", "")):
                    continue
                candidates = {raw, raw.replace(",", "")}
                if match.group(2):
                    candidates |= {f"{raw}%", f"{raw.replace(',', '')}%"}
                if candidates & vouched:
                    continue
                unverified.append(AuditRow(
                    "number not in numbers.tsv", heading, raw, stripped[:160]))
            # Every match, not the first: one sentence can carry an author-year
            # and a DOI, and reporting one of them hides the other.
            without_placeholders = PLACEHOLDER.sub("", stripped)
            for found in {m.group(0) for m in _CITATION.finditer(without_placeholders)}:
                citations.append(AuditRow(
                    "citation-shaped text", heading, found, stripped[:160]))

    return CompletionAudit(
        path, len(text.split()), tuple(sections),
        tuple(name for name in SECTIONS if name not in sections),
        tuple(unverified), tuple(citations),
        len(PLACEHOLDER.findall(text)))


def write_audit(audit: CompletionAudit, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["kind\tsection\tdetail\texcerpt"]
    for row in (*audit.unverified_numbers, *audit.citations):
        lines.append(f"{row.kind}\t{row.section}\t{row.detail}\t{row.excerpt}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def completion_brief(project_root: Path) -> Path | None:
    """What still needs writing, what evidence there is for each, and the rules.

    Written by the pipeline so that whoever drafts the missing sections -- a
    person or a model -- starts from the numbers rather than from memory.
    """
    manuscript = project_root / "output" / "manuscript" / "manuscript.md"
    if not manuscript.is_file():
        return None
    out = project_root / "output" / "manuscript"
    existing = audit_completion(project_root)
    written = set(existing.sections) if existing else set()

    lines = [
        "# What still needs writing",
        "",
        f"Write into `{COMPLETION_FILE}` beside this file, one `## ` heading per section",
        "below. It is a SEPARATE file: it is never merged into `manuscript.md`, which stays",
        "regenerable from the pipeline's output.",
        "",
        "## Rules",
        "",
        "- **Every number you write is checked** against `numbers.tsv`, mechanically, on the",
        f"  next run. Anything not found there is listed in `{AUDIT_FILE}` and raised as a",
        "  review mark. Quote numbers from the evidence files; do not compute new ones and do",
        "  not round them into a different number.",
        "- **Write no citations.** Put `[CITE: the claim that needs a reference]` where one",
        "  belongs. A fabricated reference that survives to submission cannot be recovered",
        "  from, and the check for citation-shaped text exists because a writer cannot",
        "  reliably tell its own invention from its own memory.",
        "- **Do not edit `manuscript.md`.**",
        "- Mark your own uncertainty: write `[VERIFY: what to check]` wherever a claim needs",
        "  the author's judgement or the literature.",
        "",
        "## Sections",
        "",
    ]
    for heading, (purpose, evidence) in SECTIONS.items():
        state = "already drafted" if heading in written else "NOT WRITTEN"
        lines.append(f"### {heading} -- {state}")
        lines.append("")
        lines.append(purpose)
        lines.append("")
        lines.append("Evidence:")
        for relative in evidence:
            path = project_root / "output" / relative
            lines.append(f"- `output/{relative}`" + ("" if path.is_file() else "  (not on disk)"))
        lines.append("")

    target = out / BRIEF_FILE
    target.write_text("\n".join(lines), encoding="utf-8")
    return target
