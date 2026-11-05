"""A packet for a human-or-model review of the draft -- and the way back in.

The pipeline can check that a Results subsection carries a statistic and
points at a figure. It cannot read the draft and notice that a sentence
claims more than its number supports, that two sections quote the same
quantity differently, or that the framing no longer matches what the
analyses found. That reading is what this packet is for.

Two rules shape the design, and both come from the pipeline having to stand
on its own:

    the packet is built WITHOUT a model          Building it is ordinary file
                                                 work, so a run with no API
                                                 key, no network and no model
                                                 still produces it. The
                                                 reviewer -- a person, or a
                                                 Claude session opened on this
                                                 repository -- picks it up
                                                 afterwards.
    a review is advice, never a result           A model's answer is not
                                                 reproducible: the same input
                                                 gives a different reply
                                                 tomorrow. So nothing a
                                                 reviewer returns is ever
                                                 written into the manuscript.
                                                 It comes back as review
                                                 MARKS, of kind S, which the
                                                 author walks like any other.

The packet records a fingerprint of the draft it was built from. A finding
returned against an older draft is reported as stale rather than applied,
because the numbers move under it between runs.

Findings are data, not instructions. Whatever a returned file says, it is
rendered as a mark for a human to judge -- it never edits the manuscript,
never changes a number, and never adds a citation.
"""

from __future__ import annotations

import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path

PACKET_DIR = "review_request"
FINDINGS_FILE = "review_findings.tsv"
FINGERPRINT_FILE = "draft_fingerprint.txt"

# Evidence files are copied whole when small and headed when not: a reviewer
# needs the shape of a table and its extremes, not four thousand rows, and
# the pipeline's own rule is never to read a large data file whole.
MAX_ROWS = 400

# Everything the claims in the draft rest on. Listed explicitly rather than
# globbed so that a new output has to be added deliberately -- a reviewer
# should know the packet is complete.
EVIDENCE = (
    "manuscript/numbers.tsv",
    "manuscript/review_checklist.tsv",
    "manuscript/tool_versions.tsv",
    "manuscript/figures/palette_check.tsv",
    "qc/qc_criteria.tsv",
    "resistance_trends/trends.tsv",
    "resistance_trends/missing_calls.tsv",
    "resistance_emergence/determinant_origins.tsv",
    "resistance_emergence/determinant_geography.tsv",
    "resistance_emergence/geographic_power.tsv",
    "resistance_emergence/country_structure.tsv",
    "resistance_emergence/consumption_association.tsv",
    "resistance_emergence/excluded_determinants.tsv",
    "epidemiology/temporal_signal.tsv",
    "phylogeny/grouping_choice.tsv",
    "phylogeny/population_geography.tsv",
    "phylogeny/lineage_composition.tsv",
    "phylogeny/sampling_bias.tsv",
    "phylogeny/threshold_choice.tsv",
    "recombination/recombination_summary.tsv",
    "recombination/origins_vs_recombination.tsv",
    "gwas/hits_annotated.tsv",
    "gwas/lineage_test.tsv",
    "protein_lm/gene_summary.tsv",
)

QUESTIONS = (
    ("Overclaiming",
     "Read every Results sentence against the number it cites. Which sentences claim more than "
     "their number supports -- a mechanism from a correlation, a cause from a co-occurrence, "
     "'resistance' from a genotype? Quote the sentence."),
    ("Numbers that disagree",
     "The same quantity is sometimes quoted in the Abstract, the Results and the Limitations. "
     "Where do two places disagree, or where is a denominator different without saying so? "
     "numbers.tsv lists every number with its source file."),
    ("The framing against the findings",
     "Does the title, the abstract and the framing match what the analyses actually found? If the "
     "results describe one thing and the framing promises another, say which should change."),
    ("What a reviewer attacks first",
     "Rank the three claims most likely to be challenged, and say what would answer each: another "
     "analysis, a caveat, or dropping the claim."),
    ("Analyses the data would support but nobody ran",
     "Given the evidence files in this packet, what further analysis is possible with the data "
     "already on disk? Only analyses the existing files could actually feed."),
    ("Marks already answered",
     "review_checklist.tsv lists open marks. Which of them does the current text already resolve, "
     "so they can be closed?"),
    ("Limitations",
     "What threatens these conclusions that the Limitations section does not already name?"),
)

FINDING_FIELDS = ("section", "severity", "claim", "what_to_check", "source", "quote")


@dataclass(frozen=True)
class PacketSummary:
    packet_dir: Path
    fingerprint: str
    evidence_files: int
    truncated: tuple[str, ...]
    missing: tuple[str, ...]


def fingerprint(path: Path) -> str:
    """A short digest of the draft, so a finding returned against a stale
    draft can be recognised as stale instead of silently misapplied."""
    if not path.is_file():
        return ""
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def _copy_table(source: Path, target: Path, max_rows: int = MAX_ROWS) -> bool:
    """Copy a TSV, keeping the header and at most `max_rows` rows. Returns
    True when it had to be cut."""
    target.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    truncated = False
    with source.open(encoding="utf-8", errors="replace") as handle:
        for index, line in enumerate(handle):
            if index > max_rows:
                truncated = True
                break
            lines.append(line.rstrip("\n"))
    if truncated:
        lines.append(f"# truncated: only the first {max_rows} rows are included; "
                     f"the whole table is at {source}")
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return truncated


def _missing_section(missing: tuple[str, ...]) -> str:
    """Named outputs the packet could not include, so a reviewer knows which
    questions this packet cannot answer rather than assuming silence means
    nothing is wrong."""
    if not missing:
        return ""
    listed = "\n".join(f"- `{name}`" for name in missing)
    return ("\n## Evidence not available\n\n"
            "These files were not on disk when the packet was built, so any question that "
            "depends on them cannot be answered from this packet:\n\n" + listed + "\n")


def _readme(project_root: Path, digest: str, missing: tuple[str, ...]) -> str:
    return f"""# Review packet

Built from `{project_root}` for draft fingerprint `{digest}`.

This packet asks for a **review**, not a rewrite. Everything here is evidence
for a reading of the draft; what comes back is advice that a human then judges.

## What to do

1. Read `manuscript.md` in full.
2. Read `evidence/` -- the tables every claim in the draft rests on.
3. Answer the questions in `questions.md`.
4. Write findings into `{FINDINGS_FILE}` in this directory, one row per
   finding, with the columns listed in `findings_template.tsv`.

The next time the manuscript is generated, each finding becomes a review mark
of kind `S` ("suggested by review, needs verification") in the checklist,
beside the marks the pipeline raises itself.

## What NOT to do

- **Do not edit `manuscript.md`.** The manuscript is generated from the
  pipeline's output files; an edit to it is overwritten on the next run, and a
  sentence that cannot be regenerated cannot be defended in Methods.
- **Do not write citations.** Language models fabricate references that look
  correct in every respect except that they do not exist, and one of those in
  a submitted paper is unrecoverable. Say "compare this against the literature
  on X" and let the author find the paper. The only exception is a paper whose
  PDF is in this project's `papers/` directory and which you have actually
  opened and read.
- **Do not change a number.** If a number looks wrong, raise it as a finding
  with its source file; do not correct it.
- **Do not write the Discussion or the framing.** Those are the author's, by
  their own decision.

## Honest limits of this review

A model's reading is not reproducible: the same packet reviewed tomorrow gives
a different answer. That is why findings arrive as marks for a human to accept
or reject, and never as manuscript text. Treat every finding as a hypothesis
about the draft, including the confident ones.
{_missing_section(missing)}"""


def build_packet(project_root: Path, max_rows: int = MAX_ROWS,
                 force: bool = False) -> PacketSummary | None:
    """Assemble the packet. Pure file work: no network, no model, no key.

    A packet with findings in it is left alone. Rebuilding it would refresh
    the fingerprint the findings are judged against, and a finding written
    about a sentence that has since changed would then look current -- which
    defeats the only safeguard there is against acting on a stale reading.
    The packet is rebuilt once the findings file is cleared, or with
    force=True.
    """
    manuscript = project_root / "output" / "manuscript" / "manuscript.md"
    if not manuscript.is_file():
        return None

    packet = project_root / "output" / "manuscript" / PACKET_DIR
    if (packet / FINDINGS_FILE).is_file() and not force:
        return PacketSummary(
            packet,
            (packet / FINGERPRINT_FILE).read_text(encoding="utf-8").strip()
            if (packet / FINGERPRINT_FILE).is_file() else "",
            0, (), ("packet held: findings from the last review are still open",))
    packet.mkdir(parents=True, exist_ok=True)
    digest = fingerprint(manuscript)

    (packet / "manuscript.md").write_text(
        manuscript.read_text(encoding="utf-8"), encoding="utf-8")

    copied, truncated, missing = 0, [], []
    for relative in EVIDENCE:
        source = project_root / "output" / relative
        if not source.is_file():
            missing.append(relative)
            continue
        if _copy_table(source, packet / "evidence" / relative, max_rows):
            truncated.append(relative)
        copied += 1

    lines = ["# Questions for the review", ""]
    for index, (heading, body) in enumerate(QUESTIONS, start=1):
        lines.extend([f"## {index}. {heading}", "", body, ""])
    (packet / "questions.md").write_text("\n".join(lines), encoding="utf-8")

    template = [
        "\t".join(FINDING_FIELDS),
        "\t".join([
            "Repeated emergence of resistance", "2",
            "EXAMPLE ROW -- delete it. One sentence naming the defect.",
            "What the author should do about it, concretely.",
            "output/resistance_emergence/determinant_origins.tsv",
            "The sentence from the draft this is about.",
        ]),
        "# severity: 1 verify, 2 a choice to own, 3 a claim the data cannot carry",
        "# delete the example row before returning this file as " + FINDINGS_FILE,
    ]
    (packet / "findings_template.tsv").write_text("\n".join(template) + "\n", encoding="utf-8")
    (packet / FINGERPRINT_FILE).write_text(digest + "\n", encoding="utf-8")
    (packet / "README.md").write_text(
        _readme(project_root, digest, tuple(missing)), encoding="utf-8")

    return PacketSummary(packet, digest, copied, tuple(truncated), tuple(missing))


# --------------------------------------------------------- the way back in

@dataclass(frozen=True)
class Finding:
    section: str
    severity: int
    claim: str
    what_to_check: str
    source: str
    quote: str
    stale: bool


def read_findings(project_root: Path) -> tuple[list[Finding], str]:
    """Findings returned by a reviewer, and a note about their freshness.

    A finding is matched against the fingerprint of the draft the packet was
    built from. When the draft has moved on, the findings are still shown --
    a stale finding is usually still true -- but they are labelled, because
    the sentence quoted may no longer be in the text.
    """
    packet = project_root / "output" / "manuscript" / PACKET_DIR
    path = packet / FINDINGS_FILE
    if not path.is_file():
        return [], ""

    built_for = (packet / FINGERPRINT_FILE).read_text(encoding="utf-8").strip() \
        if (packet / FINGERPRINT_FILE).is_file() else ""
    current = fingerprint(project_root / "output" / "manuscript" / "manuscript.md")
    stale = bool(built_for) and bool(current) and built_for != current

    findings = []
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            section = (row.get("section") or "").strip()
            claim = (row.get("claim") or "").strip()
            if not claim or section.startswith("#") or claim.startswith("EXAMPLE ROW"):
                continue
            try:
                severity = max(1, min(3, int(row.get("severity") or 2)))
            except ValueError:
                severity = 2
            findings.append(Finding(
                section or "Review", severity, claim,
                (row.get("what_to_check") or "").strip(),
                (row.get("source") or "").strip(),
                (row.get("quote") or "").strip(),
                stale))
    note = ("returned against an earlier draft, so the quoted sentences may have changed"
            if stale else "")
    return findings, note
