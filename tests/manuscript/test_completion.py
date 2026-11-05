"""Drafted prose is audited by machine, because the two failures that matter
are the two a careful reader cannot be relied on to catch."""

from __future__ import annotations

from pathlib import Path

from modules.manuscript.completion import (
    AUDIT_FILE,
    COMPLETION_FILE,
    SECTIONS,
    audit_completion,
    completion_brief,
    known_numbers,
    write_audit,
)


def _project(tmp_path: Path, numbers: list[tuple[str, str]] | None = None) -> Path:
    out = tmp_path / "output" / "manuscript"
    out.mkdir(parents=True, exist_ok=True)
    (out / "manuscript.md").write_text("# Draft\n", encoding="utf-8")
    rows = numbers if numbers is not None else [("trend_or_MACROLIDE", "1.126")]
    (out / "numbers.tsv").write_text(
        "key\tvalue\tsource\n" + "\n".join(f"{k}\t{v}\tout/x.tsv" for k, v in rows) + "\n",
        encoding="utf-8")
    return tmp_path


def _write(root: Path, text: str) -> None:
    (root / "output" / "manuscript" / COMPLETION_FILE).write_text(text, encoding="utf-8")


def test_no_completion_file_audits_to_nothing(tmp_path: Path):
    assert audit_completion(_project(tmp_path)) is None


def test_a_number_the_pipeline_produced_passes(tmp_path: Path):
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nResistance rose at 1.126 per year.\n")
    audit = audit_completion(root)
    assert audit.unverified_numbers == ()
    assert audit.clean


def test_an_invented_number_is_caught(tmp_path: Path):
    """The failure this exists for: 37.4% looks exactly like the real numbers
    beside it, and no amount of careful reading finds it reliably."""
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nEarlier work put it at 37.4% across Europe.\n")
    audit = audit_completion(root)
    assert [r.detail for r in audit.unverified_numbers] == ["37.4"]
    assert not audit.clean


def test_a_number_written_to_fewer_decimals_still_passes(tmp_path: Path):
    root = _project(tmp_path, [("x", "0.302561")])
    _write(root, "## Discussion\n\nThe silhouette was 0.30.\n")
    assert audit_completion(root).unverified_numbers == ()


def test_thousands_separators_match_the_bare_value(tmp_path: Path):
    root = _project(tmp_path, [("median_n50", "123360")])
    _write(root, "## Discussion\n\nMedian N50 was 123,360 bp.\n")
    assert audit_completion(root).unverified_numbers == ()


def test_years_and_small_counts_are_not_flagged(tmp_path: Path):
    """Flagging 'one of the four lineages' would bury the real findings."""
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nBetween 1983 and 2025, one of 4 lineages dominated.\n")
    assert audit_completion(root).unverified_numbers == ()


def test_an_author_year_citation_in_brackets_is_caught(tmp_path: Path):
    """It was slipping through: a word boundary cannot exist between a space
    and an opening bracket, so the pattern never matched '(2019)'."""
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nAs Smith and Jones (2019) showed, it tracks consumption.\n")
    assert audit_completion(root).citations


def test_every_citation_shape_is_caught(tmp_path: Path):
    root = _project(tmp_path)
    for text in ("doi:10.1038/s41467", "https://doi.org/10.1038/x", "PMID: 12345678",
                 "Thorell et al. reported", "as shown previously [12]", "Smith 2019 found"):
        _write(root, f"## Discussion\n\n{text}\n")
        assert audit_completion(root).citations, text


def test_both_a_doi_and_an_author_year_on_one_line_are_both_reported(tmp_path: Path):
    """Reporting only the first match hides the second."""
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nAs Smith and Jones (2019) showed (doi:10.1/x).\n")
    assert len(audit_completion(root).citations) == 2


def test_placeholders_are_not_citations(tmp_path: Path):
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nIt rises [CITE: published rate for this species].\n")
    audit = audit_completion(root)
    assert audit.citations == ()
    assert audit.placeholders == 1


def test_missing_sections_are_named(tmp_path: Path):
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nSomething.\n")
    audit = audit_completion(root)
    assert "Discussion" not in audit.missing_sections
    assert set(audit.missing_sections) == set(SECTIONS) - {"Discussion"}


def test_quoted_evidence_lines_are_skipped(tmp_path: Path):
    """A quoted line is evidence being shown, not a claim being made."""
    root = _project(tmp_path)
    _write(root, "## Discussion\n\n> quoted evidence with 99.99 in it\n")
    assert audit_completion(root).unverified_numbers == ()


def test_the_brief_names_every_section_and_the_rules(tmp_path: Path):
    root = _project(tmp_path)
    path = completion_brief(root)
    text = path.read_text(encoding="utf-8")
    for heading in SECTIONS:
        assert heading in text
    assert "Write no citations" in text
    assert "checked" in text
    assert "Do not edit `manuscript.md`" in text


def test_the_brief_marks_what_is_already_drafted(tmp_path: Path):
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nSomething.\n")
    text = completion_brief(root).read_text(encoding="utf-8")
    assert "Discussion -- already drafted" in text
    assert "Framing and novelty -- NOT WRITTEN" in text


def test_audit_file_round_trips(tmp_path: Path):
    root = _project(tmp_path)
    _write(root, "## Discussion\n\nIt was 37.4% (doi:10.1/x).\n")
    audit = audit_completion(root)
    out = tmp_path / AUDIT_FILE
    write_audit(audit, out)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["kind", "section", "detail", "excerpt"]
    assert len(lines) == 1 + len(audit.unverified_numbers) + len(audit.citations)


def test_known_numbers_ignores_blank_values(tmp_path: Path):
    root = _project(tmp_path, [("a", "1.5"), ("b", "")])
    assert "" not in known_numbers(root)
    assert "1.5" in known_numbers(root)
