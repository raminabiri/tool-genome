"""The review packet must be buildable without a model, must refuse to let a
stale reading look current, and must never let a finding edit the paper."""

from __future__ import annotations

from pathlib import Path

from modules.manuscript.review_packet import (
    EVIDENCE,
    FINDINGS_FILE,
    FINGERPRINT_FILE,
    PACKET_DIR,
    QUESTIONS,
    build_packet,
    fingerprint,
    read_findings,
)


def _project(tmp_path: Path, text: str = "# Draft\n\nA claim.\n") -> Path:
    manuscript = tmp_path / "output" / "manuscript" / "manuscript.md"
    manuscript.parent.mkdir(parents=True, exist_ok=True)
    manuscript.write_text(text, encoding="utf-8")
    return tmp_path


def _findings(root: Path, rows: list[list[str]]) -> Path:
    packet = root / "output" / "manuscript" / PACKET_DIR
    packet.mkdir(parents=True, exist_ok=True)
    path = packet / FINDINGS_FILE
    header = "section\tseverity\tclaim\twhat_to_check\tsource\tquote"
    path.write_text("\n".join([header] + ["\t".join(r) for r in rows]) + "\n", encoding="utf-8")
    return path


def test_no_manuscript_means_no_packet(tmp_path: Path):
    assert build_packet(tmp_path) is None


def test_packet_is_built_from_files_alone(tmp_path: Path):
    """No network, no key, no model: the pipeline must produce this on a
    machine that has none of them."""
    root = _project(tmp_path)
    summary = build_packet(root)
    packet = root / "output" / "manuscript" / PACKET_DIR
    assert (packet / "README.md").is_file()
    assert (packet / "questions.md").is_file()
    assert (packet / "manuscript.md").read_text(encoding="utf-8") == "# Draft\n\nA claim.\n"
    assert (packet / FINGERPRINT_FILE).read_text(encoding="utf-8").strip() == summary.fingerprint
    assert summary.evidence_files == 0
    assert set(summary.missing) == set(EVIDENCE)


def test_readme_forbids_the_three_dangerous_things(tmp_path: Path):
    root = _project(tmp_path)
    build_packet(root)
    readme = (root / "output" / "manuscript" / PACKET_DIR / "README.md").read_text(encoding="utf-8")
    assert "Do not edit `manuscript.md`" in readme
    assert "Do not write citations" in readme
    assert "Do not change a number" in readme
    assert "fabricate" in readme


def test_questions_are_all_present(tmp_path: Path):
    root = _project(tmp_path)
    build_packet(root)
    text = (root / "output" / "manuscript" / PACKET_DIR / "questions.md").read_text(encoding="utf-8")
    for heading, _body in QUESTIONS:
        assert heading in text


def test_large_evidence_tables_are_cut_and_say_so(tmp_path: Path):
    root = _project(tmp_path)
    table = root / "output" / "resistance_trends" / "trends.tsv"
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("a\tb\n" + "\n".join(f"{i}\t{i}" for i in range(5000)) + "\n",
                     encoding="utf-8")
    summary = build_packet(root, max_rows=10)
    assert "resistance_trends/trends.tsv" in summary.truncated
    copied = (root / "output" / "manuscript" / PACKET_DIR / "evidence"
              / "resistance_trends" / "trends.tsv").read_text(encoding="utf-8")
    assert copied.count("\n") <= 13
    assert "truncated" in copied


def test_findings_come_back_as_data_with_their_severity_clamped(tmp_path: Path):
    root = _project(tmp_path)
    build_packet(root)
    _findings(root, [
        ["Results", "3", "Overclaims causation", "Reword it.", "out/x.tsv", "X causes Y"],
        ["Results", "99", "Severity out of range", "Clamp it.", "", ""],
        ["Results", "not a number", "Severity unparseable", "Default it.", "", ""],
    ])
    findings, _note = read_findings(root)
    assert [f.severity for f in findings] == [3, 3, 2]
    assert findings[0].quote == "X causes Y"


def test_the_example_row_and_comments_are_ignored(tmp_path: Path):
    root = _project(tmp_path)
    build_packet(root)
    _findings(root, [
        ["Results", "2", "EXAMPLE ROW -- delete it. Something.", "x", "", ""],
        ["# a comment", "2", "ignored", "x", "", ""],
        ["Results", "2", "", "no claim", "", ""],
        ["Results", "2", "A real finding", "Do something.", "", ""],
    ])
    findings, _note = read_findings(root)
    assert [f.claim for f in findings] == ["A real finding"]


def test_a_finding_against_a_changed_draft_is_flagged_stale(tmp_path: Path):
    """The whole safeguard: a reading of yesterday's draft must not look like
    a reading of today's."""
    root = _project(tmp_path)
    build_packet(root)
    _findings(root, [["Results", "2", "Something", "Check it.", "", "a sentence"]])

    fresh, note = read_findings(root)
    assert fresh[0].stale is False and note == ""

    (root / "output" / "manuscript" / "manuscript.md").write_text(
        "# Draft\n\nA different claim.\n", encoding="utf-8")
    stale, note = read_findings(root)
    assert stale[0].stale is True
    assert "earlier draft" in note


def test_a_packet_with_open_findings_is_not_rebuilt(tmp_path: Path):
    """Rebuilding would refresh the fingerprint and make a stale finding look
    current, which is the one thing the fingerprint exists to prevent."""
    root = _project(tmp_path)
    first = build_packet(root)
    _findings(root, [["Results", "2", "Something", "Check it.", "", ""]])
    (root / "output" / "manuscript" / "manuscript.md").write_text(
        "# Draft\n\nChanged.\n", encoding="utf-8")

    held = build_packet(root)
    assert held.fingerprint == first.fingerprint
    assert held.missing and held.missing[0].startswith("packet held")
    assert (root / "output" / "manuscript" / PACKET_DIR / "manuscript.md"
            ).read_text(encoding="utf-8") == "# Draft\n\nA claim.\n"

    forced = build_packet(root, force=True)
    assert forced.fingerprint != first.fingerprint


def test_fingerprint_changes_with_the_draft(tmp_path: Path):
    path = tmp_path / "m.md"
    path.write_text("one", encoding="utf-8")
    first = fingerprint(path)
    path.write_text("two", encoding="utf-8")
    assert fingerprint(path) != first
    assert fingerprint(tmp_path / "missing.md") == ""


def test_no_findings_file_returns_nothing(tmp_path: Path):
    root = _project(tmp_path)
    build_packet(root)
    assert read_findings(root) == ([], "")


def test_the_missing_evidence_section_renders_as_markdown(tmp_path: Path):
    """It was emitting literal backslash-n: a reviewer would have seen one
    unreadable line instead of the list of files the packet cannot cover."""
    root = _project(tmp_path)
    build_packet(root)
    readme = (root / "output" / "manuscript" / PACKET_DIR / "README.md").read_text(encoding="utf-8")
    assert "\\n" not in readme
    assert "\n## Evidence not available\n" in readme
    assert "\n- `epidemiology/temporal_signal.tsv`" in readme


def test_no_missing_section_when_every_evidence_file_is_present(tmp_path: Path, monkeypatch):
    import modules.manuscript.review_packet as packet_module

    root = _project(tmp_path)
    table = root / "output" / "qc" / "qc_criteria.tsv"
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("criterion\tvalue\nx\ty\n", encoding="utf-8")
    monkeypatch.setattr(packet_module, "EVIDENCE", ("qc/qc_criteria.tsv",))
    summary = build_packet(root)
    assert summary.missing == ()
    readme = (root / "output" / "manuscript" / PACKET_DIR / "README.md").read_text(encoding="utf-8")
    assert "Evidence not available" not in readme
