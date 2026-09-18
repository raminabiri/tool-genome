from pathlib import Path

from docx import Document

from modules.docx_report import write_docx_report
from modules.project_report import PhaseEntry, PhaseOutputFile, ProjectReportData


def _all_text(document) -> str:
    paragraphs = "\n".join(p.text for p in document.paragraphs)
    cells = "\n".join(
        cell.text for table in document.tables for row in table.rows for cell in row.cells
    )
    return paragraphs + "\n" + cells


def _sample_data() -> ProjectReportData:
    phases = tuple(
        PhaseEntry(
            phase_number=n,
            label=f"Phase{n}",
            done=(n == 1),
            output_files=(PhaseOutputFile("output/amr/amr_report.tsv", 5),) if n == 1 else (),
        )
        for n in range(1, 14)
    )
    return ProjectReportData(
        project_name="demo",
        organism="Test organism",
        discovered_genome_count=10,
        duplicate_count=2,
        remaining_genome_count=8,
        download_counts={"ncbi": 10},
        biosample_with_date=3,
        biosample_with_geo=4,
        phases=phases,
    )


def test_write_docx_report_creates_a_valid_bilingual_document(tmp_path: Path):
    output_file = tmp_path / "report.docx"
    write_docx_report(_sample_data(), output_file)

    assert output_file.is_file()
    document = Document(str(output_file))
    text = _all_text(document)

    # English section
    assert "Genomepipe Project Report" in text
    assert "Test organism" in text
    assert "Real GCA/GCF duplicates removed: 2" in text
    assert "ncbi" in text

    # Persian section (same real facts, translated)
    assert "گزارش پروژه‌ی جینوم‌پایپ" in text
    assert "دوپلیکیت‌های واقعی GCA/GCF حذف‌شده: 2" in text
    assert "حاشیه‌نویسی" in text  # Persian phase-1 label


def test_write_docx_report_marks_rtl_on_persian_paragraphs(tmp_path: Path):
    output_file = tmp_path / "report.docx"
    write_docx_report(_sample_data(), output_file)

    document = Document(str(output_file))
    fa_paragraph = next(p for p in document.paragraphs if "گزارش پروژه‌ی جینوم‌پایپ" in p.text)
    xml = fa_paragraph._p.xml
    assert "w:bidi" in xml
