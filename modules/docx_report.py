"""Bilingual (English + Persian) Word-document version of
modules.project_report's narrative report -- same real facts, laid out
with headings and tables, English section then a page break then a
Persian section (matching this project's own README.md/README.fa.md
convention: separate, fully-translated sections, not mixed paragraphs).

RTL handling mirrors the same documented low-level python-docx technique
(no high-level RTL API exists) used elsewhere on this machine for a
bilingual Word report -- a generic Word-RTL mechanism, not anything
organism- or project-specific.
"""

from __future__ import annotations

from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement

from modules.project_report import PhaseEntry, ProjectReportData

# Short Persian names for the same 13 webapp phases as
# modules.core.pipeline_phases.PHASE_SHORT_LABELS -- kept here (not
# there) since pipeline_phases.py is imported by the English-only
# webapp too, and this is the only place a Persian phase name is
# needed.
PERSIAN_PHASE_LABELS = {
    1: "حاشیه‌نویسی (Annotation)",
    2: "مقاومت آنتی‌بیوتیکی (AMR)",
    3: "ویرولانس",
    4: "سیستم‌های توکسین-آنتی‌توکسین",
    5: "CRISPR-Cas و سیستم‌های دفاعی",
    6: "عناصر متحرک ژنتیکی",
    7: "تایپینگ MLST",
    8: "فراخوانی واریانت (Variant Calling)",
    9: "فیلوژنومیک",
    10: "پلاسمید و انتقال افقی ژن (HGT)",
    11: "پان‌ژنومیک (Pangenomics)",
    12: "PFGE",
    13: "یکپارچه‌سازی (Integration)",
    14: "پیدایش و گسترش مقاومت",
    15: "GWAS آگاه از ساختار جمعیت",
    16: "مدل زبانی پروتئین (ESM-2)",
}


def _set_rtl(paragraph) -> None:
    p_pr = paragraph._p.get_or_add_pPr()
    bidi = OxmlElement("w:bidi")
    p_pr.append(bidi)
    for run in paragraph.runs:
        r_pr = run._element.get_or_add_rPr()
        rtl = OxmlElement("w:rtl")
        r_pr.append(rtl)


def _fa_heading(doc, text, level=1):
    p = doc.add_heading(text, level=level)
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    _set_rtl(p)
    return p


def _fa_paragraph(doc, text):
    p = doc.add_paragraph(text)
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    _set_rtl(p)
    return p


def _fa_cell(cell, text) -> None:
    cell.text = text
    for p in cell.paragraphs:
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        _set_rtl(p)


def _phase_status_en(phase: PhaseEntry) -> str:
    return "Done" if phase.done else "Not yet run"


def _phase_status_fa(phase: PhaseEntry) -> str:
    return "کامل" if phase.done else "هنوز اجرا نشده"


def write_docx_report(data: ProjectReportData, output_file: Path) -> None:
    output_file = Path(output_file)
    doc = Document()

    # -----------------------------------------------------------
    # English section
    # -----------------------------------------------------------
    doc.add_heading("Genomepipe Project Report", level=0)

    meta = doc.add_table(rows=0, cols=2)
    meta.style = "Light Grid Accent 1"
    for label, value in [("Project", data.project_name), ("Organism", data.organism or "-")]:
        row = meta.add_row().cells
        row[0].text = label
        row[1].text = str(value)
    doc.add_paragraph()

    doc.add_heading("1. Genome Acquisition", level=1)
    if data.download_counts:
        doc.add_paragraph("Real genomes downloaded per source:")
        for source, count in sorted(data.download_counts.items()):
            doc.add_paragraph(f"{source}: {count} genome(s)", style="List Bullet")
    else:
        doc.add_paragraph(
            "No structured per-database download record for this project (genomes were added "
            "via a local folder, or downloaded before this tracking existed)."
        )
    doc.add_paragraph(f"Total genome files discovered: {data.discovered_genome_count}")
    doc.add_paragraph(f"Real GCA/GCF duplicates removed: {data.duplicate_count}")
    doc.add_paragraph(f"Remaining unique genomes: {data.remaining_genome_count}")
    doc.add_paragraph(f"Genomes with a real collection date: {data.biosample_with_date}")
    doc.add_paragraph(f"Genomes with a real geographic location: {data.biosample_with_geo}")

    doc.add_heading("2. Pipeline Phases", level=1)
    phases_table = doc.add_table(rows=1, cols=3)
    phases_table.style = "Light Grid Accent 1"
    hdr = phases_table.rows[0].cells
    hdr[0].text = "Phase"
    hdr[1].text = "Status"
    hdr[2].text = "Real output files"
    for phase in data.phases:
        cells = phases_table.add_row().cells
        cells[0].text = f"{phase.phase_number}. {phase.label}"
        cells[1].text = _phase_status_en(phase)
        cells[2].text = "\n".join(
            f"{f.relative_path} ({f.row_count} row(s))" if f.row_count is not None else f.relative_path
            for f in phase.output_files
        ) or "-"

    doc.add_page_break()

    # -----------------------------------------------------------
    # Persian section (same real facts, translated)
    # -----------------------------------------------------------
    _fa_heading(doc, "گزارش پروژه‌ی جینوم‌پایپ", level=0)

    meta_fa = doc.add_table(rows=0, cols=2)
    meta_fa.style = "Light Grid Accent 1"
    for label, value in [("پروژه", data.project_name), ("ارگانیسم", data.organism or "-")]:
        row = meta_fa.add_row().cells
        _fa_cell(row[0], label)
        _fa_cell(row[1], str(value))
    doc.add_paragraph()

    _fa_heading(doc, "۱. جمع‌آوری ژنوم", level=1)
    if data.download_counts:
        _fa_paragraph(doc, "تعداد ژنوم دانلودشده‌ی واقعی به تفکیک هر منبع:")
        for source, count in sorted(data.download_counts.items()):
            _fa_paragraph(doc, f"{source}: {count} ژنوم")
    else:
        _fa_paragraph(
            doc,
            "برای این پروژه رکورد ساختاریافته‌ای از دانلود به‌تفکیک دیتابیس وجود ندارد "
            "(ژنوم‌ها از یک پوشه‌ی محلی اضافه شده‌اند، یا پیش از وجود این قابلیت دانلود شده‌اند).",
        )
    _fa_paragraph(doc, f"مجموع فایل‌های ژنوم کشف‌شده: {data.discovered_genome_count}")
    _fa_paragraph(doc, f"دوپلیکیت‌های واقعی GCA/GCF حذف‌شده: {data.duplicate_count}")
    _fa_paragraph(doc, f"ژنوم‌های یکتای باقی‌مانده: {data.remaining_genome_count}")
    _fa_paragraph(doc, f"ژنوم‌های دارای تاریخ جمع‌آوری واقعی: {data.biosample_with_date}")
    _fa_paragraph(doc, f"ژنوم‌های دارای موقعیت جغرافیایی واقعی: {data.biosample_with_geo}")

    _fa_heading(doc, "۲. فازهای پایپلاین", level=1)
    phases_table_fa = doc.add_table(rows=1, cols=3)
    phases_table_fa.style = "Light Grid Accent 1"
    hdr = phases_table_fa.rows[0].cells
    _fa_cell(hdr[0], "فاز")
    _fa_cell(hdr[1], "وضعیت")
    _fa_cell(hdr[2], "فایل‌های خروجی واقعی")
    for phase in data.phases:
        cells = phases_table_fa.add_row().cells
        fa_label = PERSIAN_PHASE_LABELS.get(phase.phase_number, phase.label)
        _fa_cell(cells[0], f"{phase.phase_number}. {fa_label}")
        _fa_cell(cells[1], _phase_status_fa(phase))
        _fa_cell(cells[2], "\n".join(
            f"{f.relative_path} ({f.row_count} ردیف)" if f.row_count is not None else f.relative_path
            for f in phase.output_files
        ) or "-")

    output_file.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(output_file))
