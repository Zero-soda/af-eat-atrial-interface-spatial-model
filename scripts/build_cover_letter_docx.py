#!/usr/bin/env python3
"""Build Communications Biology cover letter DOCX."""

from __future__ import annotations

from pathlib import Path

from docx import Document
from docx.enum.text import WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "submission" / "cover_letter_commsbio.md"
OUTPUT = ROOT / "submission" / "cover_letter_commsbio.docx"


def set_font(run, size=11, bold=False):
    run.font.name = "Arial"
    run._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
    run._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    run.font.size = Pt(size)
    run.font.color.rgb = RGBColor(0, 0, 0)
    run.bold = bold


def configure(doc: Document) -> None:
    section = doc.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.top_margin = Inches(1)
    section.right_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    normal = doc.styles["Normal"]
    normal.font.name = "Arial"
    normal._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
    normal._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    normal.font.size = Pt(11)
    normal.paragraph_format.space_before = Pt(0)
    normal.paragraph_format.space_after = Pt(8)
    normal.paragraph_format.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    normal.paragraph_format.line_spacing = 1.15


def add_marked_paragraph(doc: Document, line: str) -> None:
    p = doc.add_paragraph()
    if line.startswith("Please consider"):
        p.paragraph_format.space_before = Pt(10)
    parts = line.split('"')
    for i, part in enumerate(parts):
        if i % 2 == 0:
            run = p.add_run(part)
            set_font(run)
        else:
            run = p.add_run(f'"{part}"')
            set_font(run, bold=True)


def main() -> None:
    text = SOURCE.read_text(encoding="utf-8")
    doc = Document()
    configure(doc)
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            doc.add_paragraph()
            continue
        add_marked_paragraph(doc, line)
    doc.save(OUTPUT)
    check = Document(OUTPUT)
    assert len(check.paragraphs) > 10
    print(OUTPUT)


if __name__ == "__main__":
    main()
