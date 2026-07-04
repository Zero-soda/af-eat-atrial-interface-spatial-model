#!/usr/bin/env python3
"""Build Word manuscript artifacts for the AF spatial model project."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_BREAK, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_MD = ROOT / "manuscript" / "manuscript.md"
MANUSCRIPT_DOCX = ROOT / "manuscript" / "manuscript.docx"
FIGURE_LEGENDS_DOCX = ROOT / "manuscript" / "figure_legends.docx"

FIGURES = {
    1: ROOT / "figures" / "Figure_1_af_spatial_model_workflow.png",
    2: ROOT / "figures" / "Figure_2_gse261363_roi_niche_map.png",
    3: ROOT / "figures" / "Figure_3_af_score_heatmap.png",
    4: ROOT / "figures" / "Figure_4_border_enrichment_effects.png",
    5: ROOT / "figures" / "Figure_5_af_model_robustness.png",
    6: ROOT / "figures" / "Figure_6_gse263154_citeseq_immune_validation.png",
    7: ROOT / "figures" / "Figure_7_gse238242_cell_state_refinement.png",
    8: ROOT / "figures" / "Figure_8_refined_cell_state_projection_to_spatial_rois.png",
}

SUPPLEMENTARY_FIGURES = {
    "Supplementary Figure 1": ROOT / "figures" / "Supplementary_Figure_1_commsbio_control_analysis.png",
}


def set_run_font(run, size: int | None = None, bold: bool | None = None) -> None:
    run.font.name = "Arial"
    run._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
    run._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    run.font.color.rgb = RGBColor(0, 0, 0)


def configure_document(doc: Document) -> None:
    section = doc.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.top_margin = Inches(1)
    section.right_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    section.header_distance = Inches(0.492)
    section.footer_distance = Inches(0.492)

    normal = doc.styles["Normal"]
    normal.font.name = "Arial"
    normal._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
    normal._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    normal.font.size = Pt(11)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.space_before = Pt(0)
    normal.paragraph_format.space_after = Pt(8)
    normal.paragraph_format.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    normal.paragraph_format.line_spacing = 1.15

    heading_tokens = {
        "Heading 1": (20, 20, 6),
        "Heading 2": (16, 18, 6),
        "Heading 3": (14, 16, 4),
    }
    for style_name, (size, before, after) in heading_tokens.items():
        style = doc.styles[style_name]
        style.font.name = "Arial"
        style._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
        style._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
        style.font.size = Pt(size)
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.font.bold = False
        style.paragraph_format.space_before = Pt(before)
        style.paragraph_format.space_after = Pt(after)
        style.paragraph_format.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
        style.paragraph_format.line_spacing = 1.15


def add_bold_markup(paragraph, text: str, size: int | None = None) -> None:
    parts = re.split(r"(\*\*[^*]+\*\*)", text)
    for part in parts:
        if not part:
            continue
        is_bold = part.startswith("**") and part.endswith("**")
        content = part[2:-2] if is_bold else part
        run = paragraph.add_run(content)
        set_run_font(run, size=size, bold=is_bold)


def add_title(doc: Document, title: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    p.paragraph_format.line_spacing = 1.15
    run = p.add_run(title)
    set_run_font(run, size=26, bold=False)


def add_reference_paragraph(doc: Document, line: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.25)
    p.paragraph_format.first_line_indent = Inches(-0.25)
    add_bold_markup(p, line)


def add_markdown_body(doc: Document, text: str, include_figures: bool) -> None:
    lines = text.splitlines()
    title_added = False

    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("# "):
            if not title_added:
                add_title(doc, line[2:].strip())
                title_added = True
            continue
        if line == "## References":
            doc.add_page_break()
            doc.add_heading("References", level=1)
            continue
        if line == "## Figure legends":
            doc.add_page_break()
            doc.add_heading("Figure legends", level=1)
            continue
        if line.startswith("## "):
            doc.add_heading(line[3:].strip(), level=1)
            continue
        if line.startswith("### "):
            doc.add_heading(line[4:].strip(), level=2)
            continue
        if re.match(r"^\d+\. ", line):
            add_reference_paragraph(doc, line)
            continue

        p = doc.add_paragraph()
        add_bold_markup(p, line)

    if include_figures:
        add_embedded_figures(doc)


def add_embedded_figures(doc: Document) -> None:
    doc.add_page_break()
    doc.add_heading("Figures for review copy", level=1)
    for fig_no, fig_path in FIGURES.items():
        if not fig_path.exists():
            p = doc.add_paragraph()
            add_bold_markup(p, f"Figure {fig_no}. Missing source file: {fig_path.name}")
            continue
        p = doc.add_paragraph()
        add_bold_markup(p, f"**Figure {fig_no}.**")
        p.paragraph_format.space_before = Pt(10)
        doc.add_picture(str(fig_path), width=Inches(6.5))
        if fig_no != max(FIGURES):
            doc.paragraphs[-1].runs[-1].add_break(WD_BREAK.PAGE)
    doc.add_page_break()
    doc.add_heading("Supplementary figures for review copy", level=1)
    for label, fig_path in SUPPLEMENTARY_FIGURES.items():
        if not fig_path.exists():
            p = doc.add_paragraph()
            add_bold_markup(p, f"{label}. Missing source file: {fig_path.name}")
            continue
        p = doc.add_paragraph()
        add_bold_markup(p, f"**{label}.**")
        p.paragraph_format.space_before = Pt(10)
        doc.add_picture(str(fig_path), width=Inches(6.5))


def extract_figure_legends(text: str) -> str:
    marker = "## Figure legends"
    if marker not in text:
        raise ValueError("Figure legends section not found")
    return "# Figure legends\n\n" + text.split(marker, 1)[1].strip() + "\n"


def audit_docx(path: Path) -> None:
    doc = Document(path)
    sections = doc.sections
    first = sections[0]
    assert int(round(first.top_margin.inches * 1000)) == 1000
    assert int(round(first.left_margin.inches * 1000)) == 1000
    if "manuscript.docx" in path.name:
        assert len(doc.paragraphs) > 20
        assert any("References" == p.text for p in doc.paragraphs)
        assert any("Figure legends" == p.text for p in doc.paragraphs)
        assert len(doc.inline_shapes) == len(FIGURES) + len(SUPPLEMENTARY_FIGURES)
    else:
        assert len(doc.paragraphs) >= len(FIGURES) + 1


def build() -> None:
    text = MANUSCRIPT_MD.read_text(encoding="utf-8")
    MANUSCRIPT_DOCX.parent.mkdir(parents=True, exist_ok=True)

    doc = Document()
    configure_document(doc)
    add_markdown_body(doc, text, include_figures=True)
    doc.save(MANUSCRIPT_DOCX)
    audit_docx(MANUSCRIPT_DOCX)

    legends_doc = Document()
    configure_document(legends_doc)
    add_markdown_body(legends_doc, extract_figure_legends(text), include_figures=False)
    legends_doc.save(FIGURE_LEGENDS_DOCX)
    audit_docx(FIGURE_LEGENDS_DOCX)

    print(f"Wrote {MANUSCRIPT_DOCX}")
    print(f"Wrote {FIGURE_LEGENDS_DOCX}")


if __name__ == "__main__":
    build()
