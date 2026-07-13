#!/usr/bin/env python3
"""Build Word manuscript artifacts for the AF spatial model project."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_MD = ROOT / "manuscript" / "manuscript.md"
MANUSCRIPT_DOCX = ROOT / "manuscript" / "manuscript.docx"
FIGURE_LEGENDS_DOCX = ROOT / "manuscript" / "figure_legends.docx"
SUPPLEMENTARY_INFO_DOCX = ROOT / "manuscript" / "Supplementary_Information.docx"

FIGURES = {
    1: ROOT / "figures" / "Figure_1_cross_atlas_architecture.png",
    2: ROOT / "figures" / "Figure_2_hca_spatial_validation.png",
    3: ROOT / "figures" / "Figure_3_gse218539_spatial_validation.png",
    4: ROOT / "figures" / "Figure_4_frozen_gse261363_application.png",
    5: ROOT / "figures" / "Figure_5_frozen_robustness.png",
    6: ROOT / "figures" / "Figure_6_frozen_external_validation.png",
}

SUPPLEMENTARY_FIGURES = {
    "Supplementary Figure 1": ROOT / "figures" / "Supplementary_Figure_1_all_sections.png",
    "Supplementary Figure 2": ROOT / "figures" / "Supplementary_Figure_2_module_derivation_coverage.png",
    "Supplementary Figure 3": ROOT / "figures" / "Supplementary_Figure_3_citeseq_immune_context.png",
    "Supplementary Figure 4": ROOT / "figures" / "Supplementary_Figure_4_frozen_sensitivity.png",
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
    source_text = text
    if include_figures and "## Figure legends" in text:
        text = text.split("## Figure legends", 1)[0]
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
        add_embedded_figures(doc, extract_main_figure_legends(source_text))


def add_figure_image(doc: Document, fig_path: Path, max_width: float = 6.5) -> None:
    with Image.open(fig_path) as image:
        aspect = image.width / image.height
    width = max_width
    height = width / aspect
    if height > 5.25:
        doc.add_picture(str(fig_path), height=Inches(5.25))
    else:
        doc.add_picture(str(fig_path), width=Inches(width))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER


def add_embedded_figures(doc: Document, legends: dict[int, str]) -> None:
    doc.add_page_break()
    doc.add_heading("Figures for review copy", level=1)
    for fig_no, fig_path in FIGURES.items():
        if fig_no != min(FIGURES):
            doc.add_page_break()
        if not fig_path.exists():
            p = doc.add_paragraph()
            add_bold_markup(p, f"Figure {fig_no}. Missing source file: {fig_path.name}")
            continue
        add_figure_image(doc, fig_path)
        caption = doc.add_paragraph()
        caption.paragraph_format.space_before = Pt(6)
        caption.paragraph_format.space_after = Pt(0)
        add_bold_markup(caption, legends[fig_no], size=9)


def extract_figure_legends(text: str) -> str:
    marker = "## Figure legends"
    if marker not in text:
        raise ValueError("Figure legends section not found")
    return "# Figure legends\n\n" + text.split(marker, 1)[1].strip() + "\n"


def extract_main_figure_legends(text: str) -> dict[int, str]:
    section = text.split("## Figure legends", 1)[1].split("## Supplementary figure legends", 1)[0]
    legends = {}
    for line in section.splitlines():
        match = re.match(r"\*\*Figure (\d+)\.", line.strip())
        if match:
            legends[int(match.group(1))] = line.strip()
    if set(legends) != set(FIGURES):
        raise ValueError(f"Figure legend mismatch: {sorted(legends)}")
    return legends


def extract_supplementary_legend(text: str, label: str) -> str:
    section = text.split("## Supplementary figure legends", 1)[1]
    for line in section.splitlines():
        if line.strip().startswith(f"**{label}."):
            return line.strip()
    raise ValueError(f"Supplementary legend not found: {label}")


def field_value(text: str, field: str) -> str:
    prefix = f"**{field}:**"
    for line in text.splitlines():
        if line.startswith(prefix):
            return line.split(prefix, 1)[1].strip()
    raise ValueError(f"Field not found: {field}")


def build_supplementary_information(text: str) -> None:
    doc = Document()
    configure_document(doc)
    add_title(doc, "Supplementary Information")
    manuscript_title = text.splitlines()[0].removeprefix("# ").strip()
    p = doc.add_paragraph()
    add_bold_markup(p, f"**{manuscript_title}**", size=13)
    for field in ["Authors", "Affiliations"]:
        p = doc.add_paragraph()
        add_bold_markup(p, f"**{field}:** {field_value(text, field)}", size=9)

    for label, fig_path in SUPPLEMENTARY_FIGURES.items():
        doc.add_heading(label, level=1)
        add_figure_image(doc, fig_path, max_width=5.0)
        caption = doc.add_paragraph()
        caption.paragraph_format.space_before = Pt(6)
        add_bold_markup(caption, extract_supplementary_legend(text, label), size=9)

    doc.add_heading("Supplementary Data 1", level=1)
    p = doc.add_paragraph()
    add_bold_markup(
        p,
        "Machine-readable supplementary tables are provided in Supplementary_Data_1.xlsx. "
        "The workbook contains the dataset inventory, frozen-module derivation, spatial-atlas "
        "concordance, patient-level border effects, gene-omission and random controls, external "
        "cohort effects, meta-analysis and paired CITE-seq context.",
        size=10,
    )
    doc.save(SUPPLEMENTARY_INFO_DOCX)


def audit_docx(path: Path) -> None:
    doc = Document(path)
    sections = doc.sections
    first = sections[0]
    assert int(round(first.top_margin.inches * 1000)) == 1000
    assert int(round(first.left_margin.inches * 1000)) == 1000
    if "manuscript.docx" in path.name:
        assert len(doc.paragraphs) > 20
        assert any("References" == p.text for p in doc.paragraphs)
        assert len(doc.inline_shapes) == len(FIGURES)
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

    build_supplementary_information(text)
    supplementary_doc = Document(SUPPLEMENTARY_INFO_DOCX)
    assert len(supplementary_doc.inline_shapes) == len(SUPPLEMENTARY_FIGURES)

    print(f"Wrote {MANUSCRIPT_DOCX}")
    print(f"Wrote {FIGURE_LEGENDS_DOCX}")
    print(f"Wrote {SUPPLEMENTARY_INFO_DOCX}")


if __name__ == "__main__":
    build()
