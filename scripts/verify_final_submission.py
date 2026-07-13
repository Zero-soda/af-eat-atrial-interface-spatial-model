#!/usr/bin/env python3
"""Fresh structural and numerical verification of the final submission package."""

from __future__ import annotations

import re
import zipfile
from pathlib import Path

import pandas as pd
from docx import Document
from openpyxl import load_workbook
from PIL import Image
from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[1]
TITLE = "Public-data spatial modelling of atrial fibrillation substrate programs at the epicardial adipose-atrial interface"


def document_text(path: Path) -> str:
    doc = Document(path)
    return "\n".join(paragraph.text for paragraph in doc.paragraphs)


def main() -> None:
    manuscript_md = (ROOT / "manuscript" / "manuscript.md").read_text(encoding="utf-8")
    title = manuscript_md.splitlines()[0].removeprefix("# ")
    abstract = manuscript_md.split("## Abstract", 1)[1].split("## Keywords", 1)[0]
    title_words = len(title.split())
    abstract_words = len(re.findall(r"\b[\w+-]+\b", abstract))
    references = re.findall(r"(?m)^\d+\. ", manuscript_md.split("## References", 1)[1].split("## Figure legends", 1)[0])
    assert title == TITLE
    assert title_words <= 15
    assert abstract_words <= 150
    assert len(references) == 24

    manuscript_docx = ROOT / "manuscript" / "manuscript.docx"
    main_doc = Document(manuscript_docx)
    main_text = document_text(manuscript_docx)
    assert TITLE in main_text
    assert len(main_doc.inline_shapes) == 8
    assert "Statistics and reproducibility" in main_text
    assert "AI assistance disclosure" in main_text
    assert "Supplementary Data 1" in main_text
    assert "\nFunding\n" in f"\n{main_text}\n"
    assert "2026A1515012788" in main_text
    assert "161 atrial fibrillation, 81 sinus rhythm" in main_text
    assert "A public-data spatial modelling framework for substrate programs" not in main_text
    assert "[NEW VERSION DOI]" not in main_text

    supplement_docx = ROOT / "manuscript" / "Supplementary_Information.docx"
    supplement_doc = Document(supplement_docx)
    assert len(supplement_doc.inline_shapes) == 2
    assert "Supplementary Data 1" in document_text(supplement_docx)

    cover_text = document_text(ROOT / "submission" / "cover_letter_commsbio.docx")
    assert TITLE in cover_text
    assert "10 July 2026" in cover_text
    assert "panel-mapped Source Data workbook" in cover_text

    source_wb = load_workbook(ROOT / "source_data" / "Source_Data.xlsx", read_only=True, data_only=True)
    supplementary_wb = load_workbook(
        ROOT / "supplementary_tables" / "Supplementary_Data_1.xlsx", read_only=True, data_only=True
    )
    assert len(source_wb.sheetnames) == 25
    assert "F4 patient deltas" in source_wb.sheetnames
    assert "S6 adipocyte adjustment" in source_wb.sheetnames
    assert "F6 cohort effects" in source_wb.sheetnames
    assert "SF2 CITE sample scores" in source_wb.sheetnames
    assert len(supplementary_wb.sheetnames) == 12
    assert "Table 6 adipocyte adjustment" in supplementary_wb.sheetnames
    assert "Table 8 external meta-analysis" in supplementary_wb.sheetnames

    table6 = pd.read_csv(
        ROOT / "supplementary_tables" / "Supplementary_Table_6_adipocyte_interface_adjusted_sensitivity.tsv",
        sep="\t",
    )
    means = (
        table6.groupby(["scoring_context", "outcome", "condition"])["border_minus_distal_adjusted"]
        .mean()
        .to_dict()
    )
    assert round(means[("all_roi_zscore", "composite_interface_substrate_score", "AF")], 3) == 0.218
    assert round(means[("within_EAT_zscore", "composite_interface_substrate_score", "AF")], 3) == 0.246
    assert round(means[("refined_cell_state_projection", "refined_cell_state_substrate_score", "AF")], 3) == 0.214

    meta = pd.read_csv(ROOT / "data" / "processed" / "external_validation_meta_analysis.tsv", sep="\t")
    immune = meta.loc[meta["module"] == "immune_adipose_border_score"].iloc[0]
    assert int(immune["n_af"]) == 161
    assert int(immune["n_sr"]) == 81
    assert round(float(immune["hedges_g"]), 2) == 0.31
    assert round(float(immune["hedges_lower"]), 2) == 0.01
    assert round(float(immune["hedges_upper"]), 2) == 0.62

    supplement_pdf = ROOT / "manuscript" / "Supplementary_Information.pdf"
    assert len(PdfReader(supplement_pdf).pages) == 2
    render_root = ROOT / "manuscript" / "rendered_similarity_revision_20260711"
    assert len(list((render_root / "manuscript").glob("page-*.png"))) == 26
    assert len(list((render_root / "figure_legends").glob("page-*.png"))) == 3
    assert len(list((render_root / "cover_letter").glob("page-*.png"))) == 2
    assert len(list((render_root / "supplementary").glob("page-*.png"))) == 2

    for number, stem in {
        1: "Figure_1_af_spatial_model_workflow",
        2: "Figure_2_gse261363_roi_niche_map",
        3: "Figure_3_af_score_heatmap",
        4: "Figure_4_border_enrichment_effects",
        5: "Figure_5_af_model_robustness",
        6: "Figure_6_external_bulk_validation",
        7: "Figure_7_gse238242_cell_state_refinement",
        8: "Figure_8_refined_cell_state_projection_to_spatial_rois",
    }.items():
        image = Image.open(ROOT / "figures" / f"{stem}.png")
        dpi = image.info.get("dpi", (0, 0))[0]
        assert dpi >= 299
        assert image.width >= 1800
        image.close()

    archives = sorted(
        (ROOT / "submission_ready").glob("communications_biology_submission_external_validation_*.zip"),
        key=lambda path: path.stat().st_mtime,
    )
    assert archives
    ZIP = archives[-1]
    with zipfile.ZipFile(ZIP) as archive:
        assert archive.testzip() is None
        names = archive.namelist()
        assert any(name.endswith("01_manuscript_text/manuscript.docx") for name in names)
        assert any(name.endswith("05_supplementary_files/Supplementary_Information.pdf") for name in names)
        assert any(name.endswith("05_supplementary_files/Supplementary_Data_1.xlsx") for name in names)
        assert any(name.endswith("06_source_data/Source_Data.xlsx") for name in names)
        assert any(name.endswith("07_advisor_and_checks/innovation_and_cohort_risk_assessment.md") for name in names)
        assert any(name.endswith("07_advisor_and_checks/similarity_and_overlap_audit_20260711.md") for name in names)
        forbidden = [".DS_Store", ".Rhistory", "__pycache__", "/data/raw/", "/data/external/"]
        assert not any(token in name for name in names for token in forbidden)

    print(f"title_words={title_words}")
    print(f"abstract_words={abstract_words}")
    print(f"references={len(references)}")
    print(f"manuscript_pages=26")
    print(f"supplementary_information_pages=2")
    print(f"source_data_sheets={len(source_wb.sheetnames)}")
    print(f"supplementary_data_sheets={len(supplementary_wb.sheetnames)}")
    print("adjusted_AF_deltas=0.218,0.246,0.214")
    print("external_immune_meta_g=0.31_95CI_0.01_to_0.62")
    print(f"zip_members={len(names)}")
    print("verification=PASS")


if __name__ == "__main__":
    main()
