#!/usr/bin/env python3
"""Verify the cross-atlas Communications Biology submission assets."""

from __future__ import annotations

import re
import zipfile
from pathlib import Path

from docx import Document
from PIL import Image
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MAIN_STEMS = [
    "Figure_1_cross_atlas_architecture",
    "Figure_2_hca_spatial_validation",
    "Figure_3_gse218539_spatial_validation",
    "Figure_4_frozen_gse261363_application",
    "Figure_5_frozen_robustness",
    "Figure_6_frozen_external_validation",
]
SUPP_STEMS = [
    "Supplementary_Figure_1_all_sections",
    "Supplementary_Figure_2_module_derivation_coverage",
    "Supplementary_Figure_3_citeseq_immune_context",
    "Supplementary_Figure_4_frozen_sensitivity",
]


def count_pages(folder: Path) -> int:
    return len(list(folder.glob("page-*.png")))


def verify_rendered_pages_if_present(folder: Path, expected: int, minimum: bool = False) -> None:
    """Apply the visual-QA page gate when render intermediates are retained locally."""
    pages = count_pages(folder)
    if pages == 0:
        return
    if minimum:
        assert pages >= expected, (folder, pages)
    else:
        assert pages == expected, (folder, pages)


def workbook_sheet_count(path: Path) -> int:
    with zipfile.ZipFile(path) as archive:
        xml = archive.read("xl/workbook.xml").decode("utf-8")
    return len(re.findall(r"<(?:\w+:)?sheet\b", xml))


def main() -> None:
    manuscript = (ROOT / "manuscript" / "manuscript.md").read_text(encoding="utf-8")
    assert manuscript.startswith("# Cross-atlas spatial transfer separates anatomical substrate from atrial fibrillation association")
    abstract = manuscript.split("## Abstract\n\n", 1)[1].split("\n\n## Keywords", 1)[0]
    assert len(re.findall(r"\b[\w'-]+\b", abstract)) == 150
    assert manuscript.count("https://doi.org/") == 22  # 20 references plus Data/Code Zenodo links
    assert "GSE261363 as the discovery" not in manuscript
    assert "clinical prediction or causality" in manuscript
    assert "12 sections" in manuscript and "12,236" in manuscript

    hca = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_hca_left_atrium_spot_scores.tsv.gz", sep="\t")
    gse = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_gse218539_spot_scores.tsv.gz", sep="\t")
    roi = pd.read_csv(ROOT / "data" / "processed" / "frozen_gse261363_roi_scores.tsv", sep="\t")
    assert (len(hca), hca["section"].nunique(), hca["donor"].nunique()) == (5822, 4, 3)
    assert (len(gse), gse["section"].nunique(), gse["donor"].nunique()) == (12236, 12, 8)
    assert (len(roi), roi["patient_id"].nunique()) == (48, 4)

    for stem in MAIN_STEMS + SUPP_STEMS:
        for extension in ["png", "svg", "pdf", "tiff"]:
            path = ROOT / "figures" / f"{stem}.{extension}"
            assert path.exists() and path.stat().st_size > 1000, path
        svg = (ROOT / "figures" / f"{stem}.svg").read_text(encoding="utf-8")
        assert "<text" in svg
        with Image.open(ROOT / "figures" / f"{stem}.tiff") as image:
            dpi = image.info.get("dpi", (0, 0))
            assert min(dpi) >= 590, (stem, dpi)

    manuscript_doc = Document(ROOT / "manuscript" / "manuscript.docx")
    supplement_doc = Document(ROOT / "manuscript" / "Supplementary_Information.docx")
    cover_doc = Document(ROOT / "submission" / "cover_letter_commsbio.docx")
    assert len(manuscript_doc.inline_shapes) == 6
    assert len(supplement_doc.inline_shapes) == 4
    assert len(cover_doc.paragraphs) > 10
    verify_rendered_pages_if_present(
        ROOT / "manuscript" / "rendered_cross_atlas_manuscript", 18, minimum=True
    )
    verify_rendered_pages_if_present(
        ROOT / "manuscript" / "rendered_cross_atlas_supplement", 3
    )
    verify_rendered_pages_if_present(ROOT / "submission" / "rendered_cross_atlas_cover", 1)

    source = ROOT / "source_data" / "Source_Data.xlsx"
    supplementary = ROOT / "supplementary_tables" / "Supplementary_Data_1.xlsx"
    assert workbook_sheet_count(source) == 17
    assert workbook_sheet_count(supplementary) == 10
    assert (ROOT / "manuscript" / "Supplementary_Information.pdf").stat().st_size > 10000

    print("Cross-atlas submission verification passed")
    print(f"abstract_words=150 main_figures={len(MAIN_STEMS)} supplementary_figures={len(SUPP_STEMS)}")
    print(f"spatial_spots={len(hca) + len(gse):,} GSE261363_ROIs={len(roi)}")


if __name__ == "__main__":
    main()
