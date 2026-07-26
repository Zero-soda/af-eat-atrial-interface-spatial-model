#!/usr/bin/env python3
"""Verify the cross-atlas Journal of Arrhythmia release assets."""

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
    "Supplementary_Figure_5_spatial_robustness",
    "Supplementary_Figure_6_advanced_robustness",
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


def rounded_medians(table: pd.DataFrame, value: str) -> dict[str, float]:
    return table.groupby("module")[value].median().round(3).to_dict()


def assert_superscript_formatting(path: Path) -> None:
    document = Document(path)
    author = next(paragraph for paragraph in document.paragraphs if paragraph.text.startswith("Authors:"))
    author_markers = [run.text for run in author.runs if run.font.superscript]
    affiliation_index = next(
        index
        for index, paragraph in enumerate(document.paragraphs)
        if paragraph.text.startswith("Affiliations:")
    )
    affiliation_markers = [
        run.text
        for paragraph in document.paragraphs[affiliation_index + 1 : affiliation_index + 4]
        for run in paragraph.runs
        if run.font.superscript
    ]
    assert len(author_markers) == 15, author_markers
    assert author_markers[0] == "1\u2020" and author_markers[1] == "1,2\u2020"
    assert author_markers[-2:] == ["1*", "1*"]
    assert affiliation_markers == ["1", "2", "3"], affiliation_markers

    body = []
    citation_runs = []
    plain_i2_runs = []
    formatted_i_squared = 0
    for paragraph in document.paragraphs:
        if paragraph.text == "References":
            break
        body.append(paragraph.text)
        plain_i2_runs.extend(run.text for run in paragraph.runs if "I2" in run.text)
        for left, right in zip(paragraph.runs, paragraph.runs[1:]):
            if left.text == "I" and left.italic and right.text == "2" and right.font.superscript:
                formatted_i_squared += 1
        citation_runs.extend(
            run.text
            for run in paragraph.runs
            if run.font.superscript and re.fullmatch(r"\d+(?:[-,]\d+)*", run.text)
        )
    body_text = "\n".join(body)
    assert not re.search(r"\[\d", body_text), "Bracketed citations remain in the manuscript body"
    assert not plain_i2_runs, plain_i2_runs
    assert formatted_i_squared >= 3, formatted_i_squared
    assert len(citation_runs) >= 20, citation_runs


def main() -> None:
    manuscript_source = ROOT / "manuscript" / "frontiers_cardiovascular_manuscript.md"
    if not manuscript_source.exists():
        manuscript_source = ROOT / "manuscript" / "manuscript.md"
    manuscript = manuscript_source.read_text(encoding="utf-8")
    assert manuscript.startswith(
        "# Cross-atlas transfer identifies reproducible atrial compartment-associated "
        "transcriptomic modules but heterogeneous associations with atrial fibrillation"
    )
    abstract = manuscript.split("## Abstract\n\n", 1)[1].split("\n\n## Keywords", 1)[0]
    abstract = re.sub(r"\*\*[^*]+:\*\*", "", abstract)
    assert len(re.findall(r"\b[\w'-]+\b", abstract)) == 220
    references = manuscript.split("## References", 1)[1].split("## Figure legends", 1)[0]
    assert len(re.findall(r"(?m)^\d+\.\s", references)) == 26
    assert "GSE261363 as the discovery" not in manuscript
    assert "individual-level prediction or causality" in manuscript
    assert "12 sections" in manuscript and "12,236" in manuscript

    hca = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_hca_left_atrium_spot_scores.tsv.gz", sep="\t")
    gse = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_gse218539_spot_scores.tsv.gz", sep="\t")
    roi = pd.read_csv(ROOT / "data" / "processed" / "frozen_gse261363_roi_scores.tsv", sep="\t")
    assert (len(hca), hca["section"].nunique(), hca["donor"].nunique()) == (5822, 4, 3)
    assert (len(gse), gse["section"].nunique(), gse["donor"].nunique()) == (12236, 12, 8)
    assert (len(roi), roi["patient_id"].nunique()) == (48, 4)

    hca_specificity = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_hca_reference_specificity.tsv", sep="\t")
    hca_moran = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_hca_morans_i.tsv", sep="\t")
    gse_specificity = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_gse218539_anchor_specificity.tsv", sep="\t")
    gse_moran = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_gse218539_morans_i.tsv", sep="\t")
    assert rounded_medians(hca_specificity, "target_spearman_r") == {
        "electrical_myocyte_axis": 0.571,
        "fibrotic_matrix_axis": 0.761,
        "immune_interface_axis": 0.589,
    }
    assert rounded_medians(hca_specificity, "target_minus_max_off_target") == {
        "electrical_myocyte_axis": 0.676,
        "fibrotic_matrix_axis": 0.220,
        "immune_interface_axis": 0.204,
    }
    assert rounded_medians(hca_moran, "morans_i") == {
        "electrical_myocyte_axis": 0.421,
        "fibrotic_matrix_axis": 0.370,
        "immune_interface_axis": 0.176,
    }
    assert rounded_medians(gse_specificity, "target_spearman_r") == {
        "electrical_myocyte_axis": 0.489,
        "fibrotic_matrix_axis": 0.670,
        "immune_interface_axis": 0.435,
    }
    assert rounded_medians(gse_specificity, "target_minus_max_off_target") == {
        "electrical_myocyte_axis": 0.558,
        "fibrotic_matrix_axis": 0.330,
        "immune_interface_axis": 0.060,
    }
    assert rounded_medians(gse_moran, "morans_i") == {
        "electrical_myocyte_axis": 0.571,
        "fibrotic_matrix_axis": 0.559,
        "immune_interface_axis": 0.305,
    }

    deltas = pd.read_csv(ROOT / "results" / "frozen_gse261363_patient_border_deltas.tsv", sep="\t")
    summary = pd.read_csv(ROOT / "results" / "frozen_gse261363_effect_summary.tsv", sep="\t")
    recomputed = (
        deltas.groupby(["axis", "tissue_short", "condition"])["border_minus_distal"]
        .mean()
        .unstack("condition")
    )
    for row in summary.itertuples():
        assert abs(row.AF_mean_border_delta - recomputed.loc[(row.axis, row.tissue_short), "AF"]) < 1e-12
        assert abs(row.SR_mean_border_delta - recomputed.loc[(row.axis, row.tissue_short), "SR"]) < 1e-12
        assert abs(row.AF_enhancement_over_SR - (row.AF_mean_border_delta - row.SR_mean_border_delta)) < 1e-12

    frozen_modules = pd.read_csv(ROOT / "data" / "processed" / "cross_atlas_frozen_modules.tsv", sep="\t")
    module_sizes = frozen_modules.groupby("axis")["gene"].nunique().to_dict()
    assert module_sizes == {
        "electrical_myocyte_axis": 11,
        "fibrotic_matrix_axis": 12,
        "immune_interface_axis": 14,
    }
    coverage = pd.read_csv(ROOT / "results" / "frozen_gse261363_gene_coverage.tsv", sep="\t")
    present = coverage.set_index("axis")["n_present_genes"].to_dict()
    assert present == {
        "electrical_myocyte_axis": 11,
        "fibrotic_matrix_axis": 12,
        "immune_interface_axis": 9,
    }

    spatial_controls = pd.read_csv(
        ROOT / "results" / "frozen_gse261363_random_gene_controls.tsv", sep="\t"
    )
    assert set(spatial_controls["iterations"]) == {1000}
    assert round(spatial_controls["empirical_two_sided_p"].min(), 3) == 0.355
    assert round(spatial_controls["empirical_two_sided_p"].max(), 3) == 0.811

    cite = pd.read_csv(ROOT / "results" / "gse263154_eat_raa_paired_deltas.tsv", sep="\t")
    adt_means = (
        cite[cite["score_name"].isin(["adt_myeloid_macrophage_score", "adt_trm_t_cell_score"])]
        .groupby("score_name")["EAT_minus_RAA"]
        .mean()
        .round(3)
        .to_dict()
    )
    assert adt_means == {
        "adt_myeloid_macrophage_score": 1.475,
        "adt_trm_t_cell_score": 0.419,
    }

    external = pd.read_csv(ROOT / "data" / "processed" / "frozen_external_validation_effects.tsv", sep="\t")
    meta = pd.read_csv(ROOT / "data" / "processed" / "frozen_external_validation_meta_analysis.tsv", sep="\t")
    assert external.groupby("dataset")[["n_af", "n_sr"]].first().to_dict("index") == {
        "CTSN": {"n_af": 31, "n_sr": 31},
        "GSE135445_EAT": {"n_af": 6, "n_sr": 6},
        "GSE69890": {"n_af": 130, "n_sr": 50},
    }
    assert set(meta["module"]) == {"fibrotic_matrix_axis", "immune_interface_axis", "electrical_myocyte_axis"}
    expected_meta = {
        "electrical_myocyte_axis": (-0.079, -0.411, 0.254, 26.4),
        "fibrotic_matrix_axis": (0.265, -0.375, 0.905, 77.8),
        "immune_interface_axis": (0.265, -0.245, 0.776, 65.8),
    }
    for row in meta.itertuples():
        observed = tuple(round(value, 3 if index < 3 else 1) for index, value in enumerate(
            [row.hedges_g, row.hedges_lower, row.hedges_upper, row.I2]
        ))
        assert observed == expected_meta[row.module], (row.module, observed)
        assert row.hartung_knapp_lower < row.hedges_lower
        assert row.hartung_knapp_upper > row.hedges_upper

    external_controls = pd.read_csv(
        ROOT / "data" / "processed" / "frozen_external_validation_random_controls.tsv", sep="\t"
    )
    assert set(external_controls["iterations"]) == {1000}
    ctsn_fibrotic = external_controls[
        (external_controls["dataset"] == "CTSN")
        & (external_controls["module"] == "fibrotic_matrix_axis")
    ].iloc[0]
    assert round(ctsn_fibrotic.empirical_two_sided_p, 3) == 0.012
    assert round(ctsn_fibrotic.bh_fdr_q, 3) == 0.108

    spatial_permutation = pd.read_csv(
        ROOT / "data" / "processed" / "spatial_moran_permutation.tsv", sep="\t"
    )
    assert len(spatial_permutation) == 48
    assert set(spatial_permutation["permutations"]) == {999}
    assert set(spatial_permutation["empirical_p_greater"]) == {0.001}
    assert set(spatial_permutation["bh_fdr_q"]) == {0.001}

    neighbour_sensitivity = pd.read_csv(
        ROOT / "data" / "processed" / "spatial_moran_neighbor_sensitivity.tsv", sep="\t"
    )
    assert len(neighbour_sensitivity) == 144
    assert set(neighbour_sensitivity["k_neighbors"]) == {4, 6, 8}
    assert (neighbour_sensitivity["morans_i"] > 0).all()

    donor_bootstrap = pd.read_csv(
        ROOT / "data" / "processed" / "spatial_donor_cluster_bootstrap.tsv", sep="\t"
    )
    target_bootstrap = donor_bootstrap[
        (donor_bootstrap["anatomy"] == "All")
        & (donor_bootstrap["metric"] == "target_spearman_r")
    ]
    assert len(target_bootstrap) == 6
    assert set(target_bootstrap["bootstrap_iterations"]) == {10000}
    assert (target_bootstrap["cluster_bootstrap_2_5pct"] > 0).all()

    common_gene = pd.read_csv(
        ROOT / "data" / "processed" / "spatial_common_gene_sensitivity.tsv", sep="\t"
    )
    assert len(common_gene) == 48
    assert common_gene["target_spearman_r_sign_retained"].all()
    assert common_gene["morans_i_sign_retained"].all()

    ucell = pd.read_csv(
        ROOT / "data" / "processed" / "spatial_ucell_sensitivity.tsv", sep="\t"
    )
    assert len(ucell) == 48
    assert set(ucell["max_rank"]) == {1500}
    assert ucell["target_sign_retained"].all()
    assert ucell["moran_sign_retained"].all()
    assert (ucell["ucell_target_spearman_r"] > 0).all()
    assert (ucell["ucell_morans_i"] > 0).all()

    derivation_loo = pd.read_csv(
        ROOT / "data" / "processed" / "derivation_donor_leave_one_out.tsv", sep="\t"
    )
    assert len(derivation_loo) == 21
    assert derivation_loo["omitted_donor"].nunique() == 7
    assert derivation_loo["original_gene_retention_fraction"].min() >= 13 / 14
    assert set(derivation_loo["hca_positive_target_sections"]) == {4}
    assert set(derivation_loo["hca_positive_moran_sections"]) == {4}
    assert set(derivation_loo["gse218539_positive_target_sections"]) == {12}
    assert set(derivation_loo["gse218539_positive_moran_sections"]) == {12}

    multifeature_controls = pd.read_csv(
        ROOT / "results" / "gse261363_multifeature_random_controls.tsv", sep="\t"
    )
    assert len(multifeature_controls) == 6
    assert set(multifeature_controls["iterations"]) == {1000}
    assert set(multifeature_controls["candidate_trials_per_iteration"]) == {12}
    assert round(multifeature_controls["empirical_two_sided_p"].min(), 3) == 0.313
    assert round(multifeature_controls["empirical_two_sided_p"].max(), 3) == 0.793
    assert set(multifeature_controls["bh_fdr_q"].round(3)) == {0.793}
    assert (
        multifeature_controls["random_median_absolute_correlation_difference"] > 0
    ).all()

    provenance = pd.read_csv(
        ROOT / "data" / "processed" / "dataset_provenance_overlap_audit.tsv", sep="\t"
    )
    assert len(provenance) == 5
    assert (
        provenance.loc[
            provenance["dataset_pair"] == "GSE238242 | CTSN", "overlap_assessment"
        ].iloc[0]
        == "Patient overlap cannot be excluded from public records"
    )

    for stem in MAIN_STEMS + SUPP_STEMS:
        for extension in ["png", "svg", "pdf", "tiff"]:
            path = ROOT / "figures" / f"{stem}.{extension}"
            assert path.exists() and path.stat().st_size > 1000, path
        svg = (ROOT / "figures" / f"{stem}.svg").read_text(encoding="utf-8")
        assert "<text" in svg
        with Image.open(ROOT / "figures" / f"{stem}.tiff") as image:
            dpi = image.info.get("dpi", (0, 0))
            assert min(dpi) >= 590, (stem, dpi)

    release_root = (
        ROOT / "submission_ready" / "Journal_of_Arrhythmia_submission_20260726"
    )
    manuscript_docx = (
        release_root
        / "00_UPLOAD_READY"
        / "01_Main_Manuscript"
        / "Journal_of_Arrhythmia_Manuscript.docx"
    )
    supplement_docx = (
        release_root
        / "AUTHOR_CHECKS"
        / "Supplementary_Information_editable_source.docx"
    )
    cover_docx = (
        release_root
        / "00_UPLOAD_READY"
        / "02_Cover_Letter"
        / "Journal_of_Arrhythmia_Cover_Letter.docx"
    )
    if not manuscript_docx.exists():
        manuscript_docx = ROOT / "manuscript" / "manuscript.docx"
    if not supplement_docx.exists():
        supplement_docx = ROOT / "manuscript" / "Supplementary_Information.docx"
    if not cover_docx.exists():
        cover_docx = ROOT / "submission" / "cover_letter_journal_of_arrhythmia.docx"

    manuscript_doc = Document(manuscript_docx)
    supplement_doc = Document(supplement_docx)
    cover_doc = Document(cover_docx)
    assert len(manuscript_doc.inline_shapes) == 0
    assert_superscript_formatting(manuscript_docx)
    assert len(supplement_doc.inline_shapes) == 6
    assert len(cover_doc.paragraphs) > 10

    source = ROOT / "source_data" / "Source_Data.xlsx"
    supplementary = ROOT / "supplementary_tables" / "Supplementary_Data_1.xlsx"
    assert workbook_sheet_count(source) == 26
    assert workbook_sheet_count(supplementary) == 19
    supplement_pdf = (
        release_root
        / "00_UPLOAD_READY"
        / "05_Supplementary_Material"
        / "Supplementary_Information.pdf"
    )
    if not supplement_pdf.exists():
        supplement_pdf = ROOT / "manuscript" / "Supplementary_Information.pdf"
    assert supplement_pdf.stat().st_size > 10000

    print("Cross-atlas submission verification passed")
    print(
        f"abstract_words=220 main_figures={len(MAIN_STEMS)} "
        f"supplementary_figures={len(SUPP_STEMS)}"
    )
    print(f"spatial_spots={len(hca) + len(gse):,} GSE261363_ROIs={len(roi)}")


if __name__ == "__main__":
    main()
