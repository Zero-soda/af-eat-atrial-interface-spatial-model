#!/usr/bin/env python3
"""Assemble and validate the professionally rectified submission package."""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT_ROOT = ROOT / "submission_ready"


def copy(source: Path, destination: Path) -> None:
    if not source.exists():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    package_name = f"communications_biology_submission_cross_atlas_{stamp}"
    package = OUT_ROOT / package_name
    package.mkdir(parents=True, exist_ok=False)

    readme = """# Communications Biology submission package

## Final author checks before submission

The scientific, formatting and reproducibility package is complete. The manuscript cites the stable project-level Zenodo DOI `10.5281/zenodo.21185969`, which resolves to the latest versioned archive. Before pressing Submit, confirm that it resolves to release `v0.2.0` and obtain approval from every listed author.

## Recommended upload order

1. `01_manuscript_text/manuscript.docx` as the review manuscript with figures and legends embedded.
2. `02_cover_letter/cover_letter_commsbio.docx` as the cover letter.
3. `05_supplementary_files/Supplementary_Information.pdf` as Supplementary Information.
4. `05_supplementary_files/Supplementary_Data_1.xlsx` as Supplementary Data 1.
5. `06_source_data/Source_Data.xlsx` as Source Data.
6. Main figures from `03_main_figures_for_upload` as separate files if requested by the submission system.
7. `01_manuscript_text/figure_legends.docx` if a separate legend file is requested.

The files in `07_advisor_and_checks` are internal author guidance and should not be uploaded as manuscript components.
"""
    (package / "00_README_upload_order.md").write_text(readme, encoding="utf-8")

    copy(ROOT / "manuscript" / "manuscript.docx", package / "01_manuscript_text" / "manuscript.docx")
    copy(ROOT / "manuscript" / "figure_legends.docx", package / "01_manuscript_text" / "figure_legends.docx")
    copy(ROOT / "manuscript" / "manuscript.md", package / "01_manuscript_text" / "manuscript_source_markdown.md")

    copy(ROOT / "submission" / "cover_letter_commsbio.docx", package / "02_cover_letter" / "cover_letter_commsbio.docx")
    copy(ROOT / "submission" / "cover_letter_commsbio.md", package / "02_cover_letter" / "cover_letter_commsbio.md")

    for number, stem in {
        1: "Figure_1_cross_atlas_architecture",
        2: "Figure_2_hca_spatial_validation",
        3: "Figure_3_gse218539_spatial_validation",
        4: "Figure_4_frozen_gse261363_application",
        5: "Figure_5_frozen_robustness",
        6: "Figure_6_frozen_external_validation",
    }.items():
        candidates = [ROOT / "figures" / f"{stem}.tiff", ROOT / "figures" / f"{stem}.tif", ROOT / "figures" / f"{stem}.png"]
        primary = next((candidate for candidate in candidates if candidate.exists()), None)
        if primary is None:
            raise FileNotFoundError(f"No uploadable figure found for Figure {number}: {stem}")
        primary_extension = ".tif" if primary.suffix.lower() in {".tif", ".tiff"} else ".png"
        copy(primary, package / "03_main_figures_for_upload" / f"Figure_{number}{primary_extension}")
        for extension in ["png", "svg", "pdf", "tiff"]:
            optional = ROOT / "figures" / f"{stem}.{extension}"
            if optional.exists() and optional != primary:
                destination_extension = ".tif" if extension == "tiff" else f".{extension}"
                copy(
                    optional,
                    package / "04_optional_vector_or_png_figures" / f"Figure_{number}{destination_extension}",
                )

    copy(
        ROOT / "manuscript" / "Supplementary_Information.pdf",
        package / "05_supplementary_files" / "Supplementary_Information.pdf",
    )
    copy(
        ROOT / "manuscript" / "Supplementary_Information.docx",
        package / "05_supplementary_files" / "Supplementary_Information.docx",
    )
    copy(
        ROOT / "supplementary_tables" / "Supplementary_Data_1.xlsx",
        package / "05_supplementary_files" / "Supplementary_Data_1.xlsx",
    )
    for number, stem in {
        1: "Supplementary_Figure_1_all_sections",
        2: "Supplementary_Figure_2_module_derivation_coverage",
        3: "Supplementary_Figure_3_citeseq_immune_context",
        4: "Supplementary_Figure_4_frozen_sensitivity",
    }.items():
        for extension in ["tiff", "png", "pdf", "svg"]:
            source = ROOT / "figures" / f"{stem}.{extension}"
            if source.exists():
                destination_extension = ".tif" if extension == "tiff" else f".{extension}"
                copy(source, package / "05_supplementary_files" / "separate_figures" / f"Supplementary_Figure_{number}{destination_extension}")
    copy(ROOT / "source_data" / "Source_Data.xlsx", package / "06_source_data" / "Source_Data.xlsx")

    guidance_files = [
        "vyas_independence_rectification.md",
        "similarity_and_overlap_audit_cross_atlas_20260713.md",
        "citation_audit_cross_atlas.md",
        "cross_atlas_submission_strategy_20260713.md",
        "data_code_availability_template.md",
        "github_zenodo_release_plan.md",
    ]
    for filename in guidance_files:
        source = ROOT / "submission" / filename
        if filename == "vyas_independence_rectification.md":
            source = ROOT / "docs" / filename
        copy(source, package / "07_advisor_and_checks" / filename)

    manifest = []
    for path in sorted(package.rglob("*")):
        if path.is_file():
            manifest.append(
                {
                    "path": str(path.relative_to(package)),
                    "size_bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
    (package / "file_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    archive = OUT_ROOT / f"{package_name}.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as handle:
        for path in sorted(package.rglob("*")):
            if path.is_file():
                handle.write(path, path.relative_to(package.parent))

    with zipfile.ZipFile(archive) as handle:
        bad = handle.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupt archive member: {bad}")

    print(package)
    print(archive)
    print(f"files={len(manifest) + 1}")


if __name__ == "__main__":
    main()
