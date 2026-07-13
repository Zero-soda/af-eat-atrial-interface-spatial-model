#!/usr/bin/env python3
"""Draw the revised Figure 1 evidence architecture for the AF interface study."""

from __future__ import annotations

from pathlib import Path
import subprocess

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "Figure_1_af_spatial_model_workflow"

W, H = 2400, 1500
BG = "#F7F9FB"
INK = "#17202A"
MUTED = "#5D6D7E"
BORDER = "#C8D3DD"
NAVY = "#1B4965"
TEAL = "#2A9D8F"
RUST = "#C14953"
GOLD = "#E9B949"
BLUE = "#457B9D"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    candidates = [
        Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf"),
        Path("/System/Library/Fonts/HelveticaNeue.ttc"),
        Path("/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf"),
    ]
    for path in candidates:
        if path.exists():
            return ImageFont.truetype(str(path), size=size, index=0)
    return ImageFont.load_default(size=size)


def wrapped(draw: ImageDraw.ImageDraw, text: str, max_width: int, fnt: ImageFont.FreeTypeFont) -> list[str]:
    lines: list[str] = []
    for paragraph in text.split("\n"):
        words = paragraph.split()
        current = ""
        for word in words:
            trial = f"{current} {word}".strip()
            if draw.textbbox((0, 0), trial, font=fnt)[2] <= max_width or not current:
                current = trial
            else:
                lines.append(current)
                current = word
        lines.append(current)
    return lines


def draw_text_block(
    draw: ImageDraw.ImageDraw,
    xy: tuple[int, int],
    text: str,
    width: int,
    fnt: ImageFont.FreeTypeFont,
    fill: str,
    spacing: int = 10,
) -> int:
    x, y = xy
    for line in wrapped(draw, text, width, fnt):
        draw.text((x, y), line, font=fnt, fill=fill)
        y += fnt.size + spacing
    return y


def box(
    draw: ImageDraw.ImageDraw,
    rect: tuple[int, int, int, int],
    number: str,
    title: str,
    body: str,
    accent: str,
) -> None:
    x1, y1, x2, y2 = rect
    draw.rounded_rectangle(rect, radius=10, fill="#FFFFFF", outline=BORDER, width=3)
    draw.rectangle((x1, y1, x1 + 16, y2), fill=accent)
    draw.ellipse((x1 + 38, y1 + 35, x1 + 100, y1 + 97), fill=accent)
    nfont = font(31, True)
    nb = draw.textbbox((0, 0), number, font=nfont)
    draw.text((x1 + 69 - (nb[2] - nb[0]) / 2, y1 + 66 - (nb[3] - nb[1]) / 2 - 2), number, font=nfont, fill="#FFFFFF")
    draw.text((x1 + 122, y1 + 44), title, font=font(28, True), fill=INK)
    draw_text_block(draw, (x1 + 42, y1 + 130), body, x2 - x1 - 82, font(27), MUTED, spacing=12)


def arrow(draw: ImageDraw.ImageDraw, start: tuple[int, int], end: tuple[int, int]) -> None:
    x1, y = start
    x2, _ = end
    draw.line((x1, y, x2 - 22, y), fill="#7B8794", width=8)
    draw.polygon(((x2 - 24, y - 18), (x2, y), (x2 - 24, y + 18)), fill="#7B8794")


def main() -> None:
    image = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(image)

    draw.text((105, 70), "Public-data evidence architecture for the AF EAT-atrial interface", font=font(55, True), fill=INK)
    draw.text(
        (108, 145),
        "Spatial topology, cross-cohort transfer and cell-state interpretation are tested as distinct evidence layers",
        font=font(29),
        fill=MUTED,
    )

    y1, y2 = 260, 775
    gap = 44
    left = 100
    box_w = 405
    boxes = []
    for idx in range(5):
        x1 = left + idx * (box_w + gap)
        boxes.append((x1, y1, x1 + box_w, y2))

    specs = [
        (
            "1",
            "Spatial discovery",
            "GSE261363 GeoMx DSP\n4 patients: 2 AF, 2 SR\n48 border/distal ROIs\n\nPatient is the quantitative unit; ROIs retain spatial information.",
            GOLD,
        ),
        (
            "2",
            "Interpretable scores",
            "Fibrotic substrate\nImmune-adipose border\nElectrical remodelling\n\nUnweighted, prespecified gene modules; no discovery-cohort model fitting.",
            NAVY,
        ),
        (
            "3",
            "External transfer",
            "CTSN + GSE69890\n242 left-atrial samples\nGSE135445\n12 EAT samples\n\nModules transferred without refitting; sample-level effects and meta-analysis.",
            TEAL,
        ),
        (
            "4",
            "Cell-state anchoring",
            "GSE263154 CITE-seq\nGSE238242 multiome\nGSE255612 snRNA-seq\n\nAssay support, cell-type localization and spatial back-projection.",
            BLUE,
        ),
        (
            "5",
            "Bounded inference",
            "Spatial claim:\ndiscovery-level topology\n\nTransfer claim:\nselective immune-axis portability\n\nNo causal or clinical prediction claim.",
            RUST,
        ),
    ]

    for rect, spec in zip(boxes, specs):
        box(draw, rect, *spec)
    for a, b in zip(boxes[:-1], boxes[1:]):
        arrow(draw, (a[2] + 8, (y1 + y2) // 2), (b[0] - 8, (y1 + y2) // 2))

    lower = (100, 865, 2300, 1390)
    draw.rounded_rectangle(lower, radius=10, fill="#FFFFFF", outline=BORDER, width=3)
    draw.text((145, 910), "Evidence returned by each layer", font=font(39, True), fill=INK)

    columns = [
        (
            145,
            GOLD,
            "SPATIAL LOCALIZATION",
            "+0.273 AF EAT border-minus-distal composite delta\nSupportive random-signature and spatial-label controls\nAF-over-SR enhancement remains exploratory",
        ),
        (
            880,
            TEAL,
            "CROSS-COHORT PORTABILITY",
            "Immune-adipose module: pooled g = 0.31 (95% CI 0.01-0.62)\nFibrotic effects heterogeneous; electrical effects null\nIndependent EAT cohort non-confirmatory",
        ),
        (
            1615,
            BLUE,
            "BIOLOGICAL INTERPRETATION",
            "Fibrotic score maps to fibroblasts\nElectrical score maps to cardiomyocytes\nImmune score maps to lymphoid and myeloid compartments",
        ),
    ]
    for x, accent, heading, body in columns:
        draw.rectangle((x, 995, x + 600, 1005), fill=accent)
        draw.text((x, 1032), heading, font=font(29, True), fill=accent)
        draw_text_block(draw, (x, 1090), body, 610, font(27), INK, spacing=14)

    draw.text(
        (145, 1332),
        "Core innovation: spatial organization and global AF association are separated rather than treated as interchangeable validation endpoints.",
        font=font(27, True),
        fill=RUST,
    )

    image.save(f"{OUT}.png", dpi=(400, 400))
    image.save(f"{OUT}.tiff", compression="tiff_lzw", dpi=(600, 600))
    subprocess.run(
        ["sips", "-s", "format", "pdf", f"{OUT}.png", "--out", f"{OUT}.pdf"],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    print(f"Wrote {OUT}.png/.tiff/.pdf")


if __name__ == "__main__":
    main()
