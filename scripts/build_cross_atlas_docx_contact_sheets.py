#!/usr/bin/env python3
"""Create compact contact sheets for cross-atlas DOCX render QA."""

from __future__ import annotations

import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
FOLDERS = [
    ROOT / "manuscript" / "rendered_cross_atlas_manuscript",
    ROOT / "manuscript" / "rendered_cross_atlas_legends",
    ROOT / "manuscript" / "rendered_cross_atlas_supplement",
    ROOT / "submission" / "rendered_cross_atlas_cover",
]


def number(path: Path) -> int:
    return int(path.stem.split("-")[-1])


def build(folder: Path, columns: int = 4) -> None:
    pages = sorted(folder.glob("page-*.png"), key=number)
    tile_w, tile_h, label_h, gap = 330, 425, 25, 12
    rows = math.ceil(len(pages) / columns)
    canvas = Image.new("RGB", (columns * tile_w + (columns + 1) * gap, rows * (tile_h + label_h) + (rows + 1) * gap), "#E8EDF2")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 14)
    for index, page in enumerate(pages):
        image = Image.open(page).convert("RGB")
        image.thumbnail((tile_w, tile_h), Image.Resampling.LANCZOS)
        row, col = divmod(index, columns)
        x = gap + col * tile_w + (tile_w - image.width) // 2
        y = gap + row * (tile_h + label_h)
        canvas.paste(image, (x, y))
        draw.rectangle((x, y, x + image.width, y + image.height), outline="#A7B1BC", width=1)
        draw.text((x, y + tile_h + 3), f"page {number(page)}", font=font, fill="#26313B")
    output = folder / "contact_sheet.png"
    canvas.save(output)
    print(output)


if __name__ == "__main__":
    for directory in FOLDERS:
        build(directory)
