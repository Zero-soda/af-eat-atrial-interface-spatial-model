#!/usr/bin/env python3
"""Build page contact sheets for final DOCX render review."""

from __future__ import annotations

import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
RENDER_ROOT = ROOT / "manuscript" / "rendered_external_validation_20260710"


def page_number(path: Path) -> int:
    return int(path.stem.split("-")[-1])


def build(folder: str, columns: int = 4) -> None:
    directory = RENDER_ROOT / folder
    paths = sorted(directory.glob("page-*.png"), key=page_number)
    tile_width = 390
    tile_height = 505
    label_height = 30
    padding = 14
    rows = math.ceil(len(paths) / columns)
    canvas = Image.new(
        "RGB",
        (
            columns * tile_width + (columns + 1) * padding,
            rows * (tile_height + label_height) + (rows + 1) * padding,
        ),
        "#E9EEF3",
    )
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 16)

    for index, path in enumerate(paths):
        image = Image.open(path).convert("RGB")
        image.thumbnail((tile_width, tile_height))
        row, column = divmod(index, columns)
        x = padding + column * tile_width + (tile_width - image.width) // 2
        y = padding + row * (tile_height + label_height)
        canvas.paste(image, (x, y))
        draw.rectangle((x, y, x + image.width, y + image.height), outline="#AAB7C4", width=1)
        draw.text((x, y + tile_height + 5), f"{folder} page {page_number(path)}", fill="#1F2933", font=font)
        image.close()

    output = directory / f"{folder}_contact_sheet.png"
    canvas.save(output)
    print(output)


if __name__ == "__main__":
    for name in ["manuscript", "figure_legends", "supplementary_information", "cover_letter"]:
        build(name)
