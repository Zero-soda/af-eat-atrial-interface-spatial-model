#!/usr/bin/env python3
"""Create compact QA contact sheets for rendered workbook previews."""

from __future__ import annotations

import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
PREVIEWS = ROOT / "source_data" / "rendered_workbooks"


def build(prefix: str, output: str, columns: int = 3) -> None:
    paths = sorted(PREVIEWS.glob(f"{prefix}_*.png"))
    tile_width = 700
    tile_height = 260
    label_height = 36
    padding = 16
    rows = math.ceil(len(paths) / columns)
    canvas = Image.new(
        "RGB",
        (
            columns * tile_width + (columns + 1) * padding,
            rows * (tile_height + label_height) + (rows + 1) * padding,
        ),
        "white",
    )
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 16)

    for index, path in enumerate(paths):
        image = Image.open(path).convert("RGB")
        image.thumbnail((tile_width, tile_height))
        row, column = divmod(index, columns)
        x = padding + column * tile_width
        y = padding + row * (tile_height + label_height)
        canvas.paste(image, (x, y))
        draw.rectangle((x, y, x + image.width, y + image.height), outline="#CCD6E0", width=1)
        label = path.stem.removeprefix(f"{prefix}_").replace("_", " ")
        draw.text((x + 4, y + tile_height + 8), label, fill="#1F2933", font=font)
        image.close()

    output_path = PREVIEWS / output
    canvas.save(output_path)
    print(output_path)


if __name__ == "__main__":
    build("SourceData", "SourceData_contact_sheet.png")
    build("SupplementaryData", "SupplementaryData_contact_sheet.png")
