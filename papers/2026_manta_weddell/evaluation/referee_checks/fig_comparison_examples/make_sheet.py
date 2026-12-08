#!/usr/bin/env python3
"""make_sheet.py -- stack the panel-a crops of the Fig. 3a previews (K1.png ... ) into one contact sheet,
each with its label K1, K2, ... (no refcodes).

usage: make_sheet.py PREVIEW_DIR OUT_PNG FRACTION
  FRACTION: top share of each figure that holds panel a (e.g. 0.34)
"""
import glob
import os
import sys

from PIL import Image, ImageDraw, ImageFont


def main(d, out, frac):
    files = sorted((p for p in glob.glob(os.path.join(d, "*.png")) if not os.path.basename(p).startswith("sheet")),
                   key=lambda p: int(os.path.basename(p)[1:-4]))
    crops = []
    for p in files:
        im = Image.open(p).convert("RGB")
        w, h = im.size
        c = im.crop((0, 0, w, int(h * frac)))
        c = c.resize((w // 2, int(h * frac) // 2))
        dr = ImageDraw.Draw(c)
        try:
            ft = ImageFont.truetype("DejaVuSans-Bold.ttf", 60)
        except OSError:
            ft = ImageFont.load_default()
        dr.rectangle((0, 0, 170, 80), fill=(255, 230, 0))
        dr.text((12, 8), os.path.basename(p)[:-4], fill=(0, 0, 0), font=ft)
        crops.append(c)
    W = crops[0].size[0]
    H = sum(c.size[1] for c in crops) + 10 * len(crops)
    sheet = Image.new("RGB", (W, H), (255, 255, 255))
    y = 0
    for c in crops:
        sheet.paste(c, (0, y))
        y += c.size[1] + 10
    sheet.save(out)
    print(out, sheet.size)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
