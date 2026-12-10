#!/usr/bin/env python3
"""crop_box.py -- cut box I (0-based, of four) of Fig. 3a out of the rendered figure and label it; and
--grid OUT IN1 IN2 ... to tile such crops into one sheet (4 per row).

usage: crop_box.py FIG_PNG OUT_PNG INDEX LABEL
       crop_box.py --grid OUT_PNG IN_PNG [IN_PNG ...]
"""
import sys

from PIL import Image, ImageDraw, ImageFont


def font():
    try:
        return ImageFont.truetype("DejaVuSans-Bold.ttf", 40)
    except OSError:
        return ImageFont.load_default()


def crop(fig, out, i, label):
    im = Image.open(fig).convert("RGB")
    w, h = im.size
    c = im.crop((int(w * i / 4), int(h * 0.03), int(w * (i + 1) / 4), int(h * 0.34)))
    ImageDraw.Draw(c).text((20, 10), label, fill=(200, 0, 0), font=font())
    c.save(out)


def grid(out, ins):
    ims = [Image.open(p) for p in ins]
    w, h = ims[0].size
    cols = 4
    rows = (len(ims) + cols - 1) // cols
    sheet = Image.new("RGB", (w * cols // 2, h * rows // 2), (255, 255, 255))
    for k, im in enumerate(ims):
        sheet.paste(im.resize((w // 2, h // 2)), ((k % cols) * w // 2, (k // cols) * h // 2))
    sheet.save(out)
    print(out, sheet.size)


if __name__ == "__main__":
    if sys.argv[1] == "--grid":
        grid(sys.argv[2], sys.argv[3:])
    else:
        crop(sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4])
