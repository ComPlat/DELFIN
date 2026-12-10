#!/usr/bin/env python3
"""Crop a region of a figure PNG for a full-resolution visual check.

    python figures/tools/crop_png.py IN.png OUT.png x0 y0 x1 y1     # fractions of width/height (0..1)
"""
import sys

from PIL import Image

if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    fx0, fy0, fx1, fy1 = (float(v) for v in sys.argv[3:7])
    im = Image.open(src)
    W, H = im.size
    im.crop((int(fx0 * W), int(fy0 * H), int(fx1 * W), int(fy1 * H))).save(dst)
    print(dst, im.size)
