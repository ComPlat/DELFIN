"""Comparison sheet of the molecule styles on one frame (the Fig. 1 N-trans Delta frame).

    python figures/tools/style_compare.py      ->  figures/assets/style_compare.{png,pdf}

a  render.publication_cartoon  previous vector style (outlined, few-step shading)
b  render.publication          smooth vector style (Avogadro-like; the style of Figs. 1-3)
c  render.publication_pymol    PyMOL ray trace, Avogadro-like settings (ray_trace_mode 0)

Orientation, frame and scale rule are those of Fig. 1 panel c.  The choice is made in
figures_config.yaml (figures.<fig>.render names one of the blocks).
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import yaml  # noqa: E402

import style as S  # noqa: E402
from lib.figctx import FigContext  # noqa: E402
from lib.molecules import molecule_image, molecule_scene, place_image, place_scenes_common_scale  # noqa: E402
from lib.schematic import canvas, label  # noqa: E402
from panels.fig1 import _frame_helicity  # noqa: E402

VARIANTS = (("a", "publication_cartoon", "previous vector style (outlines, 5-step shading)"),
            ("b", "publication", "smooth vector style (Avogadro-like, no outlines)"),
            ("c", "publication_pymol", "PyMOL ray trace, Avogadro-like settings"))


def main():
    cfg = yaml.safe_load(open(os.path.join(HERE, "figures_config.yaml")))
    S.apply_house_style(cfg.get("style"))
    fc = FigContext(cfg, [], REPO)
    cand = fc.pick("fig1_system", "F1")
    k = cand["frames"]["main"]
    for lab, ks in cand["frames"]["isomer_groups"]:          # the Delta member, as in Fig. 1c
        if k in ks:
            k = sorted(ks, key=lambda q: {"Delta": 0, "Lambda": 1}.get(_frame_helicity(fc, cand, q), 2))[0]
    W, H, M, G, HEAD = 183.0, 72.0, 3.0, 4.0, 7.0
    fig = S.house_figure(W, H)
    ax, W, H = canvas(fig)
    cw = (W - 2 * M - 2 * G) / 3
    ch = H - 2 * M - HEAD
    cells = [(M + i * (cw + G), M, cw, ch) for i in range(3)]
    reg = cfg["render"]
    vec = [molecule_scene(cand, "main", k, cfg, highlight="none", style_override=reg[name])
           for _, name, _ in VARIANTS[:2]]
    sc, rects = place_scenes_common_scale(ax, vec, cells[:2], pad=1.0)
    png, _ = molecule_image(cand, "main", k, os.path.join(HERE, "assets", "style_compare_pymol.png"), cfg,
                            highlight="none", style_override=reg["publication_pymol"])
    # the PyMOL image at the same physical scale as the vector drawings: fit its crop into a cell of the
    # vector drawing's size (the crop has the same margin rule, so the scale matches to a few per cent)
    x, y, w, h = cells[2]
    dw, dh = rects[0][2], rects[0][3]
    place_image(ax, png, x + (w - dw) / 2, y + (h - dh) / 2, dw, dh)
    for (letter, name, text), (x, y, w, h) in zip(VARIANTS, cells):
        label(ax, x, H - M, letter, size=S.TYPO.panel, weight="bold")
        label(ax, x + 3.6, H - M - 0.3, text, size=S.TYPO.small)
        label(ax, x + 3.6, H - M - 3.1, f"render.{name}", size=S.TYPO.small - 0.4, colour=S.PALETTE["ink2"])
    out = S.save_all_formats(fig, os.path.join(HERE, "assets"), "style_compare", formats=("png", "pdf"), dpi=600,
                             vector_dpi=1200)
    print("\n".join(out))


if __name__ == "__main__":
    main()
