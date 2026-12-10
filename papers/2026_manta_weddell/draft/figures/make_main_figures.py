#!/usr/bin/env python3
"""Entry point of the main figures: one command rebuilds everything.

    python figures/make_main_figures.py                     # candidates (if new), gallery, figures 1-7
    python figures/make_main_figures.py --gallery-only      # only the selection gallery
    python figures/make_main_figures.py --only fig2 fig5    # some figures
    python figures/make_main_figures.py --refresh-candidates
    python figures/make_main_figures.py --refresh-role EX   # redraw one role, other IDs unchanged

Reads ONLY figures/figures_config.yaml, data/paper_numbers.json, data/tables/*.csv and (for the
molecule images) the private archives named in the config.  Writes

    figures/main/figN_*.{pdf,png,svg}     vector PDF (fonts embedded), 600-dpi PNG, SVG with live text
    figures/assets/figN/*.png             every rendered molecule, transparent, high resolution
    figures/selection/gallery.pdf (+png)  candidates per role with IDs for the selection
    figures/selection/candidates.json     candidate descriptions (no database identifiers)

The data tables are produced by data/build_paper_data.py (run it first after a new reading).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import yaml  # noqa: E402

import style as S  # noqa: E402
from lib import candidates as CD  # noqa: E402
from lib.figctx import FigContext  # noqa: E402

FIGS = ("fig0", "fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7")


def licence_scan(paths, pool_file):
    """Abort if any written text file contains a database identifier of the pool.  Without the private pool
    (rebuild from the deposit) there is nothing to scan against: every input of the main figures is local and
    carries no identifier."""
    if not os.path.exists(pool_file):
        print("licence scan skipped: private pool not present (public rebuild)")
        return
    refs = set()
    for ln in open(pool_file):
        if "|" in ln:
            refs.add(ln.split("|", 1)[0].strip())
    rx = re.compile(r"\b[A-Z]{6}(?:\d{2})?\b")
    hits = []
    for p in paths:
        if not os.path.exists(p) or os.path.splitext(p)[1] not in (".json", ".svg", ".csv", ".tex", ".yaml", ".md"):
            continue
        with open(p, errors="replace") as fh:
            hits += [(os.path.basename(p), t) for t in rx.findall(fh.read()) if t in refs]
    if hits:
        raise SystemExit(f"LICENCE SCAN: database identifiers in outputs: {hits[:5]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=os.path.join(HERE, "figures_config.yaml"))
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--gallery-only", action="store_true")
    ap.add_argument("--no-gallery", action="store_true")
    ap.add_argument("--refresh-candidates", action="store_true")
    ap.add_argument("--refresh-role", nargs="+", default=None, metavar="ROLE",
                    help="redraw only these roles (e.g. EX); the IDs of all other roles stay unchanged")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()

    t0 = time.time()
    cfg = yaml.safe_load(open(a.config))
    fam = S.apply_house_style(cfg.get("style"))
    print(f"font: {fam}")
    sel_dir = os.path.join(HERE, "selection")
    pub = os.path.join(sel_dir, "candidates.json")
    cands = None if a.refresh_candidates else CD.load_candidates(cfg, pub)
    if cands is None and not a.refresh_candidates and not os.path.exists(CD.candidate_tsv(cfg)) and os.path.exists(pub):
        # public rebuild (no private candidate map): every main figure reads LOCAL candidates
        # (figures/assets/*), so the public descriptions suffice; no gallery (it needs the private archives)
        cands = json.load(open(pub))
        a.no_gallery = True
        print("private candidate map not present: public candidate descriptions only, no gallery")
    if a.refresh_role and cands is not None:
        print(f"drawing candidates of role(s) {', '.join(a.refresh_role)} (other roles kept) ...")
        drawn = CD.draw_all(CD.Context(cfg), cfg, only=set(a.refresh_role), keep=cands)
        CD.save_candidates(drawn, cfg, pub)
        cands = CD.load_candidates(cfg, pub)
    if cands is None:
        print("drawing candidates ...")
        ctx = CD.Context(cfg)
        drawn = CD.draw_all(ctx, cfg)
        CD.save_candidates(drawn, cfg, pub)
        cands = CD.load_candidates(cfg, pub)
    print(f"{len(cands)} candidates ({time.time() - t0:.0f} s)")
    written = [pub]
    if not a.no_gallery and (a.gallery_only or a.only is None):
        from lib.gallery import build_gallery
        pdf, pngs = build_gallery(cands, cfg, sel_dir, os.path.join(sel_dir, "img"), workers=a.workers)
        written += [pdf] + pngs
    if a.gallery_only:
        licence_scan(written, os.path.join(cfg["paths"]["results"], cfg["paths"]["pool"]))
        return
    fc = FigContext(cfg, cands, REPO)
    todo = a.only or FIGS
    for f in todo:
        # text sizes of this figure at ITS print scale (figures.<f>.print_scale, default style.font.print_scale)
        S.apply_house_style(cfg.get("style"), print_scale=fc.fig_cfg(f).get("print_scale"))
        mod = __import__(f"panels.{f}", fromlist=["make_figure"])
        t1 = time.time()
        out = mod.make_figure(fc)
        written += out
        print(f"{f}: {', '.join(os.path.relpath(p, REPO) for p in out if p.endswith('.pdf'))} ({time.time() - t1:.0f} s)")
    prov_path = os.path.join(HERE, "main", "provenance.json")
    prov = fc.provenance
    if a.only and os.path.exists(prov_path):          # --only: keep the provenance of the figures not redrawn
        prov = json.load(open(prov_path))
        for k, v in fc.provenance.items():
            prov[k] = {**prov[k], **v} if isinstance(v, dict) and isinstance(prov.get(k), dict) else v
    json.dump(prov, open(prov_path, "w"), indent=1, ensure_ascii=False)
    written.append(os.path.join(HERE, "main", "provenance.json"))
    licence_scan(written, os.path.join(cfg["paths"]["results"], cfg["paths"]["pool"]))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
