"""Selection gallery: one page per role with 8-12 rendered candidates each.

Every tile shows the candidate ID (to be copied into figures_config.yaml -> selection), the
formula, a fundamental description, the build path, the Weddell hard-finding count of the
system and of the shown frame, and the localised defects (red halo).  No database identifiers.
"""
from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch

import style as S
from lib.chem import formula_mathtext
from lib.molecules import molecule_image, place_image

ROLE_TITLES = {
    "F1": "Fig. 1 -- overview system with its counted isomer space",
    "F2": "Fig. 3 -- constructor frame vs force-field frame of the same system",
    "F3": "Fig. 2 -- isomer gallery (counted vs realised)",
    "F5": "Fig. 5 -- the same system from MANTA, Architector and molSimplify",
    "EX": "Structural-class examples, both build paths (scale figure, panel a)",
}
PATH_TXT = {"FFFREI": "constructor", "LEGACY": "force-field path", "both": "both paths", None: "?"}


def gallery_jobs(cands, img_dir):
    """(cand, which, frame, out_png) for every image of the gallery."""
    jobs = []
    for c in cands:
        f = c["frames"]
        base = os.path.join(img_dir, c["id"])
        if c["role"] in ("F1", "F3"):
            for k in f["isomers"][: (6 if c["role"] == "F1" else 8)]:
                jobs.append((c, "main", k, f"{base}_f{k}.png"))
        elif c["role"] == "F2":
            jobs.append((c, "main", f["constructor"], f"{base}_con.png"))
            jobs.append((c, "main", f["legacy"], f"{base}_ff.png"))
        elif c["role"] == "F5":
            for t in ("manta", "architector", "molsimplify"):
                if t in f:
                    jobs.append((c, "main" if t == "manta" else t, f[t], f"{base}_{t}.png"))
        else:
            jobs.append((c, "main", f["main"], f"{base}_f{f['main']}.png"))
    return jobs


def _render_group(args):
    """All images of one candidate in one process: the first image fixes the polyhedron
    orientation, all share one physical scale (same angstrom per pixel)."""
    group, cfg = args
    import style as S2
    from lib.molecules import radial_extent
    S2.apply_house_style(cfg.get("style"))
    hw = max(radial_extent(c, w, k, cfg) for c, w, k, _ in group) if len(group) > 1 else None
    ref, res = None, []
    for c, which, k, out in group:
        _, kinds, r = molecule_image(c, which, k, out, cfg, kind="gallery", align_ref=ref, return_ref=True,
                                     half_width=hw, trim=hw is None)
        if ref is None:
            ref = r
        res.append((out, dict(kinds)))
    if hw is not None:
        from render.molrender import trim_common
        trim_common([o for o, _ in res])
    return res


def render_gallery_images(cands, cfg, img_dir, workers=8, log=print):
    jobs = gallery_jobs(cands, img_dir)
    os.makedirs(img_dir, exist_ok=True)
    groups = {}
    for j in jobs:
        groups.setdefault(j[0]["id"], []).append(j)
    kinds = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_render_group, [(g, cfg) for g in groups.values()]):
            for out, kd in res:
                kinds[out] = kd
    log(f"  gallery: {len(jobs)} images")
    return jobs, kinds


def _tile(ax, x, y, w, h, c, imgs, kinds):
    P = S.PALETTE
    ax.add_patch(FancyBboxPatch((x + 0.6, y + 0.6), w - 1.2, h - 1.2, boxstyle="round,pad=0,rounding_size=1.2",
                                fc="white", ec=P["rule"], lw=0.5))
    m = c["meta"]
    ax.text(x + 2.2, y + h - 2.2, c["id"], fontsize=7.5, fontweight="bold", va="top", ha="left")
    pcol = {"FFFREI": P["constructor"], "LEGACY": P["legacy"]}.get(m.get("path"), P["ink2"])
    ax.text(x + w - 2.2, y + h - 2.4, PATH_TXT.get(m.get("path"), m.get("path")), fontsize=5.2, va="top", ha="right",
            color="white", bbox=dict(boxstyle="round,pad=0.2,rounding_size=0.3", fc=pcol, ec="none"))
    ax.text(x + 2.2, y + h - 6.4, formula_mathtext(m["formula"], m.get("charge") or 0), fontsize=5.6, va="top")
    ax.text(x + 2.2, y + h - 9.6, m.get("description", ""), fontsize=4.6, va="top", color=P["ink2"],
            wrap=True)
    iy0, iy1 = y + 11.0, y + h - 12.0
    role = c["role"]
    if role in ("F1", "F3"):
        ims = imgs
        ncol = 3 if role == "F1" else 4
        nrow = max(1, (len(ims) + ncol - 1) // ncol)
        cw, ch = (w - 3) / ncol, (iy1 - iy0) / nrow
        for i, p in enumerate(ims):
            r, q = divmod(i, ncol)
            place_image(ax, p, x + 1.5 + q * cw, iy1 - (r + 1) * ch, cw, ch)
        info = (f"isomers counted {m.get('n_isomers_counted')}, realised {m.get('n_isomers_realised')}; "
                f"crystal isomer {'built' if m.get('crystal_isomer_realised') else 'not built' if m.get('crystal_isomer_realised') is False else 'n.d.'}")
    elif role == "F2":
        cw = (w - 3) / 2
        for i, (p, lab, col) in enumerate(zip(imgs, ("constructor", "force-field path"),
                                              (P["constructor"], P["legacy"]))):
            place_image(ax, p, x + 1.5 + i * cw, iy0 + 2.5, cw, iy1 - iy0 - 2.5)
            ax.text(x + 1.5 + i * cw + cw / 2, iy0 + 1.2, lab, fontsize=4.8, ha="center", color=col)
        lc, ll = m["local_defect_atoms_constructor"], m["local_defect_atoms_legacy"]
        info = (f"frames {m['n_frames_constructor']} constructor / {m['n_frames_legacy']} force field; "
                f"median local defects {lc[len(lc) // 2]} vs {ll[len(ll) // 2]}")
    elif role == "F5":
        cw = (w - 3) / 3
        pt = m.get("per_tool", {})
        for i, (p, t) in enumerate(zip(imgs, ("manta", "architector", "molsimplify"))):
            place_image(ax, p, x + 1.5 + i * cw, iy0 + 3.5, cw, iy1 - iy0 - 3.5)
            d = pt.get(t, {})
            col = {"manta": P["constructor"], "architector": P["architector"], "molsimplify": P["molsimplify"]}[t]
            ax.text(x + 1.5 + i * cw + cw / 2, iy0 + 2.4, {"manta": "MANTA", "architector": "Architector",
                                                           "molsimplify": "molSimplify"}[t],
                    fontsize=4.8, ha="center", color=col)
            ax.text(x + 1.5 + i * cw + cw / 2, iy0 + 0.4, f"{d.get('n_hard_frames')}/{d.get('n_frames')} hard",
                    fontsize=4.2, ha="center", color=P["ink2"])
        info = "first emitted frame of each tool; hard = frames with a hard finding / frames"
    else:
        place_image(ax, imgs[0], x + 1.5, iy0, w - 3, iy1 - iy0)
        info = (f"class: {m.get('example_class')}; "
                f"{'constructor' if m.get('path') == 'FFFREI' else 'force-field path'}; "
                f"shown frame without hard finding")
    ax.text(x + 2.2, y + 7.6, info, fontsize=4.2, va="top", color=P["ink2"], wrap=True)
    hard = m.get("weddell_hard")
    nh = m.get("n_hard_frames")
    line = (f"Weddell: {nh}/{m.get('n_frames')} frames hard" if nh is not None else "Weddell: not yet read")
    if hard:
        line += "; shown frame: " + ", ".join(sorted(set(hard)))
        line = line if len(line) < 78 else line[:76] + "\u2026"
    elif hard == []:
        line += "; shown frame clean"
    ax.text(x + 2.2, y + 4.4, line, fontsize=4.2, va="top", color=P["ink2"])
    loc = sorted({k for p in imgs for k in kinds.get(p, {})})
    if loc:
        ax.text(x + 2.2, y + 2.1, "red: " + ", ".join(loc)[:80], fontsize=4.2, va="top", color=P["defect"])


def build_gallery(cands, cfg, out_dir, img_dir, workers=8, log=print):
    S.apply_house_style(cfg.get("style"))
    jobs, kinds = render_gallery_images(cands, cfg, img_dir, workers, log)
    by = {}
    for c, _, _, out in jobs:
        by.setdefault(c["id"], []).append(out)
    os.makedirs(out_dir, exist_ok=True)
    pdf_path = os.path.join(out_dir, "gallery.pdf")
    W, H = 183.0, 247.0
    pngs = []
    with PdfPages(pdf_path) as pdf:
        cols, rows = 3, 4
        for pi, role in enumerate(("F1", "F2", "F3", "F5", "EX"), 1):
            cs_all = [c for c in cands if c["role"] == role]
            chunks = [cs_all[i:i + cols * rows] for i in range(0, len(cs_all), cols * rows)] or [[]]
            for part, cs in enumerate(chunks, 1):     # more than 12 candidates: continued on further pages
                fig = plt.figure(figsize=(W * S.MM, H * S.MM))
                ax = fig.add_axes([0, 0, 1, 1])
                ax.set_xlim(0, W)
                ax.set_ylim(0, H)
                ax.set_aspect("equal")
                ax.axis("off")
                cont = f"  ({part}/{len(chunks)})" if len(chunks) > 1 else ""
                ax.text(6, H - 6, f"Selection gallery  |  {ROLE_TITLES[role]}{cont}", fontsize=8, fontweight="bold",
                        va="top")
                ax.text(6, H - 11, "Write the chosen IDs into figures/figures_config.yaml (block 'selection'); "
                        "per-molecule camera and style go into block 'molecules'. Red halo: geometric localisation "
                        "of a defect on the shown frame.", fontsize=5, va="top", color=S.PALETTE["ink2"])
                if not cs:
                    ax.text(W / 2, H / 2, "no candidates (input data missing)", ha="center", fontsize=7,
                            color=S.PALETTE["ink3"])
                tw, th = (W - 12) / cols, (H - 20) / rows
                for i, c in enumerate(cs):
                    r, q = divmod(i, cols)
                    _tile(ax, 6 + q * tw, H - 16 - (r + 1) * th, tw, th, c, by.get(c["id"], []), kinds)
                pdf.savefig(fig)
                p = os.path.join(out_dir, f"gallery_p{pi}_{role}" + (f"_{part}" if part > 1 else "") + ".png")
                fig.savefig(p, dpi=200)
                pngs.append(p)
                plt.close(fig)
    log(f"  gallery -> {pdf_path}")
    return pdf_path, pngs
