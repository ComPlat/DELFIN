"""Glue between candidates, per-molecule overrides of the config and the renderer.

``molecule_image(cand, which, k, out_png, cfg, kind)`` loads frame k of the candidate's archive
(or of a competitor's archive), orients it, applies the overrides of ``molecules.<ID>`` from the
config (rotation, hydrogens, highlight), renders a transparent PNG and returns its path together
with the localised defect kinds.
"""
from __future__ import annotations

import os

import numpy as np

from lib.chem import smiles_metal_bonds
from render.molrender import (METALS, align_donors, donor_labels, donor_vectors, load_xyz_frames, localise_defects,
                              orient_axial_unique, orient_chelate_propeller, orient_molecule, perceive_bonds,
                              render_molecule, rotate_xyz,
                              trim_png)

_FRAME_CACHE = {}


def _cached_frames(path):
    if path not in _FRAME_CACHE:
        _FRAME_CACHE[path] = load_xyz_frames(path)
    return _FRAME_CACHE[path]


def archive_for(cand, which, cfg):
    """Archive file of the candidate for 'which' ('main' or a tool name)."""
    if which in ("architector", "molsimplify"):
        return os.path.join(cfg["paths"]["bench_dir"], f"archive_bench_{which}", cand["refcode"] + ".xyz")
    if which == "mace":
        return os.path.join(cfg["paths"]["results"], cfg["paths"].get("mace_archive", "archive_bench_mace"),
                            cand["refcode"] + ".xyz")
    return os.path.join(cand["archive"], cand["refcode"] + ".xyz")


def frame_of(cand, which, k, cfg):
    """Frame k of a candidate: one file per frame for a local candidate, else frame k of the
    multi-frame archive file."""
    if cand.get("tool_files") and which in cand["tool_files"]:      # local candidate, one file per tool
        return _cached_frames(cand["tool_files"][which])[k]
    if cand.get("frame_files") and which == "main":
        return _cached_frames(cand["frame_files"][k])[0]
    return _cached_frames(archive_for(cand, which, cfg))[k]


def molecule_image(cand, which, k, out_png, cfg, kind="figure", highlight=None, extra_rotate=None, align_ref=None,
                   return_ref=False, half_width=None, trim=True, style_override=None):
    """Render frame k.  ``align_ref`` (donor unit vectors of a reference frame) puts the polyhedron
    in the reference orientation, so isomers of one system share one camera; with
    ``return_ref`` the donor vectors of this frame (before the user rotation) are returned too.
    A camera rule ``view`` (candidate or ``molecules.<ID>``) replaces both: every frame is oriented
    by the same rule of its own donor set, so mirror images appear reflected (see
    ``render.molrender.orient_chelate_propeller``).  ``style_override`` (e.g. ``figures.<fig>.render``)
    is applied on top of ``render.<kind>``."""
    sym, X, bonds, st, ha, hb, ref, loc = prepare_molecule(cand, which, k, cfg, kind, highlight, extra_rotate,
                                                           align_ref, half_width, style_override)
    render_molecule(sym, X, bonds, out_png, st, ha, hb)
    key = open(out_png + ".key").read()
    tmark = out_png + ".trim"
    if trim and not (os.path.exists(tmark) and open(tmark).read() == key):
        trim_png(out_png, pad_px=int(st.get("width_px", 1400) * 0.01) + 4)
        open(tmark, "w").write(key)
    if return_ref:
        return out_png, loc["kinds"], ref
    return out_png, loc["kinds"]


def molecule_scene(cand, which, k, cfg, kind="figure", highlight=None, style_override=None, align_ref=None,
                   return_ref=False, extra_rotate=None):
    """The same frame, orientation and style as :func:`molecule_image`, as a vector scene
    (``render.molrender.vector_scene``) to be drawn with ``place_scenes_common_scale``.
    ``align_ref``/``return_ref`` as in :func:`molecule_image` (polyhedron of a reference frame)."""
    from render.molrender import vector_scene
    sym, X, bonds, st, ha, hb, ref, loc = prepare_molecule(cand, which, k, cfg, kind, highlight, extra_rotate, align_ref,
                                                           None, style_override)
    sc = vector_scene(sym, X, bonds, st, ha)
    return (sc, ref) if return_ref else sc


def place_scenes_common_scale(ax, scenes, cells, pad=0.0, zorder=5):
    """Vector counterpart of :func:`place_images_common_scale`: one physical scale for all scenes
    (the largest at which each fits its cell minus ``pad``), each centred in its cell."""
    from render.molrender import draw_vector_scene
    ext = [s["extent"] for s in scenes]
    sc = min(min((w - 2 * pad) / (e[1] - e[0]), (h - 2 * pad) / (e[3] - e[2])) for e, (x, y, w, h) in zip(ext, cells))
    out = []
    for s, e, (x, y, w, h) in zip(scenes, ext, cells):
        dw, dh = (e[1] - e[0]) * sc, (e[3] - e[2]) * sc
        o = (x + (w - dw) / 2, y + (h - dh) / 2)
        draw_vector_scene(ax, s, o, sc, zorder=zorder)
        out.append((o[0], o[1], dw, dh))
    return sc, out


def prepare_molecule(cand, which, k, cfg, kind="figure", highlight=None, extra_rotate=None, align_ref=None,
                     half_width=None, style_override=None):
    """Load, orient and style frame k (shared by the raster and the vector renderer).
    Returns (symbols, X, bonds, style, highlight_atoms, highlight_bonds, donor_ref, localisation)."""
    ov = (cfg.get("molecules") or {}).get(cand["id"], {}) or {}
    fr = frame_of(cand, which, k, cfg)
    sym = fr["symbols"]
    rot = list(ov.get("rotate") or (0, 0, 0))
    if extra_rotate:
        rot = [a + b for a, b in zip(rot, extra_rotate)]
    X = orient_molecule(sym, fr["xyz"], rotate=None)
    bonds = perceive_bonds(sym, X, cn=(cand.get("meta") or {}).get("cn"))
    ml = smiles_metal_bonds(candidate_smiles(cand, cfg), sym, X, bonds)      # M-L bonds of the Lewis structure
    if ml is not None:
        bonds = [b for b in bonds if sym[b[0]] not in METALS and sym[b[1]] not in METALS] + ml
    view = ov.get("view") or cand.get("view") or {}
    rule = {"chelate_propeller": orient_chelate_propeller, "axial_unique": orient_axial_unique}.get(view.get("orient"))
    Xv = rule(sym, X, bonds) if rule else None
    if Xv is not None:
        X = Xv
    elif align_ref is not None:
        X = align_donors(sym, X, bonds, align_ref)
    ref = (donor_vectors(sym, X, bonds), *donor_labels(sym, bonds))    # vectors, elements, ligand ids
    X = rotate_xyz(X, rot)
    loc = localise_defects(sym, X, bonds, **(cfg["render"].get("defect_localisation") or {}))
    hl = highlight if highlight is not None else ov.get("highlight", "auto")
    if hl == "auto":
        ha, hb = loc["atoms"], loc["bonds"]
    elif hl in (None, "none", False):
        ha, hb = set(), set()
    else:
        ha, hb = set(int(i) for i in hl), set()
    st = dict(cfg["render"].get(kind) or {})
    st.update(style_override or {})
    st["element_colours"] = {**(cfg["render"].get("element_colours") or {}),
                             **((style_override or {}).get("element_colours") or {})}
    st["defect_colour"] = cfg["style"]["palette"].get("defect", "#E8112D")
    if ov.get("hydrogens"):
        st["hydrogens"] = ov["hydrogens"]
    if half_width:
        st["half_width"] = half_width
    if ov.get("half_width"):
        st["half_width"] = ov["half_width"]
    return sym, X, bonds, st, ha, hb, ref, loc


_POOL_SMILES = {}


def candidate_smiles(cand, cfg):
    """SMILES of a candidate: its own (local candidate) or the private pool's (read once, cached);
    used only to take the metal-ligand bonds from the graph."""
    if cand.get("smiles"):
        return cand["smiles"]
    rc = cand.get("refcode")
    P = cfg.get("paths") or {}
    if not rc or not P.get("pool"):
        return None
    if not _POOL_SMILES:
        path = P["pool"] if os.path.isabs(P["pool"]) else os.path.join(P["results"], P["pool"])
        with open(path) as fh:
            for ln in fh:
                if "|" in ln:
                    k, v = ln.strip().split("|", 1)
                    _POOL_SMILES[k.strip()] = v.strip()
    return _POOL_SMILES.get(rc)


def place_image(ax, png, x, y, w, h, anchor="C", zorder=5):
    """Draw a PNG into the data rectangle (x, y, w, h) of ``ax`` keeping its aspect ratio."""
    from PIL import Image
    im = np.asarray(Image.open(png))
    ih, iw = im.shape[:2]
    s = min(w / iw, h / ih)
    dw, dh = iw * s, ih * s
    x0 = x + (w - dw) / 2 if anchor in ("C", "N", "S") else (x if "W" in anchor else x + w - dw)
    y0 = y + (h - dh) / 2 if anchor in ("C", "E", "W") else (y + h - dh if "N" in anchor else y)
    ax.imshow(im, extent=(x0, x0 + dw, y0, y0 + dh), interpolation="lanczos", zorder=zorder)
    return (x0, y0, dw, dh)


def place_images_common_scale(ax, pngs, cells, pad=0.0, zorder=5):
    """Place a series of images (rendered at ONE pixel scale, each cropped to its content) into
    their cells (x, y, w, h) with ONE common physical scale: the largest scale at which every image
    fits its cell minus ``pad`` on every side; each image centred in its cell.  Returns the rects."""
    from PIL import Image
    ims = [np.asarray(Image.open(p)) for p in pngs]
    s = min(min((w - 2 * pad) / im.shape[1], (h - 2 * pad) / im.shape[0]) for im, (x, y, w, h) in zip(ims, cells))
    out = []
    for im, (x, y, w, h) in zip(ims, cells):
        dw, dh = im.shape[1] * s, im.shape[0] * s
        x0, y0 = x + (w - dw) / 2, y + (h - dh) / 2
        ax.imshow(im, extent=(x0, x0 + dw, y0, y0 + dh), interpolation="lanczos", zorder=zorder)
        out.append((x0, y0, dw, dh))
    return out


def radial_extent(cand, which, k, cfg, margin=1.1, heavy_only=True):
    """Largest metal-atom distance of frame k (+ margin, angstrom); rotation invariant, so a set of
    frames rendered with the maximum as half-width shares one physical scale."""
    from render.molrender import metal_index
    fr = frame_of(cand, which, k, cfg)
    X = fr["xyz"]
    keep = [i for i, s in enumerate(fr["symbols"]) if not heavy_only or s != "H"]
    mi = metal_index(fr["symbols"])
    c = X[mi] if mi is not None else X.mean(0)
    return float(np.linalg.norm(X[keep] - c, axis=1).max()) + margin
