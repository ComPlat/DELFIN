"""Shared context of the figure builders: config, data tables, numbers, candidates, assets."""
from __future__ import annotations

import csv
import json
import os

import style as S
from lib.molecules import molecule_image


def _num(v):
    if v is None or v == "":
        return None
    try:
        f = float(v)
    except ValueError:
        return v
    return int(f) if f.is_integer() and "." not in str(v) else f


class FigContext:
    def __init__(self, cfg, cands, repo):
        self.cfg = cfg
        self.repo = repo
        self.cands = cands
        self.by_id = {c["id"]: c for c in cands}
        self.out_dir = os.path.join(repo, "figures", "main")
        self.asset_dir = os.path.join(repo, "figures", "assets")
        self.numbers = json.load(open(os.path.join(repo, "data", "paper_numbers.json")))
        # curated numbers are read from their own file (as data/numbers_tex.py does), so a new curated
        # entry reaches the figures without re-running the eye reading
        cur = os.path.join(repo, "data", "curated_numbers.json")
        if os.path.exists(cur):
            for k, e in json.load(open(cur)).items():
                if not k.startswith("_"):
                    self.numbers[f"curated.{k}"] = e
        self.provenance = {}
        self._tables = {}
        self._local = {}
        self._overlays = []

    # ---------------------------------------------------------------- data
    def table(self, name):
        """Rows of data/tables/<name>.  Unit of the figures (figures_config.yaml `data_unit`, default
        `molecule`): every pool table that has a per-molecule twin <stem>_per_molecule.csv (same schema,
        each distinct input molecule counted once) is read from the twin; `entry` reads the per-entry
        table.  Tables without a twin (loop record, runtimes, bench comparison) are read as they are."""
        if (self.cfg.get("data_unit") or "molecule") == "molecule" and not name.endswith("_per_molecule.csv"):
            twin = name[:-4] + "_per_molecule.csv"
            if os.path.exists(os.path.join(self.repo, "data", "tables", twin)):
                name = twin
        if name not in self._tables:
            p = os.path.join(self.repo, "data", "tables", name)
            self._tables[name] = [{k: _num(v) for k, v in r.items()} for r in csv.DictReader(open(p))] \
                if os.path.exists(p) else None
        return self._tables[name]

    def unit(self, plural=True):
        """the counting unit of the pool panels: 'molecules' (data_unit: molecule) or 'systems'"""
        u = "molecule" if (self.cfg.get("data_unit") or "molecule") == "molecule" else "system"
        return u + "s" if plural else u

    def num(self, key, default=None):
        e = self.numbers.get(key)
        return default if e is None else e.get("value")

    def fig_cfg(self, fig):
        return (self.cfg.get("figures") or {}).get(fig, {}) or {}

    def render_style(self, fig):
        """Molecule style of a figure: ``figures.<fig>.render`` is a mapping, or the NAME of a shared
        block under ``render`` (e.g. ``publication``), so several figures draw molecules identically."""
        r = self.fig_cfg(fig).get("render", "publication")     # the one default style of every figure
        if isinstance(r, str):
            r = (self.cfg.get("render") or {}).get(r)
        return r

    # ---------------------------------------------------------------- selection
    def pick(self, key, role, n=None):
        """Resolve selection.<key>: an ID, 'auto', or a list of them.  'auto' takes the next
        candidate of the role that is not chosen elsewhere in the same list."""
        sel = (self.cfg.get("selection") or {}).get(key, "auto")
        if isinstance(sel, dict) and sel.get("local"):
            c = self.local(sel, key)
            self.provenance[key] = dict(id=c["id"], local=os.path.relpath(c["archive"], self.repo))
            return c
        pool = [c for c in self.cands if c["role"] == role]
        if isinstance(sel, list):
            chosen, used = [], set(x for x in sel if isinstance(x, str) and x != "auto")
            it = iter([c for c in pool if c["id"] not in used])
            for x in sel[: n or len(sel)]:
                if isinstance(x, dict):
                    c = self.local(x, key)
                elif x == "auto":
                    c = next(it, None)
                else:
                    c = self.by_id.get(x)
                if c is not None:
                    chosen.append(c)
            self.provenance[key] = [c["id"] for c in chosen]
            return chosen
        c = pool[0] if sel == "auto" and pool else self.by_id.get(sel)
        self.provenance[key] = c["id"] if c else None
        return c

    def local(self, spec, key="local"):
        """Local candidate (directory of frames + SMILES file; see candidates.local_candidate), cached."""
        from lib.candidates import local_candidate
        ck = json.dumps(spec, sort_keys=True, default=str)
        if ck not in self._local:
            self._local[ck] = local_candidate(spec, self.repo, self.cfg, key=key)
        return self._local[ck]

    def smiles_of_candidate(self, cand):
        """SMILES of a candidate: its own for a local candidate, else from the private pool (used
        only to draw its Lewis structure)."""
        if cand.get("smiles"):
            return cand["smiles"]
        P = self.cfg["paths"]
        with open(os.path.join(P["results"], P["pool"])) as fh:
            for ln in fh:
                if ln.startswith(cand["refcode"] + "|"):
                    return ln.split("|", 1)[1].strip()
        return None

    # ---------------------------------------------------------------- molecules
    def asset(self, fig, name, cand, which, k, **kw):
        out = os.path.join(self.asset_dir, fig, f"{name}.png")
        kw.setdefault("style_override", self.render_style(fig))     # figures.<fig>.render
        res = molecule_image(cand, which, k, out, self.cfg, kind="figure", **kw)
        self.provenance.setdefault("assets", {})[f"{fig}/{name}.png"] = dict(candidate=cand["id"], which=which,
                                                                          frame=int(k))
        return res

    def render_set(self, fig, items, highlight=None, align=True, trim="common"):
        """Render several frames as one series: polyhedron aligned to the first frame, one physical
        scale, one common crop.  items = [(cand, which, frame, asset_name)] -> [(png, kinds)].
        ``trim='each'`` crops every image to its own content instead; the pixel scale stays common,
        so place the set with ``lib.molecules.place_images_common_scale``."""
        from lib.molecules import radial_extent
        from render.molrender import trim_common, trim_png
        if not items:
            return []
        hw = max(radial_extent(c, w, k, self.cfg, heavy_only=trim != "each") for c, w, k, _ in items)
        ref, out = None, []
        for c, w, k, name in items:
            png, kinds, r = self.asset(fig, name, c, w, k, align_ref=ref if align else None, return_ref=True,
                                       half_width=hw, trim=False, highlight=highlight)
            if ref is None:
                ref = r
            out.append((png, kinds))
        if trim == "each":
            for p, _ in out:
                trim_png(p, pad_px=4)
        else:
            trim_common([p for p, _ in out])
        return out

    def scene_set(self, fig, items, highlight=None, align=False):
        """Vector counterpart of :meth:`render_set`: items = [(cand, which, frame, name)] -> scenes
        (``render.molrender.vector_scene``), orientation and style as for the raster images.
        ``align=True``: every frame is superimposed on the metal and donor directions of the FIRST
        item (element-preserving), so a series shares one orientation of the coordination polyhedron."""
        from lib.molecules import molecule_scene
        out, ref = [], None
        for it in items:
            c, w, k, name = it[:4]
            xr = it[4] if len(it) > 4 else None             # optional extra screen rotation (x, y, z) deg
            # highlight may be one setting for all items or {item name: atom list} (30.11.2026, Fig. 3a)
            hl = highlight.get(name, "none") if isinstance(highlight, dict) else highlight
            so_ = self.render_style(fig)
            if isinstance(hl, dict):                         # {hard: [...], extra: [...]}: two markings
                so_ = dict(so_ or {}, halo2_atoms=list(hl.get("extra") or []))
                hl = hl.get("hard") or "none"
            sc, r = molecule_scene(c, w, k, self.cfg, highlight=hl, style_override=so_,
                                   align_ref=ref if align else None, return_ref=True, extra_rotate=xr)
            if ref is None:
                ref = r
            out.append(sc)
            rec = dict(candidate=c["id"], which=w, frame=int(k))
            if c.get("build_frame") is not None:     # local export of a pool frame: its index in the build
                rec.update(local=os.path.relpath(c["archive"], self.repo), build_frame=int(c["build_frame"]))
            self.provenance.setdefault("assets", {})[f"{fig}/{name} (vector)"] = rec
        return out

    # ---------------------------------------------------------------- vector artwork (SVG)
    def place_svg(self, ax, svg, x, y, w, h):
        """Place an SVG drawing (e.g. a hand-drawn Lewis structure) into the data rectangle
        (x, y, w, h) in mm, aspect kept, centred.  It stays VECTOR: the PDF receives the drawing as
        a merged vector page (cairosvg -> pypdf), the SVG output receives it inline; only the PNG
        preview gets a raster copy (rendered at the PNG dpi).  Returns the placed rectangle."""
        import re
        txt = open(svg).read()
        vb = re.search(r'viewBox="([-\d.\s]+)"', txt)
        vw, vh = (float(v) for v in vb.group(1).split()[2:4])
        s = min(w / vw, h / vh)
        dw, dh = vw * s, vh * s
        rect = (x + (w - dw) / 2, y + (h - dh) / 2, dw, dh)
        self._overlays.append(dict(svg=svg, rect=rect, ax=ax))
        return rect

    # ---------------------------------------------------------------- output
    def save(self, fig, name, image_dpi=None, origin=(0.0, 0.0), close=True):
        """``image_dpi``: resolution at which placed bitmaps (molecules) are embedded in PDF/SVG
        (default: the PNG dpi).  SVG overlays (see :meth:`place_svg`) are merged as vector.
        ``origin``: data point (mm) at the lower-left corner of a figure cropped by xlim/ylim (overlays are
        shifted by it in PDF and SVG); ``close=False`` keeps the figure open for a further crop."""
        ox, oy = origin
        st = self.cfg.get("style") or {}
        fmts = tuple(st.get("formats", ("pdf", "png", "svg")))
        dpi = int(st.get("dpi", 600))
        ovl, self._overlays = self._overlays, []
        if not ovl:
            return S.save_all_formats(fig, self.out_dir, name, formats=fmts, dpi=dpi, vector_dpi=image_dpi, close=close)
        import cairosvg
        from PIL import Image
        import io
        W_mm, H_mm = (v / S.MM for v in fig.get_size_inches())
        vec = [f for f in fmts if f != "png"]
        out = S.save_all_formats(fig, self.out_dir, name, formats=vec, dpi=dpi, vector_dpi=image_dpi, close=False)
        if "png" in fmts:                       # raster copy only for the PNG preview
            for o in ovl:
                x, y, w, h = o["rect"]
                png = cairosvg.svg2png(url=o["svg"], output_width=int(round(w / 25.4 * dpi * 2)))
                o["ax"].imshow(__import__("numpy").asarray(Image.open(io.BytesIO(png)).convert("RGBA")),
                               extent=(x, x + w, y, y + h), interpolation="antialiased", zorder=5)
            out += S.save_all_formats(fig, self.out_dir, name, formats=("png",), dpi=dpi, close=close)
        else:
            import matplotlib.pyplot as plt
            if close:
                plt.close(fig)
        pt = 72.0 / 25.4
        for p in out:
            if p.endswith(".pdf"):
                from pypdf import PdfReader, PdfWriter, Transformation
                page = PdfReader(p).pages[0]
                for o in ovl:
                    x, y, w, h = o["rect"]
                    sp = PdfReader(io.BytesIO(cairosvg.svg2pdf(url=o["svg"]))).pages[0]
                    sw = float(sp.mediabox.width)
                    k = w * pt / sw
                    page.merge_transformed_page(sp, Transformation().scale(k, k).translate((x - ox) * pt, (y - oy) * pt))
                wr = PdfWriter()
                wr.add_page(page)
                with open(p, "wb") as fh:
                    wr.write(fh)
            elif p.endswith(".svg"):
                doc = open(p).read()
                ins = []
                for o in ovl:
                    x, y, w, h = o["rect"]
                    src = open(o["svg"]).read()
                    body = src[src.index(">", src.index("<svg")) + 1: src.rindex("</svg>")]
                    vb = __import__("re").search(r'viewBox="([-\d.\s]+)"', src).group(1)
                    ins.append(f'<svg x="{(x - ox) * pt:.3f}" y="{(H_mm - (y - oy) - h) * pt:.3f}" width="{w * pt:.3f}" '
                               f'height="{h * pt:.3f}" viewBox="{vb}" preserveAspectRatio="xMidYMid meet">'
                               f'{body}</svg>')
                i = doc.rindex("</svg>")
                open(p, "w").write(doc[:i] + "".join(ins) + doc[i:])
        return out
