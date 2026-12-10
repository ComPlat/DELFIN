#!/usr/bin/env python3
"""build_paper_data.py -- the ONE generator for every number and main figure of the paper.

Reads one eye reading of a pool (rows file), its absolute hard-finding class table
(realitygap file), the builder classification of the SAME archive, and a pool file,
and writes

    data/paper_numbers.json        every quoted number with definition + source file name
    data/tables/*.csv              aggregates only (no refcodes, no coordinates)
    figures/new/*.pdf|*.png        main figure set (vector PDF + 300 dpi PNG)

Per-refcode intermediates (licence: CCDC-derived) go ONLY to --private-dir, never into
this repository.  A licence guard scans every text output for pool refcodes and aborts.

Usage (current champion reading, EYE24):

    python data/build_paper_data.py \
        --rows       .../results/rows_RV12_pcmbid6k_off.json \
        --realitygap .../results/realitygap_RV12_pcmbid6k_off.txt \
        --builder    .../results/archive_pcmbid6k_off \
        --pool       .../results/pool_6000.txt \
        --eye-version EYE24

--builder accepts either a bauer_frames_*.json (harness/builder_per_frame_classification.py)
or the archive directory itself; a directory is classified with the harness probe and the
result cached in --private-dir.

--landings takes a JSON list of {"label", "rows", "series"} for the landing trajectory;
without it the built-in PRELIMINARY list (mixed eye versions) is used.

Every run also writes data/numbers.tex (one LaTeX key per number, see numbers_tex.py).
`--numbers-only` rewrites only data/numbers.tex from the existing paper_numbers.json and
curated_numbers.json (no eye reading, no figures): `make numbers`.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import csv
import datetime as _dt
import json
import os
import re
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == "__main__" and "--numbers-only" in sys.argv[1:]:
    # convert the existing paper_numbers.json + curated_numbers.json into data/numbers.tex,
    # without the eye reading (standard library only, no numpy/matplotlib needed)
    import numbers_tex
    sys.exit(numbers_tex.main())

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
MANTA = _paper_path("MANTA2", workspace=True)
RES = os.path.join(MANTA, "results")

# ----------------------------------------------------------------------------- style
# Okabe-Ito (colour-blind safe).  Builder path colours are fixed by ENTITY, never by rank.
C_FF = "#0072B2"      # force-field-free constructor
C_LG = "#D55E00"      # legacy force-field path
C_ALL = "#404040"     # all systems (neutral ink)
C_XTAL = "#000000"    # clean-crystal floor (reference marker, not a series hue)
C_MISS = "#BBBBBB"    # not determinable
PATH_NAME = {"FFFREI": "FF-free constructor", "LEGACY": "legacy FF path", "ALL": "all systems"}
PATH_COL = {"FFFREI": C_FF, "LEGACY": C_LG, "ALL": C_ALL}
PATH_KEY = {"FFFREI": "ffree", "LEGACY": "legacy", "ALL": "all"}

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.grid": False, "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})

# same list as harness/builder_per_frame_classification.py (the builder probe)
METALS = set(
    "Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge Rb Sr Y Zr Nb Mo Tc Ru Rh "
    "Pd Ag Cd In Sn Sb Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os "
    "Ir Pt Au Hg Tl Pb Bi Po Th U Np Pu Am".split())


# ----------------------------------------------------------------------------- numbers registry
class Numbers:
    def __init__(self):
        self.d = {}

    def put(self, key, value, definition, source, **extra):
        if isinstance(value, np.floating):
            value = float(value)
        if isinstance(value, np.integer):
            value = int(value)
        if isinstance(value, float):
            value = round(value, 6)
        e = {"value": value, "definition": definition, "source": source}
        e.update(extra)
        self.d[key] = e


def frac(a, b):
    return (a / b) if b else None


def pct(x):
    return None if x is None else round(100.0 * x, 3)


# ----------------------------------------------------------------------------- inputs
def read_pool_smiles(path):
    pool = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if "|" in line:
                rc, smi = line.split("|", 1)
                pool[rc.strip()] = smi.strip()
    return pool


def load_rows(path):
    rows = json.load(open(path))
    if isinstance(rows, dict):
        rows = list(rows.values())
    return rows


def parse_realitygap(path):
    """header dict + list of class dicts (type, frames, ours, crystal, gap, mass)."""
    head, classes, limited = {}, [], []
    rx_head = re.compile(r"(\d+) systems, (\d+) frames vs (\d+) clean crystals")
    rx_hard = re.compile(r"HARD finding: (\d+)/(\d+) \(([\d.]+) %\)")
    rx_cls = re.compile(r"^\[reality\]\s+(\S+)\s+(\d+)\s+([\d.]+)%\s+([\d.]+)%\s+([+-][\d.]+)%\s+([\d.]+)")
    for line in open(path):
        m = rx_head.search(line)
        if m:
            head.update(n_systems=int(m.group(1)), n_frames=int(m.group(2)), n_crystals=int(m.group(3)))
        m = rx_hard.search(line)
        if m:
            head.update(n_hard_frames=int(m.group(1)), hard_frac=float(m.group(3)) / 100)
        m = rx_cls.match(line.strip())
        if m:
            classes.append(dict(type=m.group(1), frames=int(m.group(2)), ours=float(m.group(3)) / 100,
                                crystal=float(m.group(4)) / 100, gap=float(m.group(5)) / 100,
                                mass=float(m.group(6))))
        if "detector-limited" in line:
            limited = [t.strip() for t in line.split(":", 2)[-1].split(",") if t.strip()]
    return head, classes, limited


def load_builder(arg, private_dir):
    """{refcode: 'FFFREI'|'LEGACY'}, source name, n mixed systems, raw dict."""
    if os.path.isdir(arg):
        name = os.path.basename(arg.rstrip("/"))
        cache = os.path.join(private_dir, f"bauer_frames_{name}.json")
        if not os.path.exists(cache) or os.path.getmtime(cache) < os.path.getmtime(arg):
            sys.path.insert(0, os.path.join(MANTA, "harness"))
            from builder_per_frame_classification import _eine_datei  # read-only probe, same as the harness
            from concurrent.futures import ProcessPoolExecutor
            files = sorted(f for f in os.listdir(arg) if f.endswith(".xyz"))
            out = {}
            with ProcessPoolExecutor(max_workers=16) as ex:
                for fn, r in zip(files, ex.map(_eine_datei, (os.path.join(arg, f) for f in files), chunksize=64)):
                    if r is None:
                        continue
                    n, fl, fm, fb, lb, erst = r
                    out[fn[:-4]] = {"n": n, "ff_lab": fl, "ff_m0": fm, "ff_beide": fb,
                                    "lg_beide": lb, "erst": erst}
            json.dump(out, open(cache, "w"))
        B = json.load(open(cache))
        src = name + " (classified with the harness probe builder_per_frame_classification.py)"
    else:
        B = json.load(open(arg))
        src = os.path.basename(arg)
    mixed = sum(1 for v in B.values() if 0 < v.get("ff_lab", 0) < v.get("n", 0))
    return {k: v["erst"] for k, v in B.items()}, src, mixed, B


# ----------------------------------------------------------------------------- SMILES classes
def smiles_class(smi):
    """Structural class from the SMILES graph only (independent of build and eye)."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return dict(n_metal=None, hapto=None, cn=None, max_dent=None, cls="unparsed", dent_cls=None)
    met = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in METALS]
    metset = set(met)
    n_metal = len(met)
    hapto = False
    for i in met:
        nb = [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in metset]
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                if m.GetBondBetweenAtoms(nb[x], nb[y]) is not None:
                    hapto = True
    cn = None
    if n_metal == 1:
        at = m.GetAtomWithIdx(met[0])
        cn = at.GetDegree() + at.GetNumExplicitHs()
    comp, cid = {}, 0
    for a in m.GetAtoms():
        if a.GetIdx() in metset or a.GetIdx() in comp:
            continue
        stack = [a.GetIdx()]
        comp[a.GetIdx()] = cid
        while stack:
            x = stack.pop()
            for n in m.GetAtomWithIdx(x).GetNeighbors():
                j = n.GetIdx()
                if j not in metset and j not in comp:
                    comp[j] = cid
                    stack.append(j)
        cid += 1
    dent = Counter()
    for i in met:
        for n in m.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in comp:
                dent[comp[n.GetIdx()]] += 1
    max_dent = max(dent.values()) if dent else 0
    if n_metal == 0:
        cls = "no metal"
    elif n_metal >= 2:
        cls = "multinuclear"
    elif hapto:
        cls = "hapto (eta)"
    elif cn <= 3:
        cls = "CN <= 3"
    elif cn >= 7:
        cls = "CN >= 7"
    else:
        cls = f"CN {cn}"
    if cls in ("multinuclear", "hapto (eta)", "no metal", "unparsed"):
        dent_cls = None
    elif max_dent <= 1:
        dent_cls = "monodentate only"
    elif max_dent == 2:
        dent_cls = "bidentate"
    elif max_dent == 3:
        dent_cls = "tridentate"
    else:
        dent_cls = "tetradentate+"
    metal = m.GetAtomWithIdx(met[0]).GetSymbol() if n_metal == 1 else None
    return dict(n_metal=n_metal, hapto=hapto, cn=cn, max_dent=max_dent, cls=cls, dent_cls=dent_cls, metal=metal)


CLASS_ORDER = ["CN <= 3", "CN 4", "CN 5", "CN 6", "CN >= 7", "hapto (eta)", "multinuclear"]
DENT_ORDER = ["monodentate only", "bidentate", "tridentate", "tetradentate+"]


# ----------------------------------------------------------------------------- per-system table
def system_table(rows, builder, pool):
    S = []
    for r in rows:
        rc = r.get("refcode")
        read = "n_frames" in r
        smi = pool.get(rc)
        sc = smiles_class(smi) if smi else dict(cls="not in pool", dent_cls=None, n_metal=None, cn=None)
        S.append(dict(
            refcode=rc, path=builder.get(rc), read=read, status=r.get("status"),
            n_frames=r.get("n_frames", 0) if read else 0,
            n_hard=r.get("n_hard_frames", 0) if read else 0,
            valid=bool(r.get("topo_correct_frame")) if read else False,
            fv_types=(r.get("fv_types") or {}) if read else {},
            n_theory=r.get("n_isomers_theory"), n_built=r.get("n_isomers_built"),
            cov=r.get("isomer_coverage_pct"),
            xtal_iso=r.get("ccdc_isomer_realized"), xtal_in_exp=r.get("ccdc_isomer_in_expected"),
            iso_uncertain=r.get("isomer_count_uncertain"),
            cls=sc["cls"], dent_cls=sc.get("dent_cls"), n_metal=sc.get("n_metal"), cn=sc.get("cn"),
            metal=sc.get("metal")))
    return S


def agg(S):
    n = len(S)
    read = [s for s in S if s["read"]]
    nf = sum(s["n_frames"] for s in read)
    nh = sum(s["n_hard"] for s in read)
    clean = sum(1 for s in read if s["n_frames"] > 0 and s["n_hard"] == 0)
    valid = sum(s["valid"] for s in read)          # bool per entry; mean over entries per molecule
    return dict(n_systems=n, n_read=len(read), n_frames=nf, n_hard_frames=nh,
                hard_frame_frac=frac(nh, nf), n_clean=clean,
                clean_share_built=frac(clean, n), clean_share_read=frac(clean, len(read)),
                n_valid=valid, valid_share_read=frac(valid, len(read)))


def boot_ci(S, stat, nboot=2000, seed=12):
    """per-system (cluster) bootstrap 95 % CI."""
    if not S:
        return (None, None)
    rng = np.random.default_rng(seed)
    idx = np.arange(len(S))
    vals = []
    for _ in range(nboot):
        v = stat([S[i] for i in rng.choice(idx, size=len(S), replace=True)])
        if v is not None:
            vals.append(v)
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)))


def st_hard(S):
    return frac(sum(s["n_hard"] for s in S if s["read"]), sum(s["n_frames"] for s in S if s["read"]))


def st_clean(S):
    return frac(sum(1 for s in S if s["read"] and s["n_frames"] > 0 and s["n_hard"] == 0), len(S))


# ----------------------------------------------------------------------------- output helpers
def write_csv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow(["" if v is None else (round(v, 6) if isinstance(v, float) else v) for v in r])


def savefig(fig, outdir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    return [f"figures/new/{name}.pdf", f"figures/new/{name}.png"]


def panel_label(ax, s):
    ax.text(-0.16, 1.05, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def stamp(fig, text):
    fig.text(0.995, -0.01, text, ha="right", va="top", fontsize=5, color="#707070")


def grid_y(ax):
    ax.yaxis.grid(True, color="#E6E6E6", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)


# ----------------------------------------------------------------------------- figure a
def fig_a(S, outdir, eye, src):
    groups = [("FFFREI", [s for s in S if s["path"] == "FFFREI"]),
              ("LEGACY", [s for s in S if s["path"] == "LEGACY"]),
              ("ALL", S)]
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 60 * MM), gridspec_kw={"width_ratios": [1, 1, 1.35]})
    out = {}
    for ax, stat, ylab, key in ((axs[0], st_hard, "frames with >= 1 hard finding (%)", "hard"),
                                (axs[1], st_clean, "systems without any hard frame (%)", "clean")):
        for i, (p, g) in enumerate(groups):
            v = stat(g)
            lo, hi = boot_ci(g, stat)
            out[(key, p)] = (v, lo, hi)
            ax.bar(i, 100 * v, width=0.62, color=PATH_COL[p], edgecolor="white", linewidth=0.8, zorder=2)
            ax.errorbar(i, 100 * v, yerr=[[100 * (v - lo)], [100 * (hi - v)]], fmt="none",
                        ecolor="#202020", elinewidth=0.7, capsize=2, zorder=3)
            ax.text(i, 100 * hi + 1.5, f"{100 * v:.1f}", ha="center", va="bottom", fontsize=6.5)
        ax.set_xticks(range(3))
        ax.set_xticklabels([PATH_NAME[p].replace(" ", "\n", 1) for p, _ in groups])
        ax.set_ylabel(ylab)
        ax.set_ylim(0, 100)
        grid_y(ax)
    for ax, unit, fn in ((axs[0], "frames", lambda g: sum(s["n_frames"] for s in g)),
                         (axs[1], "systems", len)):
        ax.set_xticklabels([f"{PATH_NAME[p].replace(' ', chr(10), 1)}\n"
                            f"{fn(g):,}\n{unit}".replace(",", " ") for p, g in groups], fontsize=6)
    axs[0].set_title("Hard-finding rate per frame")
    axs[1].set_title("Clean systems")
    ax = axs[2]
    for p in ("LEGACY", "FFFREI"):
        g = [s for s in S if s["path"] == p and s["read"] and s["n_frames"] > 0]
        x = np.sort([s["n_hard"] / s["n_frames"] for s in g])
        y = np.arange(1, len(x) + 1) / len(x)
        ax.step(np.r_[0, 100 * x], np.r_[0, 100 * y], where="post", color=PATH_COL[p], linewidth=1.4,
                label=PATH_NAME[p])
    ax.set_xlabel("hard frames per system (%)")
    ax.set_ylabel("cumulative share of eye-read systems (%)")
    ax.set_xlim(-2, 102)
    ax.set_ylim(0, 101)
    grid_y(ax)
    ax.set_title("Per-system distribution")
    ax.legend(loc="lower right")
    for a, l in zip(axs, "abc"):
        panel_label(a, l)
    fig.tight_layout(w_pad=2.2)
    stamp(fig, f"eye {eye} | {src} | error bars: 95 % per-system bootstrap")
    return savefig(fig, outdir, "fig_a_hard_rate_by_builder"), out


# ----------------------------------------------------------------------------- figure b
def fig_b(S, classes, head, outdir, eye, src, top=12):
    cls = sorted(classes, key=lambda c: -c["mass"])[:top]
    fr = {p: sum(s["n_frames"] for s in S if s["path"] == p and s["read"]) for p in ("FFFREI", "LEGACY")}
    cnt = {p: Counter() for p in ("FFFREI", "LEGACY")}
    for s in S:
        if s["path"] in cnt:
            for k, v in s["fv_types"].items():
                cnt[s["path"]][k] += v
    rows = [dict(type=c["type"], ours_all=c["ours"], crystal=c["crystal"], frames_all=c["frames"],
                 ff=frac(cnt["FFFREI"][c["type"]], fr["FFFREI"]), lg=frac(cnt["LEGACY"][c["type"]], fr["LEGACY"]),
                 ff_frames=cnt["FFFREI"][c["type"]], lg_frames=cnt["LEGACY"][c["type"]]) for c in cls]
    fig, ax = plt.subplots(figsize=(120 * MM, 95 * MM))
    y = np.arange(len(rows))[::-1]
    h = 0.26
    ax.barh(y + h, [100 * r["ff"] for r in rows], height=h, color=C_FF, edgecolor="white", linewidth=0.5,
            label=PATH_NAME["FFFREI"], zorder=2)
    ax.barh(y, [100 * r["lg"] for r in rows], height=h, color=C_LG, edgecolor="white", linewidth=0.5,
            label=PATH_NAME["LEGACY"], zorder=2)
    ax.barh(y - h, [100 * r["ours_all"] for r in rows], height=h, color=C_ALL, edgecolor="white",
            linewidth=0.5, label=PATH_NAME["ALL"], zorder=2)
    ax.scatter([100 * r["crystal"] for r in rows], y, marker="|", s=120, color=C_XTAL, linewidths=1.6,
               zorder=4, label=f"clean-crystal floor (n = {head.get('n_crystals')})")
    ax.set_yticks(y)
    ax.set_yticklabels([r["type"].replace("_", " ") for r in rows])
    ax.set_xlabel("frames carrying the finding (%)")
    ax.xaxis.grid(True, color="#E6E6E6", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right")
    ax.set_title(f"Hard-finding classes (top {top} by excess over the crystal floor)")
    fig.tight_layout()
    stamp(fig, f"eye {eye} | {src}")
    return savefig(fig, outdir, "fig_b_hard_classes_vs_crystal"), rows


# ----------------------------------------------------------------------------- figure c
def fig_c(S, outdir, eye, src, cap=12):
    R = [s for s in S if s["read"] and s["n_theory"] is not None and s["n_built"] is not None]
    M = np.zeros((cap + 1, cap + 1), dtype=int)       # [realised, theory]
    for s in R:
        M[min(s["n_built"], cap), min(s["n_theory"], cap)] += 1
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 62 * MM), gridspec_kw={"width_ratios": [1.25, 1, 1.05]})
    ax = axs[0]
    im = ax.imshow(np.ma.masked_where(M == 0, M), origin="lower", cmap="Blues",
                   norm=LogNorm(vmin=1, vmax=max(1, M.max())), interpolation="nearest", aspect="equal")
    ax.plot([-0.5, cap + 0.5], [-0.5, cap + 0.5], color="#606060", linewidth=0.6, linestyle="--")
    tl = [str(i) for i in range(cap)] + [f">={cap}"]
    ax.set_xticks(range(0, cap + 1, 2))
    ax.set_xticklabels(tl[::2])
    ax.set_yticks(range(0, cap + 1, 2))
    ax.set_yticklabels(tl[::2])
    ax.set_xlabel("theoretical isomers (Polya count)")
    ax.set_ylabel("realised isomers (in expected set)")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("systems", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    ax.set_title("Theory vs realised")
    ax = axs[1]
    bins = [("0", lambda c: c == 0), ("1-49", lambda c: 0 < c < 50), ("50-99", lambda c: 50 <= c < 100),
            ("100", lambda c: c >= 100)]
    covtab = {}
    xs = np.arange(len(bins))
    w = 0.38
    for j, p in enumerate(("FFFREI", "LEGACY")):
        g = [s for s in R if s["path"] == p and s["cov"] is not None and s["n_theory"] > 0]
        v = [sum(1 for s in g if f(s["cov"])) for _, f in bins]
        covtab[p] = (v, len(g))
        ax.bar(xs + (j - 0.5) * w, [100 * x / len(g) for x in v], width=w, color=PATH_COL[p],
               edgecolor="white", linewidth=0.6, label=PATH_NAME[p], zorder=2)
    ax.set_xticks(xs)
    ax.set_xticklabels([b for b, _ in bins])
    ax.set_xlabel("isomer coverage per system (%)")
    ax.set_ylabel("systems (%)")
    ax.set_ylim(0, 100)
    grid_y(ax)
    ax.legend(loc="upper left")
    ax.set_title("Coverage of the Polya set")
    ax = axs[2]
    cats = [("realised", True, C_FF), ("not realised", False, C_LG), ("not determinable", None, C_MISS)]
    xt, labels = {}, []
    for i, p in enumerate(("FFFREI", "LEGACY", "ALL")):
        g = [s for s in S if s["read"] and (p == "ALL" or s["path"] == p)]
        left = 0
        xt[p] = {}
        for name, val, col in cats:
            n = sum(1 for s in g if s["xtal_iso"] is val)
            xt[p][name] = n
            w_ = 100 * n / len(g)
            ax.barh(i, w_, left=left, color=col, edgecolor="white", linewidth=0.8, height=0.6,
                    label=name if i == 0 else None)
            if w_ > 7:
                ax.text(left + w_ / 2, i, f"{w_:.0f}", ha="center", va="center", fontsize=6,
                        color="white" if val is not None else "#202020")
            left += w_
        xt[p]["n"] = len(g)
        labels.append(PATH_NAME[p].replace(" ", "\n", 1))
    ax.set_yticks(range(3))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("eye-read systems (%)")
    ax.set_title("Crystal isomer built\n(on a valid frame)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.25), ncol=3, handlelength=1.0, columnspacing=0.8)
    for a, l in zip(axs, "abc"):
        panel_label(a, l)
    fig.tight_layout(w_pad=1.8)
    stamp(fig, f"eye {eye} | {src} | fields n_isomers_theory, n_isomers_built, isomer_coverage_pct, "
               f"ccdc_isomer_realized")
    return savefig(fig, outdir, "fig_c_isomer_coverage"), dict(matrix=M, cov=covtab, xtal=xt, n=len(R))


# ----------------------------------------------------------------------------- figure d
def class_stats(S, key, order):
    out = []
    for c in order:
        for p in ("FFFREI", "LEGACY", "ALL"):
            g = [s for s in S if s[key] == c and (p == "ALL" or s["path"] == p)]
            out.append(dict(cls=c, path=p, **agg(g)))
    return out


def fig_d(S, outdir, eye, src, min_n=10, unit="systems"):
    cs = class_stats(S, "cls", CLASS_ORDER)
    ds = class_stats([s for s in S if s["dent_cls"]], "dent_cls", DENT_ORDER)
    fig, axs = plt.subplots(2, 2, figsize=(180 * MM, 112 * MM), gridspec_kw={"width_ratios": [1, 1]})
    w = 0.27
    for row, (stats, order, ttl) in enumerate(((cs, CLASS_ORDER, "Class (SMILES graph)"),
                                              (ds, DENT_ORDER, "Max. denticity (mononuclear, non-hapto)"))):
        for col, (field, ylab) in enumerate((("hard_frame_frac", "hard frames (%)"),
                                             ("clean_share_built", f"clean {unit} (%)"))):
            ax = axs[row, col]
            xs = np.arange(len(order))
            for j, p in enumerate(("FFFREI", "LEGACY", "ALL")):
                vals, ns = [], []
                for c in order:
                    e = next(x for x in stats if x["cls"] == c and x["path"] == p)
                    ok = e["n_systems"] >= min_n and e[field] is not None
                    vals.append(100 * e[field] if ok else np.nan)
                    ns.append(e["n_systems"])
                ax.bar(xs + (j - 1) * w, vals, width=w, color=PATH_COL[p], edgecolor="white", linewidth=0.5,
                       label=PATH_NAME[p] if (row == 0 and col == 0) else None, zorder=2)
                if p == "ALL":
                    for x, n in zip(xs, ns):
                        ax.text(x, 1.0, f"n={n}", transform=ax.get_xaxis_transform(), ha="center",
                                va="bottom", fontsize=5.2, color="#505050")
            ax.set_xticks(xs)
            ax.set_xticklabels([o.replace(" (eta)", "\n(eta)").replace("only", "\nonly")
                                .replace("multinuclear", "multi-\nnuclear") for o in order], fontsize=6)
            ax.set_ylabel(ylab)
            ax.set_ylim(0, 100)
            grid_y(ax)
            ax.set_title(f"{ttl}: {ylab.split(' (')[0]}", loc="left", pad=10)
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.02))
    for a, l in zip(axs.flat, "abcd"):
        panel_label(a, l)
    fig.tight_layout(h_pad=2.6, w_pad=2.0, rect=(0, 0, 1, 0.96))
    stamp(fig, f"eye {eye} | {src} | bars omitted for groups with < {min_n} {unit}; n = all {unit} of the class")
    return savefig(fig, outdir, "fig_d_structural_classes"), cs, ds


# ----------------------------------------------------------------------------- figure e
# Stage of the champion: L1 pairgate6kv, L2 pairgate70, L3 symmfoldadd6k, L4 hplace6k4, L5 mirrfix6kb
# (register agent_workspace/BAUSTELLEN.md).  An OFF arm is the champion of the PREVIOUS stage.
# Only FULL-POOL readings are used (rows_<label>.json of the original A/Bs hold only the affected
# systems).  Series = the eye reading (RVn revalidation), so points of one series share one eye,
# but the series do not share an eye with each other -> PRELIMINARY / mixed eye versions.
STAGES = ["before L1", "L1", "L2", "L3", "L4", "L5 + later (27.09)"]
DEFAULT_LANDINGS = [
    ("before L1", "rows_RV4_pairgate6kv_off.json", "RV4 reading (18.09)"),
    ("L1", "rows_RV4_pairgate6kv_on.json", "RV4 reading (18.09)"),
    ("L1", "rows_RV4_pairgate70_off.json", "RV4 reading (18.09)"),
    ("L2", "rows_RV4_pairgate70_on.json", "RV4 reading (18.09)"),
    ("L2", "rows_RV4_symmfoldadd6k_off.json", "RV4 reading (18.09)"),
    ("L3", "rows_RV4_symmfoldadd6k_on.json", "RV4 reading (18.09)"),
    ("L1", "rows_RV8_pairgate70_off.json", "RV8 reading (20.09)"),
    ("L2", "rows_RV8_pairgate70_on.json", "RV8 reading (20.09)"),
    ("L2", "rows_RV8_symmfoldadd6k_off.json", "RV8 reading (20.09)"),
    ("L3", "rows_RV8_symmfoldadd6k_on.json", "RV8 reading (20.09)"),
    ("L3", "rows_RV8_hplace6k4_off.json", "RV8 reading (20.09)"),
    ("L4", "rows_RV8_hplace6k4_on.json", "RV8 reading (20.09)"),
    ("L4", "rows_RV10_hplace6k4_on.json", "RV10 reading (ship stand 19.09)"),
    ("L5 + later (27.09)", "rows_RV12_pcmbid6k_off.json", "RV12 reading (EYE24, champion)"),
]


def trajectory_point(path):
    rows = load_rows(path)
    read = [r for r in rows if "n_frames" in r]
    return dict(n_rows=len(rows), n_read=len(read),
                n_frames=sum(r.get("n_frames") or 0 for r in read),
                n_hard_frames=sum(r.get("n_hard_frames") or 0 for r in read),
                n_rows_with_hard_field=sum(1 for r in read if r.get("n_hard_frames") is not None),
                n_clean=sum(1 for r in read if (r.get("n_frames") or 0) > 0 and r.get("n_hard_frames") == 0),
                n_valid=sum(1 for r in read if r.get("topo_correct_frame")))


def fig_e(landings, outdir, eye):
    """landings: list of (stage label, rows file, series).  Stages are ordered by STAGES, unknown
    labels are appended in order of appearance."""
    pts = []
    for label, path, series in landings:
        p = path if os.path.isabs(path) else os.path.join(RES, path)
        d = dict(label=label, rows=os.path.basename(p), series=series, missing=not os.path.exists(p))
        if not d["missing"]:
            d.update(trajectory_point(p))
        pts.append(d)
    order = [s for s in STAGES if any(d["label"] == s for d in pts)]
    series = []
    for d in pts:
        if d["label"] not in order:
            order.append(d["label"])
        if d["series"] not in series:
            series.append(d["series"])
    cols = ["#56B4E9", C_FF, "#009E73", C_ALL, C_LG]
    marks = ["o", "s", "^", "D", "v"]
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 64 * MM))
    for ax, key, ttl in ((axs[0], "n_hard_frames", "hard frames (absolute)"),
                         (axs[1], "n_clean", "clean systems (absolute)"),
                         (axs[2], "n_valid", "systems with a valid frame")):
        for k, sname in enumerate(series):
            ds = [d for d in pts if d["series"] == sname and not d["missing"]]
            off = (k - (len(series) - 1) / 2) * 0.08
            seen = Counter()
            xs = []
            for d in ds:
                x = order.index(d["label"])
                xs.append(x + off + 0.12 * seen[x])
                seen[x] += 1
            ax.plot(xs, [d[key] for d in ds], marker=marks[k % 5], color=cols[k % 5], linewidth=1.0,
                    markersize=3.8, label=sname)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, rotation=35, ha="right", fontsize=6)
        ax.set_title(ttl)
        grid_y(ax)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=len(series),
               bbox_to_anchor=(0.5, 1.0), fontsize=6)
    for a, l in zip(axs, "abc"):
        panel_label(a, l)
    fig.suptitle("historical record - each series read by the eye version of its time; built-set sizes differ",
                 fontsize=7.5, color="#555555", y=1.08)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    stamp(fig, f"reference eye {eye}; within a stage, the off arm of the next landing is drawn right of the on arm")
    return savefig(fig, outdir, "fig_e_landing_trajectory_PRELIMINARY_mixed_eye"), pts



# ----------------------------------------------------------------------------- main-figure tables
# Aggregates for the main figure set (figures/make_main_figures.py).  Tables only, no plotting:
# the figures read data/tables/*.csv and paper_numbers.json.
BENCH = os.path.join(MANTA, "bench_competitors")


def _boot_np(nf, nh, clean, nboot=2000, seed=12):
    """Vectorised per-system (cluster) bootstrap of the hard-frame fraction and the clean share."""
    n = len(nf)
    if n == 0:
        return (None, None), (None, None)
    rng = np.random.default_rng(seed)
    hs, cs = [], []
    while len(hs) < nboot:
        k = min(250, nboot - len(hs))
        idx = rng.integers(0, n, size=(k, n))
        f = nf[idx].sum(1)
        hs.extend((nh[idx].sum(1) / np.where(f > 0, f, 1)).tolist())
        cs.extend(clean[idx].mean(1).tolist())

    def q(v):
        return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
    return q(hs), q(cs)


def tables_classes_ci(S, tdir, suffix=""):
    """Hard-frame fraction and clean share with 95 % per-system bootstrap CI, per class and path.
    suffix "_per_molecule": S is the per-molecule table (one record per distinct molecule)."""
    out = []
    for key, order, nm in (("cls", CLASS_ORDER, "structural class"), ("dent_cls", DENT_ORDER, "max. denticity")):
        for c in order:
            for p in ("FFFREI", "LEGACY", "ALL"):
                g = [s for s in S if s[key] == c and (p == "ALL" or s["path"] == p)]
                if len(g) < 10:
                    out.append([nm, c, PATH_NAME[p], len(g)] + [None] * 6)
                    continue
                nf = np.array([s["n_frames"] if s["read"] else 0 for s in g], float)
                nh = np.array([s["n_hard"] if s["read"] else 0 for s in g], float)
                cl = np.array([1.0 if (s["read"] and s["n_frames"] > 0 and s["n_hard"] == 0) else 0.0 for s in g])
                (hlo, hhi), (clo, chi) = _boot_np(nf, nh, cl)
                out.append([nm, c, PATH_NAME[p], len(g), pct(st_hard(g)), pct(hlo), pct(hhi),
                            pct(st_clean(g)), pct(clo), pct(chi)])
    write_csv(os.path.join(tdir, f"class_hard_clean_ci{suffix}.csv"),
              ["grouping", "class", "builder_path", "n_systems", "hard_frame_pct", "hard_ci_lo", "hard_ci_hi",
               "clean_system_pct_built", "clean_ci_lo", "clean_ci_hi"], out)
    return out


def _xtal_parts(g):
    """(realised, not realised, not determinable) over records g; a per-molecule record carries the mean
    over its entries (xtal_iso_frac), a per-entry record the boolean xtal_iso."""
    r = nr = nd = 0.0
    for s in g:
        v = s["xtal_iso_frac"] if "xtal_iso_frac" in s else (None if s["xtal_iso"] is None else float(bool(s["xtal_iso"])))
        if v is None:
            nd += 1
        else:
            r += v
            nr += 1 - v

    def n_(x):
        return int(round(x)) if abs(x - round(x)) < 1e-9 else round(x, 3)
    return n_(r), n_(nr), int(nd)


def isomer_matrix(S, cap=12):
    """[realised, counted] system counts, both capped at `cap` (read systems with both counts)."""
    M = np.zeros((cap + 1, cap + 1), dtype=int)
    for s in S:
        if s["read"] and s["n_theory"] is not None and s["n_built"] is not None:
            M[min(s["n_built"], cap), min(s["n_theory"], cap)] += 1
    return M


def write_isomer_matrix(M, path):
    cap = M.shape[0] - 1
    write_csv(path, ["n_realised_by_n_theory"] + [str(i) if i < cap else f">={cap}" for i in range(cap + 1)],
              [[str(b) if b < cap else f">={cap}"] + [int(x) for x in M[b]] for b in range(cap + 1)])


def tables_isomers(S, tdir, suffix=""):
    """Counted vs realised isomers per path, and crystal isomer realised per structural class and path."""
    rows = []
    for p in ("FFFREI", "LEGACY", "ALL"):
        g = [s for s in S if s["read"] and (p == "ALL" or s["path"] == p) and s["n_theory"] and s["n_built"] is not None]
        th = sum(s["n_theory"] for s in g)
        re_ = sum(min(s["n_built"], s["n_theory"]) for s in g)
        rows.append([PATH_NAME[p], len(g), th, re_, pct(frac(re_, th)),
                     sum(1 for s in g if s["n_built"] >= s["n_theory"]), sum(1 for s in g if s["n_built"] == 0)])
    write_csv(os.path.join(tdir, f"isomers_by_path{suffix}.csv"),
              ["builder_path", "n_systems_with_count", "sum_counted", "sum_realised", "pooled_realised_pct",
               "n_full_coverage", "n_zero_coverage"], rows)
    xr = []
    for c in CLASS_ORDER:
        for p in ("FFFREI", "LEGACY", "ALL"):
            g = [s for s in S if s["read"] and s["cls"] == c and (p == "ALL" or s["path"] == p)]
            r, nr, nd = _xtal_parts(g)
            xr.append([c, PATH_NAME[p], len(g), r, nr, nd, pct(frac(r, r + nr)) if len(g) >= 10 else None])
    write_csv(os.path.join(tdir, f"crystal_isomer_by_class{suffix}.csv"),
              ["class", "builder_path", "n_eye_read", "realised", "not_realised", "not_determinable",
               "pct_of_determinable"], xr)
    cap = 12
    dist = []
    for p in ("FFFREI", "LEGACY"):
        g = [s for s in S if s["read"] and s["path"] == p and s["n_theory"] and s["n_built"] is not None]
        for t in range(1, cap + 1):
            gg = [s for s in g if min(s["n_theory"], cap) == t]
            dist.append([PATH_NAME[p], t if t < cap else f">={cap}", len(gg),
                         sum(min(s["n_built"], s["n_theory"]) for s in gg), sum(s["n_theory"] for s in gg)])
    write_csv(os.path.join(tdir, f"isomers_by_count_and_path{suffix}.csv"),
              ["builder_path", "n_counted", "n_systems", "sum_realised", "sum_counted"], dist)
    return rows, xr


def tables_metal_cn(S, tdir, min_n=10, suffix=""):
    """Hard-frame fraction per metal x coordination number (mononuclear, non-hapto, n >= min_n)."""
    cells = {}
    for s in S:
        if s.get("metal") and s["cn"] and s["cls"].startswith("CN"):
            cells.setdefault((s["metal"], s["cn"]), []).append(s)
    out = []
    for (m, cn), g in sorted(cells.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(g) < min_n:
            continue
        a = agg(g)
        out.append([m, cn, a["n_systems"], a["n_read"], a["n_frames"], a["n_hard_frames"],
                    pct(a["hard_frame_frac"]), pct(a["clean_share_built"]),
                    pct(frac(sum(1 for s in g if s["path"] == "FFFREI"), len(g)))])
    write_csv(os.path.join(tdir, f"by_metal_cn{suffix}.csv"),
              ["metal", "cn", "n_systems", "n_eye_read", "n_frames", "n_hard_frames", "hard_frame_pct",
               "clean_system_pct_built", "constructor_share_pct"], out)
    return out


def loop_cache_hits(run):
    """Per-system build-cache status of one arm of a loop run.

    The loop harness (MANTA2/harness/loop.py, LOOP_BUILD_CACHE) counts cache hits only as a total
    (`cached_total` in the run log, summed over the arms of one call).  A cache hit leaves the build
    process before anything is built (interpreter start and a file copy, about 2-4 s), so its
    buildtime_<run>.json entry is NOT a build time.  The per-system status is recovered from
    buildmem_<run>.json: every build that ran reports its peak memory (status ok or empty); a cache
    hit reports status ok without it.  The recovered count is checked against `cached_total` of the
    run log.  Returns ({refcode: served from the cache} or None if not recoverable, check dict)."""
    bs, bm = os.path.join(RES, f"build_{run}.json"), os.path.join(RES, f"buildmem_{run}.json")
    if not (os.path.exists(bs) and os.path.exists(bm)):
        return None, dict(recovered=False, reason="build_/buildmem_ file missing")
    St, Mem = json.load(open(bs)), json.load(open(bm))
    hits = {rc: (s == "ok" and rc not in Mem) for rc, s in St.items()}
    chk = dict(recovered=True, n_cached=sum(hits.values()), n_systems=len(St))
    base = run.rpartition("_")[0]
    log = os.path.join(RES, f"{base}.log")
    if base and os.path.exists(log):
        tot = [int(x) for x in re.findall(r"'cached_total': (\d+)", open(log, errors="replace").read())]
        n_all = 0
        for f in os.listdir(RES):
            if f.startswith(f"build_{base}_") and f.endswith(".json") and not f.startswith("build_probe"):
                m2 = os.path.join(RES, "buildmem_" + f[len("build_"):])
                if os.path.exists(m2):
                    M2 = json.load(open(m2))
                    n_all += sum(1 for rc, s in json.load(open(os.path.join(RES, f))).items()
                                 if s == "ok" and rc not in M2)
        chk.update(cached_total_log=(tot[-1] if tot else None), n_cached_all_arms=n_all,
                   log_agrees=bool(tot) and tot[-1] == n_all)
        if tot and tot[-1] != n_all:           # the recovery does not reproduce the harness count
            return None, dict(chk, recovered=False, reason="recovered hits disagree with cached_total")
    return hits, chk


def tables_runtime(S, run, tdir):
    """Build wall time per system of the champion run (seconds, as run under the loop's queue).

    Cache hits of the loop's build cache are excluded (file copies, not builds; see loop_cache_hits).
    If the per-system cache status cannot be recovered, no runtime table is written and the figures
    mark the runtime panels pending."""
    bt = os.path.join(RES, f"buildtime_{run}.json")
    bs = os.path.join(RES, f"build_{run}.json")
    out_csv = os.path.join(tdir, "runtime_pool_values.csv")
    if not os.path.exists(bt):
        return None
    hits, chk = loop_cache_hits(run)
    if hits is None:
        if os.path.exists(out_csv):
            os.remove(out_csv)
        return dict(cache_check=chk)
    T = json.load(open(bt))
    St = json.load(open(bs)) if os.path.exists(bs) else {}
    Mem = json.load(open(os.path.join(RES, f"buildmem_{run}.json")))
    path = {s["refcode"]: s["path"] for s in S}
    vals = [[PATH_NAME.get(path.get(rc), "not built"), round(float(t), 2), St.get(rc, "")]
            for rc, t in T.items() if not hits.get(rc)]
    vals.sort(key=lambda r: (r[0], r[1]))
    write_csv(out_csv, ["builder_path", "wall_s", "status"], vals)
    q = {"cache_check": chk}
    for p in ("FFFREI", "LEGACY"):
        v = np.array([r[1] for r in vals if r[0] == PATH_NAME[p]])
        if len(v):
            q[PATH_KEY[p]] = dict(n=len(v), median_s=float(np.median(v)), p90_s=float(np.percentile(v, 90)),
                                  n_cached_excluded=sum(1 for rc, h in hits.items() if h and path.get(rc) == p),
                                  n_timeout=sum(1 for r in vals if r[0] == PATH_NAME[p] and r[2] == "timeout"))
    # the whole arm: time-limit share, wall time of the systems that were built (cache hits excluded),
    # peak resident memory of the builds that ran
    built = np.array([float(T[rc]) for rc, s in St.items() if s == "ok" and not hits.get(rc) and rc in T])
    mem = np.array([float(x) for x in Mem.values() if isinstance(x, (int, float))])
    n_to = sum(1 for s in St.values() if s == "timeout")
    q["arm"] = dict(n_systems=len(St), n_timeout=n_to, timeout_pct=pct(frac(n_to, len(St))),
                    n_cached_excluded=chk["n_cached"], n_built_fresh=len(built),
                    median_built_s=round(float(np.median(built)), 1),
                    p95_built_s=round(float(np.percentile(built, 95)), 1),
                    peak_mem_median_gb=round(float(np.median(mem)), 2),
                    peak_mem_max_gb=round(float(mem.max()), 2))
    return q


def _archive_frames(path):
    """(n_frames, coordinate text without comment lines) of a multi-frame xyz."""
    if not os.path.exists(path):
        return 0, None
    lines = open(path, errors="replace").read().splitlines()
    n, i, body = 0, 0, []
    while i < len(lines):
        try:
            k = int(lines[i].strip())
        except ValueError:
            i += 1
            continue
        n += 1
        body.extend(lines[i + 2:i + 2 + k])
        i += 2 + k
    return n, "\n".join(body)


def comparison_inputs(inp=None, run="pcmbid6k_off", eyever_manta=None):
    """Paths of the bench comparison: from data/final_inputs.yaml (block `bench`, `manta`) when given,
    else the working inputs of 30.09.2026 (RV12 champion reading, RVB_* bench readings)."""
    b = (inp or {}).get("bench") or {}
    m = (inp or {}).get("manta") or {}
    tools = b.get("tools") or {}
    bench = (inp or {}).get("roots", {}).get("bench", BENCH)

    def t(tool, key, default):
        v = (tools.get(tool) or {})
        return v.get(key, default) if tool in tools else default
    # the bench comparison keeps its own run (the pre-freeze champion whose frames were copied to the bench set,
    # historical, read by the judge version of its time) when bench.champion_run is given (23.11.2026)
    run = b.get("champion_run") or m.get("run", run)
    return dict(
        members=b.get("members", os.path.join(bench, "bench_members.csv")),
        conversion=b.get("conversion", os.path.join(bench, "conversion_bench.csv")),
        champion_archive=b.get("champion_archive") or m.get("archive", os.path.join(RES, f"archive_{run}")),
        manta_archive=b.get("manta_archive", os.path.join(RES, "archive_bench_manta")),
        run=run,
        manta_rows=b.get("manta_rows"),
        eyever={"manta": (b.get("manta_eyever") if b.get("manta_rows") else None)
                or m.get("eyever", eyever_manta or os.path.join(RES, f"eyever_RV12_{run}.json")),
                **{x: t(x, "eyever", os.path.join(RES, f"eyever_RVB_{x}.json"))
                   for x in ("architector", "molsimplify", "mace")}},
        rows={x: t(x, "rows", os.path.join(RES, f"rows_RVB_{x}.json")) for x in ("architector", "molsimplify", "mace")},
        meta={x: t(x, "meta", os.path.join(bench, f"archive_bench_{x}", "_meta")) for x in ("architector", "molsimplify")},
        mace_report=t("mace", "report", os.path.join(bench, "mace_bench", "report_paper_systems.csv")),
        mace_determinism=t("mace", "determinism", os.path.join(bench, "mace_bench", "determinism_repro10.txt")),
        arch_archive=t("architector", "archive", os.path.join(bench, "archive_bench_architector")),
        arch_repeat=(t("architector", "repeat", None) or
                     ({} if "architector" in tools else
                      dict(archive=os.path.join(bench, "archive_bench_architector_repro50"),
                           refs=os.path.join(bench, "repro50_refs.txt")))),
    )


def _wquant(v, w, q):
    """weighted quantile (q in [0, 1]) of values v with weights w: smallest v whose cumulative weight
    reaches q of the total (the ordinary lower median / percentile when all weights are 1)."""
    if not v:
        return None
    o = np.argsort(v)
    vv, ww = np.asarray(v, float)[o], np.asarray(w, float)[o]
    c = np.cumsum(ww)
    return float(vv[np.searchsorted(c, q * c[-1] - 1e-9)])


def _wn(x):
    """weighted count: integer when it is one, else one decimal"""
    return int(round(x)) if abs(x - round(x)) < 1e-9 else round(float(x), 1)


def tables_comparison(rows_champion, tdir, builder=None, bench=BENCH, cc=None, mol_of=None):
    """MANTA vs Architector vs molSimplify on the stratified 500-system bench set, one Weddell version.

    MANTA's frames on the bench set are the champion's own frames (byte-identical copies), so its
    reading is the champion reading restricted to the bench systems; this is checked here file by
    file and via the eye-version hash of the readings.  `cc` = comparison_inputs(...)."""
    cc = cc or comparison_inputs()
    mem = cc["members"]
    if not os.path.exists(mem):
        return None
    refs = [r["refcode"] for r in csv.DictReader(open(mem))]
    refset = set(refs)
    conv = {r["refcode"]: r for r in csv.DictReader(open(cc["conversion"]))}
    ev = {}
    mace_rows = cc["rows"]["mace"]
    has_mace = bool(mace_rows) and os.path.exists(mace_rows)
    for tag in ("manta", "architector", "molsimplify") + (("mace",) if has_mace else ()):
        p = cc["eyever"].get(tag)
        ev[tag] = json.load(open(p)).get("eye_version") if (p and os.path.exists(p)) else None
    same_eye = len(set(ev.values())) == 1 and None not in ev.values()
    champ_arch = cc["champion_archive"]
    manta_arch = cc["manta_archive"]
    identical = 0
    for rc in refs:
        a, b = os.path.join(manta_arch, rc + ".xyz"), os.path.join(champ_arch, rc + ".xyz")
        if os.path.exists(a) and os.path.exists(b) and open(a, "rb").read() == open(b, "rb").read():
            identical += 1
    # MANTA on the bench set: its own reading of the bench frames when given (bench.manta_rows, e.g. under another
    # eye version than the pool reading), else the champion reading restricted to the bench systems
    mrows = load_rows(cc["manta_rows"]) if cc.get("manta_rows") and os.path.exists(cc["manta_rows"]) else rows_champion
    R = {"manta": {r["refcode"]: r for r in mrows if r.get("refcode") in refset}}
    for tool in ("architector", "molsimplify"):
        p = cc["rows"][tool]
        R[tool] = {r["refcode"]: r for r in load_rows(p)} if (p and os.path.exists(p)) else {}
    meta = {}
    for tool in ("architector", "molsimplify"):
        d = cc["meta"][tool]
        meta[tool] = ({f[:-5]: json.load(open(os.path.join(d, f))) for f in os.listdir(d) if f.endswith(".json")}
                      if (d and os.path.isdir(d)) else {})
    # epic-MACE (fourth tool): its domain is octahedral + square-planar centres ('paper' geometries);
    # per-system status, frames and wall time from its bench report, Weddell reading rows_RVB_mace.json
    mrep = cc["mace_report"] or ""
    if has_mace:
        R["mace"] = {r["refcode"]: r for r in load_rows(mace_rows)}
        meta["mace"] = {}
        for r in (csv.DictReader(open(mrep)) if os.path.exists(mrep) else []):
            meta["mace"][r["refcode"]] = dict(n_frames=int(r["n_frames"] or 0), wall_s=float(r["wall_total_s"] or 0),
                                              status=r["class"])
    bstat = json.load(open(os.path.join(RES, f"build_{cc['run']}.json")))
    btime = json.load(open(os.path.join(RES, f"buildtime_{cc['run']}.json")))
    # MANTA's wall times come from the loop run of the champion: its build-cache hits are file copies,
    # not builds, and are excluded; if the per-system cache status is unknown, no MANTA time is shown
    mhits, mchk = loop_cache_hits(cc["run"])
    btime = ({} if mhits is None else {rc: t for rc, t in btime.items() if not mhits.get(rc)})
    n_manta_cached = (None if mhits is None else sum(1 for rc in refs if mhits.get(rc)))
    nfr_manta = {rc: _archive_frames(os.path.join(manta_arch, rc + ".xyz"))[0] for rc in refs}

    def frames_of(tool, rc):
        return nfr_manta[rc] if tool == "manta" else int((meta[tool].get(rc) or {}).get("n_frames") or 0)

    def admissible(tool, rc):
        if tool == "mace":
            return (meta["mace"].get(rc) or {}).get("status") not in (None, "not_expressible")
        return True if tool == "manta" else (conv.get(rc) or {}).get(tool) == "ok"

    def wall_time_of(tool, rc):
        return btime.get(rc) if tool == "manta" else (meta[tool].get(rc) or {}).get("wall_s")

    def build_status_of(tool, rc):
        return bstat.get(rc, "not run") if tool == "manta" else (meta[tool].get(rc) or {}).get("status", "not run")

    tools3 = ("manta", "architector", "molsimplify")
    tools = tools3 + (("mace",) if has_mace else ())
    read_all = [rc for rc in refs if all("n_frames" in (R[t].get(rc) or {}) for t in tools3)]
    read_all4 = [rc for rc in refs if all("n_frames" in (R[t].get(rc) or {}) for t in tools)] if has_mace else []

    def tool_summary(tool, subset, per_molecule=True):
        """per_molecule: every distinct molecule of `subset` weighs 1, split evenly over its bench entries
        (repeat entries of one molecule are separate runs of a tool; their mean is the molecule's value);
        medians and percentiles are weighted.  per_molecule=False: every bench entry weighs 1."""
        if per_molecule and mol_of:
            import per_molecule as PM
            wt_ = PM.molecule_weights(list(subset), mol_of)
        else:
            wt_ = {rc: 1.0 for rc in subset}
        adm = set(rc for rc in subset if admissible(tool, rc))
        built = [rc for rc in subset if frames_of(tool, rc) > 0]
        rd = [rc for rc in subset if "n_frames" in (R[tool].get(rc) or {})]
        W = lambda rcs: sum(wt_[rc] for rc in rcs)  # noqa: E731
        nf = sum(wt_[rc] * R[tool][rc]["n_frames"] for rc in rd)
        nh = sum(wt_[rc] * (R[tool][rc].get("n_hard_frames") or 0) for rc in rd)
        clean = W([rc for rc in rd if R[tool][rc]["n_frames"] > 0 and R[tool][rc].get("n_hard_frames") == 0])
        det = [rc for rc in rd if R[tool][rc].get("ccdc_isomer_realized") is not None]
        det_yes = W([rc for rc in det if R[tool][rc].get("ccdc_isomer_realized")])
        # at least one frame without a hard finding; pooled isomer coverage (100 * sum min(realised, expected) /
        # sum expected, read systems with an expected set) -- per-system measures that do not reward few frames
        one = W([rc for rc in rd if (R[tool][rc].get("n_hard_frames") or 0) < R[tool][rc]["n_frames"]])
        itr = [rc for rc in rd if isinstance(R[tool][rc].get("n_isomers_theory"), int)
               and R[tool][rc]["n_isomers_theory"] > 0 and isinstance(R[tool][rc].get("n_isomers_built"), (int, float))]
        it_t = sum(wt_[rc] * R[tool][rc]["n_isomers_theory"] for rc in itr)
        it_b = sum(wt_[rc] * min(R[tool][rc]["n_isomers_built"], R[tool][rc]["n_isomers_theory"]) for rc in itr)
        fps = [frames_of(tool, rc) for rc in built]
        tim = [rc for rc in subset if wall_time_of(tool, rc) is not None]
        wt = [float(wall_time_of(tool, rc)) for rc in tim]
        return dict(n_set=_wn(W(subset)), n_admissible=_wn(W(adm)), n_built=_wn(W(built)),
                    success_pct=pct(frac(W(built), W(subset))),
                    success_admissible_pct=pct(frac(W([rc for rc in built if rc in adm]), W(adm))),
                    n_read=_wn(W(rd)), n_frames=_wn(nf), n_hard_frames=_wn(nh), hard_frame_pct=pct(frac(nh, nf)),
                    clean_system_pct_read=pct(frac(clean, W(rd))),
                    hard_frames_per_system_mean=(round(nh / W(rd), 3) if rd else None),
                    crystal_isomer_pct_determinable=pct(frac(det_yes, W(det))),
                    n_crystal_isomer_determinable=_wn(W(det)),
                    frames_per_system_median=_wquant(fps, [wt_[rc] for rc in built], 0.5),
                    frames_per_system_mean=(round(sum(wt_[rc] * f for rc, f in zip(built, fps)) / W(built), 2)
                                            if built else None),
                    wall_median_s=(round(_wquant(wt, [wt_[rc] for rc in tim], 0.5), 2) if wt else None),
                    wall_p90_s=(round(_wquant(wt, [wt_[rc] for rc in tim], 0.9), 2) if wt else None),
                    n_timeout=_wn(W([rc for rc in subset if build_status_of(tool, rc) == "timeout"])),
                    one_clean_system_pct_read=pct(frac(one, W(rd))),
                    isomer_pooled_coverage_pct=pct(frac(it_b, it_t)))

    split = {}
    for p, tag in (("FFFREI", "manta_constructor"), ("LEGACY", "manta_legacy")):
        split[tag] = tool_summary("manta", [rc for rc in refs if (builder or {}).get(rc) == p])
    out = {"bench": {t: tool_summary(t, refs) for t in tools}, "bench_manta_by_path": split,
           "intersection": {t: tool_summary(t, read_all) for t in tools3},
           # secondary: every bench entry counted (the bench set was drawn by entry)
           "bench_per_entry": {t: tool_summary(t, refs, per_molecule=False) for t in tools},
           "intersection_per_entry": {t: tool_summary(t, read_all, per_molecule=False) for t in tools3}}
    if has_mace:
        out["intersection4"] = {t: tool_summary(t, read_all4) for t in tools}
        out["intersection4_per_entry"] = {t: tool_summary(t, read_all4, per_molecule=False) for t in tools}
        rad = [rc for rc in refs if (conv.get(rc) or {}).get("architector") == "radical_in_ligand"]
        import per_molecule as PM
        wr = PM.molecule_weights(rad, mol_of or {})
        out["mace_radical_ligand"] = dict(n_radical_ligand=_wn(sum(wr.values())),
                                          n_mace_built=_wn(sum(wr[rc] for rc in rad if frames_of("mace", rc) > 0)),
                                          n_radical_ligand_entries=len(rad))
        det_f = cc["mace_determinism"] or ""
        idl = [ln.split() for ln in open(det_f)] if os.path.exists(det_f) else []
        idl = [x for x in idl if len(x) == 2 and x[1] in ("IDENT", "DIFF")]
        out["repro_mace"] = dict(n_repeat=len(idl), identical=sum(1 for x in idl if x[1] == "IDENT"),
                                 identical_pct=pct(frac(sum(1 for x in idl if x[1] == "IDENT"), len(idl))))
    rep_dir = (cc["arch_repeat"] or {}).get("archive") or ""
    full_dir = cc["arch_archive"] or ""
    rf = (cc["arch_repeat"] or {}).get("refs") or ""
    rr = [ln.strip() for ln in open(rf) if ln.strip()] if os.path.exists(rf) else []
    both = same_n = same_xyz = 0
    for rc in rr:
        n1, b1 = _archive_frames(os.path.join(full_dir, rc + ".xyz"))
        n2, b2 = _archive_frames(os.path.join(rep_dir, rc + ".xyz"))
        if n1 and n2:
            both += 1
            same_n += n1 == n2
            same_xyz += b1 == b2
    out["repro_architector"] = dict(n_repeat=len(rr), n_both_built=both, same_frame_count=same_n,
                                    identical_coordinates=same_xyz, identical_pct=pct(frac(same_xyz, both)),
                                    same_count_pct=pct(frac(same_n, both)))
    import per_molecule as PM

    def nmol(rcs):
        return len({(mol_of or {}).get(rc, rc) for rc in rcs})
    out["checks"] = dict(eye_versions=ev, same_eye_version=same_eye, n_bench=nmol(refs), n_bench_entries=len(refs),
                         manta_frames_identical_to_champion=identical,
                         n_read_by_all_three=_wn(sum(PM.molecule_weights(read_all, mol_of or {}).values())),
                         n_read_by_all_three_entries=len(read_all),
                         manta_wall_n_cached_excluded=n_manta_cached, manta_cache_status_recovered=mhits is not None,
                         n_read_by_all_four=(_wn(sum(PM.molecule_weights(read_all4, mol_of or {}).values()))
                                             if has_mace else None),
                         n_read_by_all_four_entries=len(read_all4) if has_mace else None)
    hdr = ["subset", "tool"] + list(out["bench"]["manta"].keys())
    write_csv(os.path.join(tdir, "comparison_tools.csv"), hdr,
              [[sub, t] + list(out[sub][t].values()) for sub in ("bench", "intersection", "intersection4",
                                                                 "bench_per_entry", "intersection_per_entry",
                                                                 "intersection4_per_entry")
               for t in (out.get(sub) or {})]
              + [["bench", t] + list(v.values()) for t, v in split.items()])
    vals = []
    for t in tools:
        for rc in refs:
            w = wall_time_of(t, rc)
            if t == "mace" and not admissible(t, rc):   # rejected before any construction (outside its domain)
                continue
            if w is not None:
                vals.append([t, round(float(w), 2), build_status_of(t, rc), frames_of(t, rc), rc])
    # weight per run: 1 / (timed bench entries of the same molecule for this tool), so that a weighted
    # ECDF counts every molecule once
    for t in tools:
        n_ = Counter((mol_of or {}).get(v[4], v[4]) for v in vals if v[0] == t)
        for v in vals:
            if v[0] == t:
                v[4] = round(1.0 / n_[(mol_of or {}).get(v[4], v[4])], 6)
    vals.sort(key=lambda r: (r[0], r[1]))
    write_csv(os.path.join(tdir, "comparison_runtime_values.csv"), ["tool", "wall_s", "status", "n_frames",
                                                                    "w_molecule"], vals)
    return out


def tables_verdicts(tdir):
    """Census of stored A/B verdicts: per ISO week, how many, how many carry the never-worse block,
    how many passed it; and pass rate versus the number of affected systems."""
    fs = sorted(f for f in os.listdir(RES) if f.startswith("verdict_") and f.endswith(".json"))
    wk, wk_nw, wk_ok, size = Counter(), Counter(), Counter(), []
    for f in fs:
        p = os.path.join(RES, f)
        d = _dt.date.fromtimestamp(os.path.getmtime(p))
        w = (d - _dt.timedelta(days=d.weekday())).isoformat()
        wk[w] += 1
        try:
            V = json.load(open(p))
        except Exception:
            continue
        if isinstance(V, dict) and "never_worse_ok" in V:
            wk_nw[w] += 1
            ok = bool(V.get("never_worse_ok"))
            wk_ok[w] += ok
            if isinstance(V.get("affected"), int):
                size.append((V["affected"], ok))
    write_csv(os.path.join(tdir, "loop_verdicts_by_week.csv"),
              ["week_start", "n_verdicts", "n_with_gate_fields", "n_never_worse_passed"],
              [[w, wk[w], wk_nw[w], wk_ok[w]] for w in sorted(wk)])
    edges = [1, 25, 50, 100, 200, 400, 800, 1600, 100000]
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        g = [ok for n, ok in size if lo <= n < hi]
        rows.append([lo, hi, len(g), sum(g), pct(frac(sum(g), len(g)))])
    write_csv(os.path.join(tdir, "loop_pass_by_affected.csv"),
              ["affected_lo", "affected_hi", "n_verdicts", "n_passed", "passed_pct"], rows)
    return dict(n_files=len(fs), n_with_gate_fields=sum(wk_nw.values()), n_passed=sum(wk_ok.values()),
                first_week=min(wk) if wk else None, last_week=max(wk) if wk else None)


def landing_verdicts(N, verdicts, tdir):
    """Never-worse block of the landing verdicts -> verdict.<label> numbers and landing_verdicts.csv."""
    vrows = []
    for vf in verdicts:
        p = vf if os.path.isabs(vf) else os.path.join(RES, vf)
        if not os.path.exists(p):
            continue
        V = json.load(open(p))
        nw = V.get("never_worse", {})
        ab = V.get("absolute_on_affected", {})
        lab = os.path.basename(p).replace("verdict_", "").replace(".json", "")
        e = dict(pool=os.path.basename(V.get("pool") or ""), affected=V.get("affected"),
                 byte_identical=V.get("byte_identical"), never_worse_ok=V.get("never_worse_ok"),
                 n_intersection=nw.get("n_intersection"), capability_lost=nw.get("capability_lost"),
                 ccdc_isomer_lost=nw.get("ccdc_isomer_lost"), n_improved=nw.get("n_improved"),
                 n_equal=nw.get("n_equal"), n_worse=nw.get("n_worse"),
                 hard_frac_off=(ab.get("off") or {}).get("hard_frame_frac"),
                 hard_frac_on=(ab.get("on") or {}).get("hard_frame_frac"),
                 landing_gate_ok=(V.get("landing_gate") or {}).get("ok"))
        N.put(f"verdict.{lab}", e, "A/B verdict: never-worse block and absolute hard-frame fraction on the affected "
              "systems (read by the eye of the verdict date)", os.path.basename(p))
        vrows.append([lab] + list(e.values()))
    if vrows:
        write_csv(os.path.join(tdir, "landing_verdicts.csv"),
                  ["landing", "pool", "affected", "byte_identical", "never_worse_ok", "n_intersection",
                   "capability_lost", "ccdc_isomer_lost", "n_improved", "n_equal", "n_worse",
                   "hard_frac_off_affected", "hard_frac_on_affected", "landing_gate_ok"], vrows)


def loop_record_only(verdicts, pool_file):
    """`--loop-record-only` (`make loop-record`): refresh only the loop record -- verdict census, landing
    verdicts, curated numbers -- in the existing paper_numbers.json and data/numbers.tex, without the eye
    reading.  Reads only the stored verdict files and curated_numbers.json; every other number stays."""
    tdir = os.path.join(HERE, "tables")
    out_json = os.path.join(HERE, "paper_numbers.json")
    N = Numbers()
    N.d = json.load(open(out_json))
    N.put("loop.verdict_census", tables_verdicts(tdir), "stored A/B verdict files (by file date); gate fields = "
          "never-worse block present", "results/verdict_*.json", preliminary=True)
    landing_verdicts(N, verdicts, tdir)
    put_curated(N, os.path.join(HERE, "curated_numbers.json"))
    json.dump(N.d, open(out_json, "w"), indent=1, ensure_ascii=False)
    import numbers_tex
    n_keys = numbers_tex.pn_write_tex(numbers_tex.pn_collect())
    refs = set(read_pool_smiles(pool_file)) if os.path.exists(pool_file) else set()
    licence_guard([out_json, numbers_tex.OUT_TEX] + [os.path.join(tdir, f) for f in os.listdir(tdir)], refs)
    print(f"ok (loop record only): census {N.d['loop.verdict_census']['value']}; {n_keys} keys -> {numbers_tex.OUT_TEX}")


def put_curated(N, path):
    if not os.path.exists(path):
        return
    C = json.load(open(path))
    for k, e in C.items():
        if k.startswith("_"):
            continue
        N.put(f"curated.{k}", e["value"], e["definition"], e["source"], status=e.get("status"),
              preliminary=e.get("status") != "constant")


# ----------------------------------------------------------------------------- per molecule
# The user decision of 30.09.2026: every headline number per DISTINCT MOLECULE (canonical SMILES of
# the input), the per-entry (per CSD entry) number as the secondary one.  See data/per_molecule.py.
def molecule_systems(S, mol_of):
    """One record per molecule, same schema as the per-entry table S.  Build-side fields come from a
    read entry (identical within a group, checked in per_molecule.group_consistency); crystal-anchored
    fields are the mean over the entries that determine them (xtal_iso_frac, xtal_in_exp_frac)."""
    from collections import defaultdict
    by = defaultdict(list)
    for s in S:
        by[mol_of.get(s["refcode"], s["refcode"])].append(s)
    M = []
    for g, ss in sorted(by.items()):
        rd = [s for s in ss if s["read"]]
        rep = dict(rd[0] if rd else ss[0])
        rep.update(refcode=g, n_entries=len(ss), read=bool(rd))
        if rd:
            vv = [bool(s["valid"]) for s in rd]
            rep["valid"] = vv[0] if len(set(vv)) == 1 else sum(vv) / len(vv)
        for f, out in (("xtal_iso", "xtal_iso_frac"), ("xtal_in_exp", "xtal_in_exp_frac")):
            det = [bool(s[f]) for s in rd if s[f] is not None]
            rep[out] = (sum(det) / len(det)) if det else None
        M.append(rep)
    return M


def per_molecule_numbers(N, S, pool, rows, classes, head, tdir, private_dir, archive, src, rows_src, pool_src):
    import per_molecule as PM
    mol_of, groups, methods, canon = PM.molecule_map(pool)
    PM.write_private_map(os.path.join(private_dir, f"molecules_{os.path.splitext(pool_src)[0]}.tsv"), groups, canon)
    by_rc = {r.get("refcode"): r for r in rows}
    chk, detail = PM.group_consistency(by_rc, groups, archive if (archive and os.path.isdir(archive)) else None)
    json.dump(detail, open(os.path.join(private_dir, f"molecule_groups_disagree_{rows_src.replace('.json', '')}.json"),
                           "w"), indent=1)
    msrc = f"{src} + canonical SMILES of {pool_src}"
    N.put("pool.n_molecules", len(groups), "distinct input molecules in the pool (RDKit canonical SMILES)", pool_src)
    N.put("pool.n_repeat_entries", len(pool) - len(groups),
          "pool entries that repeat an earlier entry's molecule (entries - distinct molecules)", pool_src)
    N.put("pool.n_molecules_with_repeats", sum(1 for m in groups.values() if len(m) >= 2),
          "molecules with >= 2 pool entries", pool_src)
    N.put("pool.largest_repeat_group", max(len(m) for m in groups.values()),
          "largest number of pool entries of one molecule", pool_src)
    N.put("per_molecule.canonicalisation", dict(methods), "how the canonical SMILES was obtained "
          "(sanitised RDKit mol / unsanitised graph / raw string)", pool_src)
    N.put("per_molecule.check", chk, "repeat groups (>= 2 entries with a row): per field, the number of groups "
          "whose entries disagree; archive = emitted coordinates compared (comment lines excluded); "
          "status/n_frames/eye fields differ only where an entry is unread (formula_mismatch against its "
          "own crystal); crystal-anchored fields may differ between the crystals of one molecule", rows_src)
    M = molecule_systems(S, mol_of)
    N.put("pool.n_built_molecules", len(M), "distinct molecules with a row in the eye reading", rows_src)
    N.put("pool.n_eye_read_molecules", sum(1 for m in M if m["read"]),
          "distinct molecules with at least one eye-read entry", rows_src)
    A = {"ALL": agg(M), "FFFREI": agg([m for m in M if m["path"] == "FFFREI"]),
         "LEGACY": agg([m for m in M if m["path"] == "LEGACY"])}
    ci = {}
    for p, d in A.items():
        pre, nm = PATH_KEY[p], PATH_NAME[p]
        g = [m for m in M if p == "ALL" or m["path"] == p]
        nf = np.array([m["n_frames"] if m["read"] else 0 for m in g], float)
        nh = np.array([m["n_hard"] if m["read"] else 0 for m in g], float)
        cl = np.array([1.0 if (m["read"] and m["n_frames"] > 0 and m["n_hard"] == 0) else 0.0 for m in g])
        ci[p] = _boot_np(nf, nh, cl)
        for k, v, dfn in (
                ("n_systems", d["n_systems"], "built distinct molecules"),
                ("n_eye_read", d["n_read"], "eye-read distinct molecules"),
                ("n_frames", d["n_frames"], "frames, each molecule counted once"),
                ("n_hard_frames", d["n_hard_frames"], "frames with >= 1 hard finding, each molecule counted once"),
                ("hard_frame_pct", pct(d["hard_frame_frac"]), "100 * hard frames / frames, each molecule counted once"),
                ("n_clean_systems", d["n_clean"], "eye-read molecules without a hard frame"),
                ("clean_system_pct_built", pct(d["clean_share_built"]),
                 "100 * clean / built molecules; a molecule without any eye-read entry counts as not clean"),
                ("clean_system_pct_read", pct(d["clean_share_read"]), "100 * clean / eye-read molecules"),
                ("n_valid_systems", d["n_valid"], "eye-read molecules with a topology-correct frame "
                                                  "(mean over the molecule's entries where they differ)"),
                ("valid_system_pct_read", pct(d["valid_share_read"]), "100 * valid / eye-read molecules")):
            N.put(f"{pre}.{k}_per_molecule", v, f"{dfn} ({nm})", msrc)
        (hlo, hhi), (clo, chi) = ci[p]
        N.put(f"{pre}.hard_frame_pct_per_molecule_ci95", [pct(hlo), pct(hhi)],
              f"95 % per-molecule cluster bootstrap CI (2000 resamples, seed 12) of {pre}.hard_frame_pct_per_molecule", msrc)
        N.put(f"{pre}.clean_system_pct_built_per_molecule_ci95", [pct(clo), pct(chi)],
              f"95 % per-molecule cluster bootstrap CI of {pre}.clean_system_pct_built_per_molecule", msrc)
    for p in ("FFFREI", "LEGACY"):
        pre = PATH_KEY[p]
        N.put(f"{pre}.system_share_pct_per_molecule", pct(frac(A[p]["n_systems"], A["ALL"]["n_systems"])),
              f"100 * {PATH_NAME[p]} molecules / built molecules", msrc)
        N.put(f"{pre}.frame_share_pct_per_molecule", pct(frac(A[p]["n_frames"], A["ALL"]["n_frames"])),
              f"100 * {PATH_NAME[p]} frames / all frames, each molecule counted once", msrc)
    # same schema as headline_by_builder.csv (n_systems = distinct molecules here), so that the figures can
    # read either table; the per-entry numbers are kept as the last three columns
    write_csv(os.path.join(tdir, "headline_by_builder_per_molecule.csv"),
              ["builder_path", "n_systems", "n_eye_read", "n_frames", "n_hard_frames", "hard_frame_pct",
               "hard_frame_pct_ci_lo", "hard_frame_pct_ci_hi", "n_clean_systems", "clean_system_pct_built",
               "clean_system_pct_built_ci_lo", "clean_system_pct_built_ci_hi", "clean_system_pct_read",
               "n_valid_systems", "valid_system_pct_read",
               "per_entry_n_systems", "per_entry_hard_frame_pct", "per_entry_clean_pct_built"],
              [[PATH_NAME[p], d["n_systems"], d["n_read"], d["n_frames"], d["n_hard_frames"], pct(d["hard_frame_frac"]),
                pct(ci[p][0][0]), pct(ci[p][0][1]), d["n_clean"], pct(d["clean_share_built"]), pct(ci[p][1][0]),
                pct(ci[p][1][1]), pct(d["clean_share_read"]), d["n_valid"], pct(d["valid_share_read"]),
                e["n_systems"], pct(e["hard_frame_frac"]), pct(e["clean_share_built"])]
               for (p, d), e in zip(A.items(), (agg(S), agg([s for s in S if s["path"] == "FFFREI"]),
                                                agg([s for s in S if s["path"] == "LEGACY"])))])
    # isomers
    R = [m for m in M if m["read"] and m["n_theory"] is not None and m["n_built"] is not None]
    Rt = [m for m in R if m["n_theory"] > 0]
    st_, sr_ = sum(m["n_theory"] for m in Rt), sum(min(m["n_built"], m["n_theory"]) for m in Rt)
    iso = dict(n_systems_with_theory=len(Rt), sum_theory=st_, sum_realised=sr_,
               pooled_coverage_pct=pct(frac(sr_, st_)),
               median_coverage_pct=float(np.median([m["cov"] for m in Rt if m["cov"] is not None])) if Rt else None,
               full_coverage_pct=pct(frac(sum(1 for m in Rt if m["n_built"] >= m["n_theory"]), len(Rt))),
               zero_coverage_pct=pct(frac(sum(1 for m in Rt if m["n_built"] == 0), len(Rt))))
    for k, v in iso.items():
        N.put(f"isomers.{k}_per_molecule", v, f"as isomers.{k}, each distinct molecule counted once", msrc)
    bins = [("0", lambda c: c == 0), ("1-49", lambda c: 0 < c < 50), ("50-99", lambda c: 50 <= c < 100),
            ("100", lambda c: c >= 100)]
    brows = []
    for p in ("FFFREI", "LEGACY"):
        g = [m for m in Rt if m["path"] == p and m["cov"] is not None]
        v = [sum(1 for m in g if f(m["cov"])) for _, f in bins]
        N.put(f"isomers.coverage_bins_{PATH_KEY[p]}_per_molecule", dict(zip([b for b, _ in bins], v), n=len(g)),
              "molecules per isomer_coverage_pct bin (molecules with theory > 0)", msrc)
        brows.append([PATH_NAME[p], len(g)] + v)
    write_csv(os.path.join(tdir, "isomer_coverage_bins_per_molecule.csv"),
              ["builder_path", "n", "cov_0", "cov_1_49", "cov_50_99", "cov_100"], brows)
    xrows = []
    for p in ("FFFREI", "LEGACY", "ALL"):
        g = [m for m in M if m["read"] and (p == "ALL" or m["path"] == p)]
        det = [m["xtal_iso_frac"] for m in g if m["xtal_iso_frac"] is not None]
        real = round(sum(det), 3)
        d = dict(n=len(g), realised=real, not_realised=round(len(det) - real, 3), not_determinable=len(g) - len(det),
                 pct_of_read=pct(frac(real, len(g))), pct_of_determinable=pct(frac(real, len(det))))
        N.put(f"isomers.crystal_isomer_{PATH_KEY[p]}_per_molecule", d,
              "crystal isomer built on a valid frame, per distinct molecule: a molecule with several crystals "
              "counts the mean over its entries whose crystal isomer is determinable", msrc)
        xrows.append([PATH_NAME[p], d["n"], d["realised"], d["not_realised"], d["not_determinable"], d["pct_of_read"],
                      d["pct_of_determinable"]])
    write_csv(os.path.join(tdir, "crystal_isomer_realised_per_molecule.csv"),
              ["builder_path", "n_eye_read", "realised", "not_realised", "not_determinable", "pct_of_read",
               "pct_of_determinable"], xrows)
    ie = [m["xtal_in_exp_frac"] for m in M if m["xtal_in_exp_frac"] is not None]
    N.put("isomers.crystal_isomer_in_expected_pct_per_molecule", pct(frac(sum(ie), len(ie))),
          "100 * molecules whose crystal isomer lies in the expected set / determinable (mean over entries)", msrc)
    # classes
    cs = class_stats(M, "cls", CLASS_ORDER)
    ds = class_stats([m for m in M if m["dent_cls"]], "dent_cls", DENT_ORDER)
    N.put("classes.by_structural_class_per_molecule",
          {e["cls"]: dict(n=e["n_systems"], hard_pct=pct(e["hard_frame_frac"]), clean_pct=pct(e["clean_share_built"]),
                          ffree_share_pct=pct(frac(next(x["n_systems"] for x in cs if x["cls"] == e["cls"]
                                                        and x["path"] == "FFFREI"), e["n_systems"])))
           for e in cs if e["path"] == "ALL"},
          "as classes.by_structural_class, each distinct molecule counted once", msrc)
    N.put("classes.by_denticity_per_molecule",
          {e["cls"]: dict(n=e["n_systems"], hard_pct=pct(e["hard_frame_frac"]), clean_pct=pct(e["clean_share_built"]))
           for e in ds if e["path"] == "ALL"}, "as classes.by_denticity, each distinct molecule counted once", msrc)
    hdr = ["class", "builder_path", "n_systems", "n_eye_read", "n_frames", "n_hard_frames", "hard_frame_pct",
           "n_clean", "clean_system_pct_built", "n_valid", "valid_system_pct_read"]
    for nm, stats in (("by_structural_class_per_molecule.csv", cs), ("by_denticity_per_molecule.csv", ds)):
        write_csv(os.path.join(tdir, nm), hdr,
                  [[e["cls"], PATH_NAME[e["path"]], e["n_systems"], e["n_read"], e["n_frames"], e["n_hard_frames"],
                    pct(e["hard_frame_frac"]), e["n_clean"], pct(e["clean_share_built"]), e["n_valid"],
                    pct(e["valid_share_read"])] for e in stats])
    N.put("classes.si_table_per_molecule",
          {grp: {c: {PATH_KEY[e["path"]]: dict(n=e["n_systems"], hard_pct=pct(e["hard_frame_frac"]),
                                               clean_pct=pct(e["clean_share_built"]),
                                               valid_pct=pct(e["valid_share_read"]))
                     for e in stats if e["cls"] == c}
                 for c in order}
           for grp, stats, order in (("structural", cs, CLASS_ORDER), ("denticity", ds, DENT_ORDER))},
          "per structural class / maximum denticity and build path: molecules, hard-frame %, clean % of built, "
          "valid % of read; each distinct molecule counted once", msrc)
    N.put("classes.ffree_share_per_molecule",
          {e["cls"]: pct(frac(next(x["n_systems"] for x in cs if x["cls"] == e["cls"] and x["path"] == "FFFREI"),
                              e["n_systems"])) for e in cs if e["path"] == "ALL"},
          "100 * constructor molecules / molecules of the structural class", msrc)
    # tables of the main figures, per molecule (same schema as the per-entry tables)
    tables_classes_ci(M, tdir, suffix="_per_molecule")
    tables_isomers(M, tdir, suffix="_per_molecule")
    tables_metal_cn(M, tdir, suffix="_per_molecule")
    Mx = isomer_matrix(M)
    write_isomer_matrix(Mx, os.path.join(tdir, "isomers_theory_vs_realised_per_molecule.csv"))
    N.put("isomers.matrix_per_molecule", {f"r{i}": {f"t{j}": int(Mx[i, j]) for j in range(Mx.shape[1])}
                                          for i in range(Mx.shape[0])},
          "molecules by realised (r) and counted (t) isomer number, both capped at 12 (12 = 12 or more)", msrc)
    N.put("isomers.below_diagonal_per_molecule", int(sum(Mx[i, j] for i in range(Mx.shape[0])
                                                         for j in range(Mx.shape[1]) if i > j)),
          "molecules whose realised count exceeds the counted one (cells below the diagonal, capped matrix)", msrc)
    N.put("isomers.n_theory_zero_per_molecule", sum(1 for m in R if m["n_theory"] == 0),
          "eye-read molecules with an empty expected set", msrc)
    N.put("isomers.n_theory_missing_per_molecule", sum(1 for m in M if m["read"]) - len(R),
          "eye-read molecules without a count", msrc)
    N.put("isomers.n_coverage_value_per_molecule",
          sum(1 for m in Rt if m["cov"] is not None and m["path"] in ("FFFREI", "LEGACY")),
          "molecules with an expected set, a coverage value and a build path (base of the coverage bins)", msrc)
    N.put("isomers.count_uncertain_n_per_molecule", sum(1 for m in M if m["read"] and m["iso_uncertain"]),
          "eye-read molecules where the MolBar cross-check could not confirm the count", msrc)
    write_csv(os.path.join(tdir, "per_system_hard_counts_per_molecule.csv"),
              ["builder_path", "n_frames", "n_hard_frames"],
              sorted([[PATH_NAME[m["path"]], m["n_frames"], m["n_hard"]] for m in M
                      if m["read"] and m["n_frames"] > 0 and m["path"] in ("FFFREI", "LEGACY")]))
    # hard-finding classes (per-frame rate, each molecule's frames counted once)
    top = sorted(classes, key=lambda c: -c["mass"])[:12]
    fr = {p: sum(m["n_frames"] for m in M if m["read"] and (p == "ALL" or m["path"] == p)) for p in ("ALL", "FFFREI", "LEGACY")}
    cnt = {p: Counter() for p in fr}
    for m in M:
        if not m["read"]:
            continue
        for k, v in m["fv_types"].items():
            cnt["ALL"][k] += v
            if m["path"] in cnt:
                cnt[m["path"]][k] += v
    N.put("hard_classes.top12_per_molecule",
          [dict(cls=c["type"], frames_all=cnt["ALL"][c["type"]],
                all_pct=pct(frac(cnt["ALL"][c["type"]], fr["ALL"])), crystal_pct=pct(c["crystal"]),
                ffree_pct=pct(frac(cnt["FFFREI"][c["type"]], fr["FFFREI"])),
                legacy_pct=pct(frac(cnt["LEGACY"][c["type"]], fr["LEGACY"]))) for c in top],
          "as hard_classes.top12, frames of each distinct molecule counted once (crystal floor unchanged)", msrc)
    # the SI overview figures, per molecule (they overwrite the per-entry versions drawn above)
    fig_b(M, [dict(c, ours=frac(cnt["ALL"][c["type"]], fr["ALL"]), frames=cnt["ALL"][c["type"]]) for c in classes],
          head, os.path.join(REPO, "figures", "new"), N.d["meta.eye_version"]["value"], msrc + " (per molecule)")
    fig_d(M, os.path.join(REPO, "figures", "new"), N.d["meta.eye_version"]["value"], msrc + " (per molecule)",
          unit="molecules")
    write_csv(os.path.join(tdir, "hard_classes_top12_per_molecule.csv"),
              ["finding_class", "frames_all", "rate_all_pct", "rate_clean_crystal_pct", "frames_ffree",
               "rate_ffree_pct", "frames_legacy", "rate_legacy_pct"],
              [[c["type"], cnt["ALL"][c["type"]], pct(frac(cnt["ALL"][c["type"]], fr["ALL"])), pct(c["crystal"]),
                cnt["FFFREI"][c["type"]], pct(frac(cnt["FFFREI"][c["type"]], fr["FFFREI"])),
                cnt["LEGACY"][c["type"]], pct(frac(cnt["LEGACY"][c["type"]], fr["LEGACY"]))] for c in top])
    write_csv(os.path.join(tdir, "per_molecule_repeat_check.csv"), ["field", "groups_disagreeing"],
              [[k, v] for k, v in chk["fields_disagreeing_groups"].items()]
              + [["n_groups", chk["n_groups"]], ["n_repeat_entries", chk["n_repeat_entries"]],
                 ["archive_groups_compared", chk.get("n_groups_archive_compared")],
                 ["archive_groups_coordinates_differ", chk.get("n_groups_archive_differs")],
                 ["hard_frames_differ_among_read_entries", chk["n_groups_hard_frames_differ_among_read_entries"]]])
    return M, mol_of


# ----------------------------------------------------------------------------- licence guard
def licence_guard(paths, refcodes):
    rx = re.compile(r"\b[A-Z]{6}(?:\d{2})?\b")
    hits = []
    for p in paths:
        with open(p, errors="replace") as fh:
            hits += [(p, t) for t in rx.findall(fh.read()) if t in refcodes]
    if hits:
        raise SystemExit(f"LICENCE GUARD: refcodes in public outputs: {hits[:5]} ({len(hits)} hits)")


# ----------------------------------------------------------------------------- main
def main():
    global RES
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=None,
                    help="data/final_inputs.yaml: supplies every input below (explicit options still win)")
    ap.add_argument("--rows")
    ap.add_argument("--realitygap")
    ap.add_argument("--builder", help="bauer_frames_*.json or the archive directory")
    ap.add_argument("--archive", default=None, help="archive of the same run (repeat-entry coordinate check)")
    ap.add_argument("--pool", default=None)
    ap.add_argument("--eye-version")
    ap.add_argument("--landings", default=None, help="JSON list of {label, rows, series}")
    ap.add_argument("--verdicts", nargs="*", default=None)
    ap.add_argument("--private-dir", default=None)
    ap.add_argument("--numbers-only", action="store_true",
                    help="only rewrite data/numbers.tex from the existing JSON files (handled before this parser)")
    ap.add_argument("--loop-record-only", action="store_true",
                    help="only refresh the loop record (verdict census, landing verdicts, curated numbers) in the "
                         "existing paper_numbers.json, without the eye reading (make loop-record)")
    ap.add_argument("--no-trajectory", action="store_true")
    ap.add_argument("--no-comparison", action="store_true", help="skip the three-tool bench comparison tables")
    a = ap.parse_args()
    inp = None
    if a.inputs:
        import paper_inputs
        inp = paper_inputs.load_paper_inputs(a.inputs)
        RES = inp["roots"]["results"]
        m = inp.get("manta") or {}
        for opt, key in (("rows", "rows"), ("realitygap", "realitygap"), ("builder", "builder"), ("pool", "pool"),
                         ("eye_version", "eye_version"), ("archive", "archive"), ("verdicts", "verdicts")):
            if getattr(a, opt) is None and m.get(key) is not None:
                setattr(a, opt, m[key])
        if a.landings is None and m.get("landings"):
            a.landings = m["landings"]
        if a.private_dir is None:
            a.private_dir = inp["roots"].get("private")
    a.pool = a.pool or os.path.join(RES, "pool_6000.txt")
    a.private_dir = a.private_dir or os.path.join(RES, "paper_data_private")
    a.verdicts = a.verdicts if a.verdicts is not None else [
        "verdict_pairgate6kv.json", "verdict_pairgate70.json", "verdict_symmfoldadd6k.json",
        "verdict_hplace6k4.json", "verdict_mirrfix6kb.json", "verdict_detrng6k.json",
        "verdict_lonepair6k3.json", "verdict_codwerte6k.json"]
    if a.loop_record_only:
        return loop_record_only(a.verdicts, a.pool)
    miss =[o for o in ("rows", "realitygap", "builder", "eye_version") if not getattr(a, o)]
    if miss:
        ap.error("missing inputs (give --inputs or the options): " + ", ".join("--" + o.replace("_", "-") for o in miss))
    if a.archive is None and os.path.isdir(a.builder):
        a.archive = a.builder

    os.makedirs(a.private_dir, exist_ok=True)
    tdir = os.path.join(HERE, "tables")
    fdir = os.path.join(REPO, "figures", "new")
    os.makedirs(tdir, exist_ok=True)
    os.makedirs(fdir, exist_ok=True)

    rows_src = os.path.basename(a.rows)
    gap_src = os.path.basename(a.realitygap)
    pool_src = os.path.basename(a.pool)
    pool = read_pool_smiles(a.pool)
    rows = load_rows(a.rows)
    builder, bsrc, b_mixed, braw = load_builder(a.builder, a.private_dir)
    head, classes, limited = parse_realitygap(a.realitygap)
    S = system_table(rows, builder, pool)
    src = f"{rows_src} + {os.path.basename(a.builder.rstrip('/'))}"

    # private per-system table (refcodes!) -- never in the repository
    with open(os.path.join(a.private_dir, f"systems_{rows_src.replace('.json', '')}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        keys = ["refcode", "path", "read", "status", "n_frames", "n_hard", "valid", "n_theory", "n_built",
                "cov", "xtal_iso", "xtal_in_exp", "cls", "dent_cls", "n_metal", "cn"]
        w.writerow(keys)
        for s in S:
            w.writerow([s[k] for k in keys])

    N = Numbers()
    N.put("meta.eye_version", a.eye_version, "eye version label of the rows reading (CLI --eye-version)", rows_src)
    N.put("meta.generated", _dt.datetime.now().isoformat(timespec="seconds"), "generation time", "build_paper_data.py")
    N.put("meta.rows_file", rows_src, "per-system eye rows", rows_src)
    N.put("meta.realitygap_file", gap_src, "hard-finding class table", gap_src)
    N.put("meta.builder_source", bsrc, "per-system builder (erst = builder of the first frame)", bsrc)
    N.put("meta.pool_file", pool_src, "pool (refcode|SMILES)", pool_src)

    n_pool, n_rows = len(pool), len(S)
    n_read = sum(1 for s in S if s["read"])
    N.put("pool.n_systems", n_pool, "systems in the pool file", pool_src)
    N.put("pool.n_built", n_rows, "systems with a row in the eye reading (built within the time budget)", rows_src)
    N.put("pool.n_not_built", n_pool - n_rows, "pool systems without a row (timeout or empty build)", rows_src)
    N.put("pool.n_eye_read", n_read, "rows with an eye reading (n_frames present)", rows_src)
    N.put("pool.n_unread_by_status", dict(Counter(s["status"] for s in S if not s["read"])),
          "rows without eye reading, by status (formula_mismatch = built formula differs from crystal formula; "
          "not compared, counted as not clean)", rows_src)
    N.put("builder.n_rows_without_builder", sum(1 for s in S if s["path"] is None),
          "rows without builder classification (in ALL, in neither path)", bsrc)
    N.put("builder.n_mixed_systems", b_mixed,
          "systems whose frames come from both builders (0 = either-or per system)", bsrc)
    Bn = sum(v["n"] for v in braw.values())
    N.put("builder.probe_agreement_frames", frac(sum(v["ff_beide"] + v["lg_beide"] for v in braw.values()), Bn),
          "share of archive frames on which both builder probes (polyhedron label, metal at atom index 0) agree", bsrc)

    A = {"ALL": agg(S), "FFFREI": agg([s for s in S if s["path"] == "FFFREI"]),
         "LEGACY": agg([s for s in S if s["path"] == "LEGACY"])}
    for p, d in A.items():
        pre, nm = PATH_KEY[p], PATH_NAME[p]
        N.put(f"{pre}.n_systems", d["n_systems"], f"built systems ({nm})", src)
        N.put(f"{pre}.n_eye_read", d["n_read"], f"eye-read systems ({nm})", src)
        N.put(f"{pre}.n_frames", d["n_frames"], f"frames of eye-read systems ({nm})", src)
        N.put(f"{pre}.n_hard_frames", d["n_hard_frames"], f"frames with >= 1 hard finding, sum n_hard_frames ({nm})", src)
        N.put(f"{pre}.hard_frame_pct", pct(d["hard_frame_frac"]), f"100 * n_hard_frames / n_frames ({nm})", src)
        N.put(f"{pre}.n_clean_systems", d["n_clean"], f"eye-read systems with n_hard_frames == 0 ({nm})", src)
        N.put(f"{pre}.clean_system_pct_built", pct(d["clean_share_built"]),
              f"100 * clean / built systems; unread rows count as not clean ({nm})", src)
        N.put(f"{pre}.clean_system_pct_read", pct(d["clean_share_read"]), f"100 * clean / eye-read systems ({nm})", src)
        N.put(f"{pre}.n_valid_systems", d["n_valid"],
              f"eye-read systems with >= 1 topology-correct realistic frame, topo_correct_frame ({nm})", src)
        N.put(f"{pre}.valid_system_pct_read", pct(d["valid_share_read"]), f"100 * valid / eye-read ({nm})", src)
    for p in ("FFFREI", "LEGACY"):
        pre = PATH_KEY[p]
        N.put(f"{pre}.system_share_pct", pct(frac(A[p]["n_systems"], A["ALL"]["n_systems"])),
              f"100 * {PATH_NAME[p]} systems / built systems", src)
        N.put(f"{pre}.frame_share_pct", pct(frac(A[p]["n_frames"], A["ALL"]["n_frames"])),
              f"100 * {PATH_NAME[p]} frames / all eye-read frames", src)
    N.put("check.realitygap_header", head, "header of the realitygap table", gap_src)
    N.put("check.rows_vs_realitygap_consistent",
          head.get("n_frames") == A["ALL"]["n_frames"] and head.get("n_hard_frames") == A["ALL"]["n_hard_frames"],
          "frames and hard frames summed from rows equal the realitygap header", f"{rows_src} vs {gap_src}")

    files = []
    fa, ci = fig_a(S, fdir, a.eye_version, src)
    files += fa
    for (k, p), (v, lo, hi) in ci.items():
        nm = "hard_frame_pct" if k == "hard" else "clean_system_pct_built"
        N.put(f"{PATH_KEY[p]}.{nm}_ci95", [pct(lo), pct(hi)],
              f"95 % per-system cluster bootstrap CI (2000 resamples, seed 12) of {PATH_KEY[p]}.{nm}", src)
    write_csv(os.path.join(tdir, "headline_by_builder.csv"),
              ["builder_path", "n_systems", "n_eye_read", "n_frames", "n_hard_frames", "hard_frame_pct",
               "hard_frame_pct_ci_lo", "hard_frame_pct_ci_hi", "n_clean_systems", "clean_system_pct_built",
               "clean_system_pct_built_ci_lo", "clean_system_pct_built_ci_hi", "clean_system_pct_read",
               "n_valid_systems", "valid_system_pct_read"],
              [[PATH_NAME[p], d["n_systems"], d["n_read"], d["n_frames"], d["n_hard_frames"],
                pct(d["hard_frame_frac"]), pct(ci[("hard", p)][1]), pct(ci[("hard", p)][2]), d["n_clean"],
                pct(d["clean_share_built"]), pct(ci[("clean", p)][1]), pct(ci[("clean", p)][2]),
                pct(d["clean_share_read"]), d["n_valid"], pct(d["valid_share_read"])] for p, d in A.items()])

    fb, brows = fig_b(S, classes, head, fdir, a.eye_version, f"{rows_src} + {gap_src}")
    files += fb
    write_csv(os.path.join(tdir, "hard_classes_top12.csv"),
              ["finding_class", "frames_all", "rate_all_pct", "rate_clean_crystal_pct", "frames_ffree",
               "rate_ffree_pct", "frames_legacy", "rate_legacy_pct"],
              [[r["type"], r["frames_all"], pct(r["ours_all"]), pct(r["crystal"]), r["ff_frames"], pct(r["ff"]),
                r["lg_frames"], pct(r["lg"])] for r in brows])
    write_csv(os.path.join(tdir, "hard_classes_realitygap.csv"),
              ["finding_class", "frames", "ours_pct", "clean_crystal_pct", "gap_pct", "mass"],
              [[c["type"], c["frames"], pct(c["ours"]), pct(c["crystal"]), pct(c["gap"]), c["mass"]] for c in classes])
    N.put("crystal_floor.n_clean_crystals", head.get("n_crystals"), "clean SMILES-bearing crystals of the paired floor",
          gap_src)
    N.put("hard_classes.top12", [dict(cls=r["type"], all_pct=pct(r["ours_all"]), crystal_pct=pct(r["crystal"]),
                                      ffree_pct=pct(r["ff"]), legacy_pct=pct(r["lg"])) for r in brows],
          "per-frame rate of each hard-finding class (frames carrying it / frames); per-path rates from fv_types "
          "of the rows, all and crystal from the realitygap table", f"{rows_src} + {gap_src}")
    N.put("hard_classes.detector_limited", limited, "classes with gap <= 0 (detector threshold, not construction)",
          gap_src)

    fc, iso = fig_c(S, fdir, a.eye_version, src)
    files += fc
    M = iso["matrix"]
    cap = M.shape[0] - 1
    write_csv(os.path.join(tdir, "isomers_theory_vs_realised.csv"),
              ["n_realised_by_n_theory"] + [str(i) if i < cap else f">={cap}" for i in range(cap + 1)],
              [[str(b) if b < cap else f">={cap}"] + [int(x) for x in M[b]] for b in range(cap + 1)])
    R = [s for s in S if s["read"] and s["n_theory"] is not None and s["n_built"] is not None]
    Rt = [s for s in R if s["n_theory"] > 0]
    st_, sr_ = sum(s["n_theory"] for s in Rt), sum(min(s["n_built"], s["n_theory"]) for s in Rt)
    N.put("isomers.n_systems_with_theory", len(Rt), "eye-read systems with n_isomers_theory > 0", rows_src)
    N.put("isomers.n_theory_zero", sum(1 for s in R if s["n_theory"] == 0),
          "eye-read systems with n_isomers_theory == 0 (no expected set)", rows_src)
    N.put("isomers.n_theory_missing", sum(1 for s in S if s["read"]) - len(R),
          "eye-read systems without n_isomers_theory / n_isomers_built", rows_src)
    N.put("isomers.sum_theory", st_, "sum of n_isomers_theory (Polya count after capping)", rows_src)
    N.put("isomers.sum_realised", sr_, "sum of min(n_isomers_built, n_isomers_theory); n_isomers_built = "
          "|built AND expected| on valid frames", rows_src)
    N.put("isomers.pooled_coverage_pct", pct(frac(sr_, st_)), "100 * sum realised / sum theory", rows_src)
    N.put("isomers.median_coverage_pct", float(np.median([s["cov"] for s in Rt if s["cov"] is not None])),
          "median isomer_coverage_pct over systems with theory > 0", rows_src)
    N.put("isomers.full_coverage_pct", pct(frac(sum(1 for s in Rt if s["n_built"] >= s["n_theory"]), len(Rt))),
          "100 * systems with n_isomers_built >= n_isomers_theory / systems with theory > 0", rows_src)
    N.put("isomers.zero_coverage_pct", pct(frac(sum(1 for s in Rt if s["n_built"] == 0), len(Rt))),
          "100 * systems without any realised isomer of the expected set / systems with theory > 0", rows_src)
    N.put("isomers.count_uncertain_n", sum(1 for s in S if s["read"] and s["iso_uncertain"]),
          "systems where the MolBar cross-check could not confirm the count (isomer_count_uncertain)", rows_src)
    for p in ("FFFREI", "LEGACY"):
        v, n = iso["cov"][p]
        N.put(f"isomers.coverage_bins_{PATH_KEY[p]}", dict(zip(["0", "1-49", "50-99", "100"], v), n=n),
              "systems per isomer_coverage_pct bin (systems with theory > 0)", rows_src)
    write_csv(os.path.join(tdir, "isomer_coverage_bins.csv"),
              ["builder_path", "n", "cov_0", "cov_1_49", "cov_50_99", "cov_100"],
              [[PATH_NAME[p], iso["cov"][p][1]] + iso["cov"][p][0] for p in ("FFFREI", "LEGACY")])
    rows_x = []
    for p, d in iso["xtal"].items():
        det = d["realised"] + d["not realised"]
        N.put(f"isomers.crystal_isomer_{PATH_KEY[p]}",
              dict(d, pct_of_read=pct(frac(d["realised"], d["n"])), pct_of_determinable=pct(frac(d["realised"], det))),
              "ccdc_isomer_realized: True = the crystal's coordination isomer is built on a topology-valid frame; "
              "None = crystal fingerprint not computable", rows_src)
        rows_x.append([PATH_NAME[p], d["n"], d["realised"], d["not realised"], d["not determinable"],
                       pct(frac(d["realised"], d["n"])), pct(frac(d["realised"], det))])
    write_csv(os.path.join(tdir, "crystal_isomer_realised.csv"),
              ["builder_path", "n_eye_read", "realised", "not_realised", "not_determinable", "pct_of_read",
               "pct_of_determinable"], rows_x)
    N.put("isomers.crystal_isomer_in_expected_pct",
          pct(frac(sum(1 for s in S if s["xtal_in_exp"] is True), sum(1 for s in S if s["xtal_in_exp"] is not None))),
          "100 * systems whose crystal isomer lies in the expected (theory) set / determinable "
          "(ccdc_isomer_in_expected)", rows_src)

    fd, cs, ds = fig_d(S, fdir, a.eye_version, src)
    files += fd
    hdr = ["class", "builder_path", "n_systems", "n_eye_read", "n_frames", "n_hard_frames", "hard_frame_pct",
           "n_clean", "clean_system_pct_built", "n_valid", "valid_system_pct_read"]
    for nm, stats in (("by_structural_class.csv", cs), ("by_denticity.csv", ds)):
        write_csv(os.path.join(tdir, nm), hdr,
                  [[e["cls"], PATH_NAME[e["path"]], e["n_systems"], e["n_read"], e["n_frames"], e["n_hard_frames"],
                    pct(e["hard_frame_frac"]), e["n_clean"], pct(e["clean_share_built"]), e["n_valid"],
                    pct(e["valid_share_read"])] for e in stats])
    other = Counter(s["cls"] for s in S if s["cls"] not in CLASS_ORDER)
    N.put("classes.unclassified", dict(other), "systems outside the plotted classes", pool_src)
    N.put("classes.by_structural_class",
          {e["cls"]: dict(n=e["n_systems"], hard_pct=pct(e["hard_frame_frac"]), clean_pct=pct(e["clean_share_built"]),
                          ffree_share_pct=pct(frac(next(x["n_systems"] for x in cs if x["cls"] == e["cls"]
                                                        and x["path"] == "FFFREI"), e["n_systems"])))
           for e in cs if e["path"] == "ALL"},
          "class from the SMILES graph: multinuclear (>= 2 metal atoms) > hapto (metal bonded to two mutually "
          "bonded atoms) > CN = metal degree in the SMILES graph (+ explicit H)", f"{rows_src} + {pool_src}")
    N.put("classes.by_denticity",
          {e["cls"]: dict(n=e["n_systems"], hard_pct=pct(e["hard_frame_frac"]), clean_pct=pct(e["clean_share_built"]))
           for e in ds if e["path"] == "ALL"},
          "max. donor atoms of one ligand fragment (mononuclear, non-hapto only)", f"{rows_src} + {pool_src}")

    landing_verdicts(N, a.verdicts, tdir)

    if not a.no_trajectory:
        land = DEFAULT_LANDINGS
        if a.landings:
            land = [(d["label"], d["rows"], d.get("series", "as read")) for d in json.load(open(a.landings))]
        fe, pts = fig_e(land, fdir, a.eye_version)
        files += fe
        write_csv(os.path.join(tdir, "landing_trajectory_PRELIMINARY_mixed_eye.csv"),
                  ["landing", "series", "rows_file", "n_rows", "n_eye_read", "n_frames", "n_hard_frames", "n_clean",
                   "n_valid"],
                  [[d["label"], d["series"], d["rows"], d.get("n_rows"), d.get("n_read"), d.get("n_frames"),
                    d.get("n_hard_frames"), d.get("n_clean"), d.get("n_valid")] for d in pts])
        N.put("trajectory_PRELIMINARY_mixed_eye", pts,
              "PRELIMINARY, MIXED EYE VERSIONS: absolute hard frames, clean systems (n_hard_frames == 0) and valid "
              "systems (topo_correct_frame) per landing rows file; each file was read by the eye of its own date, "
              "so the points are not comparable until all arms are re-read with one eye",
              ", ".join(sorted({d['rows'] for d in pts})), preliminary=True)

    # --- tables of the main figure set (figures/make_main_figures.py) ---
    # per-system frame and hard-frame counts (no identifiers, sorted) for distribution plots
    write_csv(os.path.join(tdir, "per_system_hard_counts.csv"), ["builder_path", "n_frames", "n_hard_frames"],
              sorted([[PATH_NAME[s["path"]], s["n_frames"], s["n_hard"]] for s in S
                      if s["read"] and s["n_frames"] > 0 and s["path"] in ("FFFREI", "LEGACY")]))
    tables_classes_ci(S, tdir)
    tables_isomers(S, tdir)
    tables_metal_cn(S, tdir)
    run = ((inp or {}).get("manta") or {}).get("run") or \
        re.sub(r"^.*archive_", "", os.path.basename(a.builder.rstrip("/"))).replace(".json", "")
    rt = tables_runtime(S, run, tdir)
    if rt:
        N.put("runtime.pool", rt, "build wall time per system of the champion run (s), per path; measured under the "
              "loop's parallel queue, not a cost benchmark; build-cache hits (file copies, no build: status ok "
              "without a peak-memory entry, count checked against cached_total of the run log) are excluded; "
              "'arm' = the whole arm (time-limit share, median/p95 wall time of the freshly built systems, "
              "peak resident memory of the builds that ran)",
              f"buildtime_{run}.json + build_{run}.json + buildmem_{run}.json + {run.rpartition('_')[0]}.log",
              preliminary=True)
    if not a.no_comparison:
        cc = comparison_inputs(inp, run=run)
        import per_molecule as PM
        bb = ((inp or {}).get("bench") or {}).get("manta_builder")   # path classes of the champion frames
        cbuilder = load_builder(bb, a.private_dir)[0] if bb else builder
        crows = load_rows(((inp or {}).get("bench") or {})["champion_rows"]) \
            if ((inp or {}).get("bench") or {}).get("champion_rows") else rows
        cmp_ = tables_comparison(crows, tdir, cbuilder, cc=cc, mol_of=PM.molecule_map(pool)[0])
        if cmp_:
            N.put("comparison", cmp_, "MANTA (frames of the frozen build since 23.11.2026; before: the pre-freeze champion), Architector (full mode), molSimplify and epic-MACE on "
                  "the stratified 500-entry bench set, read by one Weddell version; 'bench', 'intersection', "
                  "'intersection4' count every distinct molecule once (repeat entries weigh 1/group size, weighted "
                  "medians); '*_per_entry' count every bench entry; 'intersection' = read for all three tools",
                  " + ".join([rows_src] + [os.path.basename(p) for p in cc["rows"].values() if p])
                  + " + bench_competitors/_meta", preliminary=True)
    per_molecule_numbers(N, S, pool, rows, classes, head, tdir, a.private_dir, a.archive, src, rows_src, pool_src)
    N.put("loop.verdict_census", tables_verdicts(tdir), "stored A/B verdict files (by file date); gate fields = "
          "never-worse block present", "results/verdict_*.json", preliminary=True)
    put_curated(N, os.path.join(HERE, "curated_numbers.json"))

    N.put("meta.outputs", sorted(set(files)), "figure files written", "build_paper_data.py")
    out_json = os.path.join(HERE, "paper_numbers.json")
    json.dump(N.d, open(out_json, "w"), indent=1, ensure_ascii=False)
    import numbers_tex  # LaTeX macros for every number key (data/numbers.tex)
    n_keys = numbers_tex.pn_write_tex(numbers_tex.pn_collect())
    licence_guard([out_json, numbers_tex.OUT_TEX] + [os.path.join(tdir, f) for f in os.listdir(tdir)], set(pool))
    print(f"ok: {len(N.d)} numbers -> {out_json}; {n_keys} keys -> {numbers_tex.OUT_TEX}")
    # the Supplementary figures b, d, e in the house style of the main figures, drawn from the tables
    # just written (figures/si_table_figures.py); they replace the quick-look versions drawn above
    import subprocess
    subprocess.run([sys.executable, os.path.join(REPO, "figures", "si_table_figures.py")], check=False)
    for k in ("pool.n_built", "pool.n_eye_read", "all.n_frames", "all.hard_frame_pct", "all.n_clean_systems",
              "all.clean_system_pct_built", "ffree.n_systems", "ffree.n_frames", "ffree.hard_frame_pct",
              "ffree.clean_system_pct_built", "legacy.hard_frame_pct", "legacy.clean_system_pct_built",
              "builder.n_rows_without_builder", "check.rows_vs_realitygap_consistent", "pool.n_molecules",
              "all.n_systems_per_molecule", "all.hard_frame_pct_per_molecule", "all.clean_system_pct_built_per_molecule"):
        print(f"  {k:40s} {N.d[k]['value']}")


if __name__ == "__main__":
    main()
