#!/usr/bin/env python3
"""fair_per_tool_figures.py -- the SI figures of the per-tool WEDDELL evaluations (data/fair_per_tool.py), drawn
from the numbers that module computed (no recomputation), in the house style of figures/style (one colour per
tool through tool_colour, finding names through finding_name, one scale per evaluation across all tools; the
second run of a tool -- no relaxation, extended specification -- is drawn hatched or open in the same colour).

  si_ftool_hard_classes   hard-finding classes against the crystal floor, one panel per tool
  si_ftool_classes        hard-frame share and >= 1 clean frame by structural class and denticity (tools x classes)
  si_ftool_metal_cn       mean hard-frame share per metal and coordination number, one panel per tool
  si_ftool_dcount         four-coordinate d8 / d10 centres: polyhedron contradicting the d count, per tool
  si_ftool_isomers        coverage of the expected isomer set and the crystal isomer, per tool
  si_ftool_frame_count    >= 1 clean frame among the first k frames and frames per molecule, per tool
"""
from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

VARIANT = {"mecobi_norelax", "architector_norelax", "mace_ext"}   # second run of a tool: hatched / open marks


def ftf_bar(ax, y, v, t, ST, h=0.62, **kw):
    c = ST.tool_colour(t)
    if t in VARIANT:
        ax.barh(y, v, height=h, color="white", edgecolor=c, linewidth=0.6, hatch="//////", zorder=2, **kw)
    else:
        ax.barh(y, v, height=h, color=c, edgecolor="white", linewidth=0.3, zorder=2, **kw)


def ftf_cmap(name):
    cm = plt.get_cmap(name).copy()
    cm.set_bad("#EDEDED")
    return cm


def ftf_cell(ax, i, j, v, fs):
    ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=fs, color="white" if v > 62 else "#333333")


def ftf_fs(ST):
    return max(ST.TYPO.small, ST.TYPO.min)


# finding classes the house mapping (style.FINDING_NAMES) does not name yet
EXTRA_NAMES = {"core_md": "metal–donor distance", "topoloss": "lost metal–donor bond",
               "donor_lone_pair_clash": "donor lone-pair clash"}
SHORT_TOOL = {"mecobi_norelax": "MeCoBi, no rel.", "architector_norelax": "Archit., no rel.",
              "mace_ext": "epic-MACE, ext.", "mecobi": "MeCoBi (xTB)"}


def ftf_fname(x):
    from lib.labels import finding_name
    return EXTRA_NAMES.get(x) or finding_name(x)


def ftf_short(d, t):
    return SHORT_TOOL.get(t, d["name"][t])


# ============================================================================ hard-finding classes
def ftf_hard_classes(d, ST, save):
    """One panel per tool; every bar carries its value (one decimal) and every class label the crystal floor, so
    that the figure holds every number of the former per-tool class table (SI cut 26.11.2026)."""
    T, cl = d["ready"], d["shown"]
    fs = ftf_fs(ST)
    n, ncol = len(cl), 5
    nrow = int(np.ceil(len(T) / ncol))
    lab, gap, top, vgap = 56.0, 2.6, 8.0, 12.0
    pw, ph = (183.0 - lab - 2.0 - (ncol - 1) * gap) / ncol, max(3.3, 1.2 * fs * ftf_mm_per_pt(ST)) * n
    fig = ST.house_figure("double", top + nrow * (ph + vgap) - 2)
    vmax = max(max(d["csh"][t].get(c, 0) for c in cl) for t in T)
    vtick = float(np.ceil(vmax / 10.0) * 10)
    for k, t in enumerate(T):
        r, c = divmod(k, ncol)
        ax = fig.add_axes(ST.mm_rect(fig, lab + c * (pw + gap), top + r * (ph + vgap), pw, ph))
        y = np.arange(n)[::-1]
        vals = [d["csh"][t].get(x, 0) for x in cl]
        ftf_bar(ax, y, vals, t, ST)
        for yy, v in zip(y, vals):
            ax.text(v + vmax * 0.02, yy, f"{v:.1f}", ha="left", va="center", fontsize=fs, color=ST.PALETTE["ink"],
                    zorder=5)
        fl = [(yy, d["floor"].get(x)) for yy, x in zip(y, cl) if d["floor"].get(x) is not None]
        ax.scatter([v for _y, v in fl], [yy for yy, _v in fl], marker="|", s=22, color=ST.PALETTE["crystal"],
                   linewidths=1.0, zorder=4)
        ax.set_xlim(0, vmax / 0.68)
        ax.set_xticks([x for x in range(0, int(vtick), 20)])
        ax.set_ylim(-0.6, n - 0.4)
        ax.set_yticks(y)
        flab = [ftf_fname(x) + ("" if d["floor"].get(x) is None else f" ({d['floor'][x]:.2f})") for x in cl]
        ax.set_yticklabels(flab if c == 0 else [], fontsize=fs)
        ax.tick_params(axis="y", length=0)
        ST.xgrid(ax)
        ST.despine_axes(ax)
        ax.set_title(ftf_short(d, t), fontsize=ST.TYPO.title, pad=2, color=ST.PALETTE["ink"], loc="left")
    fig.text((lab + 183.0) / 2 / 183.0, 0.004, "frames carrying the class (%; mean share of each molecule's frames)",
             ha="center", va="bottom", fontsize=ST.TYPO.label, color=ST.PALETTE["ink"])
    fig.text(0.01, 0.998, f"Held-out common set ({d['n_common']} molecules); black tick and (value): the pool's metal "
             "crystals", ha="left", va="top", fontsize=ST.TYPO.title, color=ST.PALETTE["ink"])
    return save(ST, fig, "si_ftool_hard_classes")


# ============================================================================ structural classes
SHORT_CLS = {"CN <= 3": "CN ≤3", "CN 4": "CN 4", "CN 5": "CN 5", "CN 6": "CN 6", "CN >= 7": "CN ≥7",
             "hapto (eta)": "hapto", "multinuclear": "multinucl.", "monodentate only": "mono",
             "bidentate": "bi", "tridentate": "tri", "tetradentate+": "tetra+"}


def ftf_classes(d, ST, save, heatmap):
    """Hard frames and clean molecules per tool by structural class and denticity, on the common set (a, b) and on
    the common set without epic-MACE (c, d). Classes without any molecule in a set are left out of its panels (the
    common set has no CN <= 3, CN 5 or CN >= 7 molecule, because epic-MACE accepts only octahedral and square-planar
    centres), so that no column reads as missing data."""
    all_cols = d["class_order"] + d["dent_order"]
    fs = ftf_fs(ST)
    T = d["ready"]
    ph, hd, lab = 4.0 * len(T), 15.0, 47.0
    ref = next(t for t in T if not t.startswith("mace"))
    panels = []
    for key, setlab in (("struct", f"common set ({d['n_common']} molecules)"),
                        ("struct_nm", f"common set without epic-MACE ({d['n_nomace']} molecules; not registered)")):
        for m, ttl, cmn in (("hard_pct", "mean share of hard frames per molecule (%)", "Reds"),
                            ("clean_pct", "molecules with ≥ 1 clean frame (%)", "Blues")):
            panels.append((key, setlab, m, ttl, cmn))
    fig = ST.house_figure("double", len(panels) * (ph + hd + 3) + 6)
    for k, (key, setlab, m, ttl, cmn) in enumerate(panels):
        S = d[key]
        cols = [c for c in all_cols if S.get((c, ref), {}).get("n", 0) > 0]
        n_cls = sum(1 for c in d["class_order"] if c in cols)
        y0 = 4 + k * (ph + hd + 3) + hd
        ax = fig.add_axes(ST.mm_rect(fig, lab, y0, 183.0 - lab - 3, ph))
        A = np.full((len(T), len(cols)), np.nan)
        for i, t in enumerate(T):
            for j, c in enumerate(cols):
                s = S.get((c, t))
                if s and s["n"] >= d["min_n"] and s.get(m) is not None:
                    A[i, j] = s[m]
        heatmap(ax, A, cmap=ftf_cmap(cmn), norm=Normalize(0, 100))
        for i, t in enumerate(T):
            if key == "struct_nm" and t.startswith("mace"):
                ax.text((len(cols) - 1) / 2, i, "left out (accepts only octahedral and square-planar centres)",
                        ha="center", va="center", fontsize=fs, color=ST.PALETTE["ink2"],
                        bbox=dict(boxstyle="square,pad=0.15", fc="#EDEDED", ec="none"))
                continue
            for j in range(len(cols)):
                if np.isfinite(A[i, j]):
                    ftf_cell(ax, i, j, A[i, j], fs)
        ax.axvline(n_cls - 0.5, color=ST.PALETTE["ink"], lw=0.6)
        ns = [S.get((c, ref), {}).get("n", 0) for c in cols]
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([f"{SHORT_CLS[c]}\n{n}" for c, n in zip(cols, ns)], fontsize=fs)
        ax.xaxis.tick_top()
        ax.tick_params(length=0)
        ax.set_yticks(range(len(T)))
        ax.set_yticklabels([d["name"][t] for t in T], fontsize=fs)
        ST.panel_head(fig, "abcd"[k], 2, y0 - hd + 0.5, f"{ttl}; {setlab}")
    return save(ST, fig, "si_ftool_classes")


# ============================================================================ metal x CN
def ftf_metal_cn(d, ST, save, heatmap):
    """One panel per coordination number (the common set holds CN 4 and 6): metals x tools, one colour scale."""
    T, keep = d["ready"], d["keep"]
    cns = sorted({cn for _m, cn in keep})
    fs = ftf_fs(ST)
    per = {cn: [m for m, c in keep if c == cn] for cn in cns}
    nmax = max(len(v) for v in per.values())
    ph, top, lab = 4.0 * nmax, 32.0, 20.0
    pw = (183.0 - 19.0 - len(cns) * lab - (len(cns) - 1) * 6.0) / len(cns)
    fig = ST.house_figure("double", top + ph + 6)
    im = None
    for k, cn in enumerate(cns):
        ms = per[cn]
        x0 = lab + k * (pw + lab + 6.0)
        ax = fig.add_axes(ST.mm_rect(fig, x0, top, pw, 4.0 * len(ms)))
        A = np.full((len(ms), len(T)), np.nan)
        for i, m in enumerate(ms):
            for j, t in enumerate(T):
                s = d["mcn"].get((m, cn, t))
                if s and s.get("hard_pct") is not None:
                    A[i, j] = s["hard_pct"]
        im = heatmap(ax, A, cmap=ftf_cmap("Reds"), norm=Normalize(0, 100))
        for i in range(len(ms)):
            for j in range(len(T)):
                if np.isfinite(A[i, j]):
                    ftf_cell(ax, i, j, A[i, j], fs)
        ax.set_xticks(range(len(T)))
        ax.set_xticklabels([ftf_short(d, t) for t in T], rotation=55, ha="left", rotation_mode="anchor", fontsize=fs)
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(ms)))
        ax.set_yticklabels([f"{m} ({d['ncell'][(m, cn)]})" for m in ms], fontsize=fs)
        ax.tick_params(length=0)
        ST.panel_letter(fig, "ab"[k] if k < 2 else str(k), x0 - lab + 1, 2)
        fig.text((x0 - lab + 6) / 183.0, 1 - 2.6 / fig.get_size_inches()[1] / 25.4, f"CN {cn}",
                 fontsize=ST.TYPO.title, ha="left", va="top", color=ST.PALETTE["ink"])
    cax = fig.add_axes(ST.mm_rect(fig, 183.0 - 15.0, top, 2.2, ph * 0.6))
    cb = fig.colorbar(im, cax=cax)
    ST.vector_colorbar(cb)
    cb.set_label("hard frames (%)", fontsize=ST.TYPO.label)
    return save(ST, fig, "si_ftool_metal_cn")


# ============================================================================ d count
def ftf_dcount(d, ST, save):
    T = d["ready"]
    tools = d["cur"].get("tools") or {}
    fig = ST.house_figure("double", 64)
    y = np.arange(len(T))[::-1]
    for p, (cls, ttl) in enumerate((("d8", "d$^8$ built tetrahedral"),
                                    ("d10", "d$^{10}$ built square planar"))):
        ax = fig.add_axes(ST.mm_rect(fig, 47 + p * 68, 9, 62, 42))
        for yy, t in zip(y, T):
            x = tools.get(t) or {}
            v = x.get(f"{cls}_first_pct")
            if v is None:
                ax.text(1, yy, "not measured", va="center", fontsize=ftf_fs(ST), color=ST.PALETTE["ink3"])
                continue
            ftf_bar(ax, yy, v, t, ST)
            ci = x.get(f"{cls}_first_pct_ci95")
            if ci:
                ax.plot(ci, [yy, yy], color=ST.PALETTE["ink"], lw=0.6, zorder=3)
            v2 = x.get(f"{cls}_frame_share_pct")
            if v2 is not None:
                ax.scatter([v2], [yy], marker="D", s=9, color="white", edgecolor=ST.PALETTE["ink"], linewidths=0.6,
                           zorder=4)
        ax.set_xlim(0, 100)
        ax.set_yticks(y)
        ax.set_yticklabels([d["name"][t] for t in T] if p == 0 else [])
        ax.tick_params(axis="y", length=0)
        ST.xgrid(ax)
        ST.despine_axes(ax)
        ax.set_title(f"{'ab'[p]}  {ttl} ({d['cur'].get('n_' + cls)})", fontsize=ST.TYPO.title, pad=2,
                     loc="left", color=ST.PALETTE["ink"])
        ax.set_xlabel("molecules (%)")
    return save(ST, fig, "si_ftool_dcount")


# ============================================================================ isomers
def ftf_isomers(d, ST, save):
    T = d["ready"]
    fig = ST.house_figure("double", 74)
    y = np.arange(len(T))[::-1]
    ax = fig.add_axes(ST.mm_rect(fig, 47, 14, 70, 42))
    shades = ["#F0F0F0", "#C6DBEF", "#6BAED6", "#2171B5"]
    names = ["none built", "1–49 %", "50–99 %", "all built"]
    for yy, t in zip(y, T):
        s, left = d["iso"][t], 0.0
        for b, col in zip(("0", "1_49", "50_99", "100"), shades):
            v = s.get(f"bin_{b}_pct") or 0.0
            ax.barh(yy, v, left=left, height=0.64, color=col, edgecolor="white", linewidth=0.3, zorder=2)
            left += v
    for nm, col in zip(names, shades):
        ax.barh([0], [0], color=col, label=nm)
    ax.legend(ncol=4, loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=ftf_fs(ST),
              handlelength=1.0, columnspacing=0.8)
    ax.set_xlim(0, 100)
    ax.set_yticks(y)
    ax.set_yticklabels([d["name"][t] for t in T])
    ax.tick_params(axis="y", length=0)
    ST.despine_axes(ax)
    ax.set_xlabel(f"molecules with an expected isomer set ({d['n_theory']}),\nby the share of the set built (%)")
    ST.panel_letter(fig, "a", 2, 2)
    ax2 = fig.add_axes(ST.mm_rect(fig, 127, 14, 52, 42))
    for yy, t in zip(y, T):
        v = d["iso"][t].get("pct_det")
        if v is not None:
            ftf_bar(ax2, yy, v, t, ST)
    ax2.set_xlim(0, 100)
    ax2.set_yticks(y)
    ax2.set_yticklabels([])
    ax2.tick_params(axis="y", length=0)
    ST.xgrid(ax2)
    ST.despine_axes(ax2)
    ax2.set_xlabel("crystal isomer built\n(% of determinable molecules)")
    ST.panel_letter(fig, "b", 121, 2)
    return save(ST, fig, "si_ftool_isomers")


# ============================================================================ frame count
def ftf_numcols(ax, fig, ST, y, cols, x0_mm, colw_mm, fs):
    """Columns of numbers right of an axes, one row per tool (y in data units), header above the axes."""
    bb = ax.get_position()
    W = fig.get_size_inches()[0] * 25.4
    for j, (head, vals) in enumerate(cols):
        xf = (x0_mm + (j + 0.5) * colw_mm) / W
        fig.text(xf, bb.y1 + 0.012, head, ha="center", va="bottom", fontsize=fs, color=ST.PALETTE["ink"])
        for yy, v in zip(y, vals):
            yf = ax.transData.transform((0, yy))[1]
            yfig = fig.transFigure.inverted().transform((0, yf))[1]
            fig.text(xf, yfig, "–" if v is None else v, ha="center", va="center", fontsize=fs,
                     color=ST.PALETTE["ink"])


def ftf_frame_count(d, ST, save):
    """(a) >= 1 clean frame among the first k frames, (b) judged frames per molecule; every value of the former
    per-tool frame-count table printed beside the panels (SI cut 26.11.2026)."""
    T = d["ready"]
    fs = ftf_fs(ST)
    fr = {r[0]: r for r in d["frows"]}
    f1 = lambda v: None if v is None else f"{v:.1f}"   # noqa: E731
    f0 = lambda v: None if v is None else f"{v:.0f}"   # noqa: E731
    fig = ST.house_figure("double", 140)
    y = np.arange(len(T))[::-1]
    axw, axh = 62.0, 42.0
    ax = fig.add_axes(ST.mm_rect(fig, 47, 18, axw, axh))
    mk = (("o", "first frame"), ("s", "first 3"), ("^", "first 10"), ("D", "all frames"))
    for yy, t in zip(y, T):
        v = [fr[t][1], fr[t][2], fr[t][3], fr[t][4]]
        xs = [x for x in v if x is not None]
        c = ST.tool_colour(t)
        if xs:
            ax.plot([min(xs), max(xs)], [yy, yy], color=c, lw=0.8, zorder=2)
        for x, (m, _l) in zip(v, mk):
            if x is not None:
                ax.scatter([x], [yy], marker=m, s=10, color="white" if t in VARIANT else c, edgecolor=c,
                           linewidths=0.7, zorder=3)
        if fr[t][9] is not None:
            ax.scatter([fr[t][9]], [yy], marker="|", s=26, color=ST.PALETTE["crystal"], linewidths=1.0, zorder=4)
    for m, l in mk:
        ax.scatter([], [], marker=m, s=10, color="white", edgecolor=ST.PALETTE["ink"], linewidths=0.7, label=l)
    ax.scatter([], [], marker="|", s=26, color=ST.PALETTE["crystal"], label="no hard frame")
    ax.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=fs,
              handletextpad=0.2, columnspacing=0.6)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.6, len(T) - 0.4)
    ax.set_yticks(y)
    ax.set_yticklabels([d["name"][t] for t in T], fontsize=fs)
    ax.tick_params(axis="y", length=0)
    ST.xgrid(ax)
    ST.despine_axes(ax)
    ax.set_xlabel(f"molecules with ≥ 1 clean frame among the first k (% of {d['n_common']})")
    ST.panel_letter(fig, "a", 2, 2)
    ftf_numcols(ax, fig, ST, y, [(h, [f1(fr[t][i]) for t in T]) for h, i in
                                 (("k = 1", 1), ("k = 3", 2), ("k = 10", 3), ("all", 4), ("no hard", 9))],
                112.0, 14.0, fs)
    ax2 = fig.add_axes(ST.mm_rect(fig, 47, 86, axw, axh))
    for yy, t in zip(y, T):
        c = ST.tool_colour(t)
        med, p90, mean = fr[t][6], fr[t][7], fr[t][5]
        if med is None:
            continue
        ax2.plot([med, max(p90, med)], [yy, yy], color=c, lw=0.8, zorder=2)
        ax2.scatter([med], [yy], marker="o", s=10, color="white" if t in VARIANT else c, edgecolor=c,
                    linewidths=0.7, zorder=3)
        ax2.scatter([mean], [yy], marker="|", s=26, color=ST.PALETTE["ink"], linewidths=1.0, zorder=4)
    ax2.set_xscale("log")
    ax2.set_xlim(0.8, 4000)
    ax2.set_ylim(-0.6, len(T) - 0.4)
    ax2.set_yticks(y)
    ax2.set_yticklabels([d["name"][t] for t in T], fontsize=fs)
    ax2.tick_params(axis="y", length=0)
    ST.xgrid(ax2)
    ST.despine_axes(ax2)
    ax2.set_xlabel("judged frames per molecule (circle: median, line to the 90th percentile, tick: mean)")
    ST.panel_letter(fig, "b", 2, 76)
    ftf_numcols(ax2, fig, ST, y, [("median", [f0(fr[t][6]) for t in T]), ("mean", [f1(fr[t][5]) for t in T]),
                                  ("p90", [f0(fr[t][7]) for t in T]), ("one (%)", [f1(fr[t][8]) for t in T])],
                112.0, 17.5, fs)
    return save(ST, fig, "si_ftool_frame_count")


# ============================================================================ chemical space (ligand class, metal)
def ftf_mm_per_pt(ST):
    """millimetres per DRAWN point (text sizes in TYPO are drawn sizes)."""
    return 25.4 / 72.0


def ftf_chemspace(d, ST, save, heatmap, m="clean_pct", name="si_ftool_chemspace"):
    """One figure per definition of a clean molecule: (a) tools x ligand classes, (b) tools x centre metals."""
    T = d["ready"]
    fs = ftf_fs(ST)
    pitch = max(4.0, 1.25 * fs * ftf_mm_per_pt(ST))
    ph, lab, head, right = pitch * len(T), 44.0, 27.0, 16.0
    mlab = {"clean_pct": "molecules with ≥ 1 clean frame (%)",
            "nohard_pct": "molecules without any hard frame (%)"}[m]
    panels = [("ligand", d["lig_order"], f"{mlab}, by ligand class"),
              ("metal", d["metals"], f"{mlab}, by centre metal")]
    fig = ST.house_figure("double", len(panels) * (ph + head) + 4)
    cmap = ftf_cmap("Blues")
    for k, (kind, keys, ttl) in enumerate(panels):
        y0 = 2 + k * (ph + head) + head
        ax = fig.add_axes(ST.mm_rect(fig, lab, y0, 183.0 - lab - right, ph))
        A = np.full((len(T), len(keys)), np.nan)
        for i, t in enumerate(T):
            for j, g in enumerate(keys):
                s = d["chem"].get((kind, g, t)) or {}
                if s.get(m) is not None:
                    A[i, j] = s[m]
        heatmap(ax, A, cmap=cmap, norm=Normalize(0, 100))
        for i in range(len(T)):
            for j in range(len(keys)):
                if np.isfinite(A[i, j]):
                    ftf_cell(ax, i, j, A[i, j], fs)
        ns = [(d["chem"].get((kind, g, T[0])) or {}).get("n", 0) for g in keys]
        ax.set_xticks(range(len(keys)))
        ax.set_xticklabels([f"{g} ({n})" for g, n in zip(keys, ns)], rotation=40, ha="left", rotation_mode="anchor",
                           fontsize=fs)
        ax.xaxis.tick_top()
        ax.tick_params(length=0)
        ax.set_yticks(range(len(T)))
        ax.set_yticklabels([d["name"][t] for t in T], fontsize=fs)
        ST.panel_head(fig, "ab"[k], 2, y0 - head + 0.5, ttl)
    return save(ST, fig, name)


# ============================================================================ hard-finding types by class
def ftf_taxonomy(d, ST, save, heatmap, tools=None, name="si_ftool_taxonomy"):
    """Hard-finding types by structural and ligand class, one panel per tool, every cell with its value; drawn
    for four tools per figure (two panels per row) so that two-digit values fit at the print floor
    (SI cut 26.11.2026). One colour scale over all tools."""
    T, types, groups = (tools or d["ready"]), d["tax_types"], d["tax_groups"]
    fs = ftf_fs(ST)
    letters = "ABCDEFGHIJ"[:len(types)]
    pitch = max(3.7, 1.25 * fs * ftf_mm_per_pt(ST))
    ncol = 2
    nrow = int(np.ceil(len(T) / ncol))
    lab, gap, cbw, top, vgap = 42.0, 2.6, 12.0, 6.0, 14.0
    pw = (183.0 - lab - cbw - (ncol - 1) * gap) / ncol
    ph = pitch * len(groups)
    key_h = 3 * fs * ftf_mm_per_pt(ST) * 1.25
    fig = ST.house_figure("double", top + nrow * (ph + vgap) + key_h + 2)
    vmax = 0.0
    for (g_k, g, n) in groups:
        for t in d["ready"]:
            sh = (d["tax"].get((g, t)) or {}).get("sh") or {}
            vmax = max(vmax, max([sh.get(ty, 0.0) for ty in types] + [0.0]))
    vmax = float(np.ceil(vmax / 10.0) * 10)
    cmap = ftf_cmap("Reds")
    im = None
    nstruct = sum(1 for g in groups if g[0] == "structural class")
    for k, t in enumerate(T):
        r, c = divmod(k, ncol)
        x0, y0 = lab + c * (pw + gap), top + r * (ph + vgap) + 5
        ax = fig.add_axes(ST.mm_rect(fig, x0, y0, pw, ph))
        A = np.full((len(groups), len(types)), np.nan)
        for i, (_gk, g, _n) in enumerate(groups):
            sh = (d["tax"].get((g, t)) or {}).get("sh")
            if sh is not None:
                A[i] = [sh.get(ty, 0.0) for ty in types]
        im = heatmap(ax, A, cmap=cmap, norm=Normalize(0, vmax))
        for i in range(len(groups)):
            if not np.all(np.isfinite(A[i])):
                continue
            jmax = int(np.argmax(A[i])) if A[i].max() > 0 else -1
            for j in range(len(types)):
                v = A[i, j]
                ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=fs,
                        fontweight="bold" if j == jmax else "normal",
                        color="white" if v > 0.6 * vmax else "#333333")
        ax.axhline(nstruct - 0.5, color=ST.PALETTE["ink"], lw=0.6)
        ax.set_xticks(range(len(types)))
        ax.set_xticklabels(list(letters), fontsize=fs)
        ax.xaxis.tick_top()
        ax.tick_params(length=0, pad=1)
        ax.set_yticks(range(len(groups)))
        ax.set_yticklabels([f"{g.replace('<=', '≤').replace('>=', '≥').replace('(eta)', '(η)')} ({n})"
                            for _gk, g, n in groups] if c == 0 else [], fontsize=fs)
        ax.set_title({"architector_norelax": "Archit., no rel."}.get(t, ftf_short(d, t)), fontsize=ST.TYPO.title,
                     pad=fs * 1.4, color=ST.PALETTE["ink"], loc="left")
    cax = fig.add_axes(ST.mm_rect(fig, 183.0 - cbw + 3, top + 5, 2.2, ph))
    cb = fig.colorbar(im, cax=cax)
    ST.vector_colorbar(cb)
    cb.set_label("frames (%)", fontsize=ST.TYPO.label)
    key = ";  ".join(f"{l} {ftf_fname(ty)}" for l, ty in zip(letters, types)) + ";  bold: largest class of a row"
    from textwrap import wrap
    fig.text(0.01, (key_h + 1) / (fig.get_size_inches()[1] * 25.4), "\n".join(wrap(key, 100)), ha="left", va="top",
             fontsize=fs, color=ST.PALETTE["ink"])
    return save(ST, fig, name)


def ftf_print_floor(ST, floor_pt=7.0):
    """Raise every text size of the house style to at least floor_pt on the printed page (these SI figures print
    at \\textwidth); returns the style section to restore afterwards."""
    import os
    import yaml
    p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures", "figures_config.yaml")
    st = (yaml.safe_load(open(p)) or {}).get("style") or {} if os.path.exists(p) else {}
    import copy
    st2 = copy.deepcopy(st)
    f = st2.setdefault("font", {})
    for k in ("base", "small", "min", "label", "title"):
        f[k] = max(float(f.get(k, 0) or 0), floor_pt)
    ST.apply_house_style(st2)
    return st


def draw_all(d, ST, save, heatmap):
    out = []
    restore = ftf_print_floor(ST)
    try:
        jobs = [lambda: ftf_hard_classes(d, ST, save), lambda: ftf_classes(d, ST, save, heatmap),
                lambda: ftf_metal_cn(d, ST, save, heatmap), lambda: ftf_dcount(d, ST, save),
                lambda: ftf_isomers(d, ST, save), lambda: ftf_frame_count(d, ST, save)]
        if d.get("chem"):
            jobs += [lambda: ftf_chemspace(d, ST, save, heatmap),
                     lambda: ftf_chemspace(d, ST, save, heatmap, "nohard_pct", "si_ftool_chemspace_nohard"),
                     lambda: ftf_taxonomy(d, ST, save, heatmap, d["ready"][:4], "si_ftool_taxonomy_a"),
                     lambda: ftf_taxonomy(d, ST, save, heatmap, d["ready"][4:8], "si_ftool_taxonomy_b"),
                     lambda: ftf_taxonomy(d, ST, save, heatmap, d["ready"][8:], "si_ftool_taxonomy_c")]
        for f in jobs:
            r = f()
            out += list(r) if isinstance(r, (list, tuple)) else ([r] if r else [])
    finally:
        ST.apply_house_style(restore)
    return [p for p in out if isinstance(p, str)]
