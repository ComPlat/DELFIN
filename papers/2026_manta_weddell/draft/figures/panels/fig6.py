"""Figure 6 (printed as Fig. 6) -- scale: the frozen build on the full input set, one WEDDELL reading.

Data panels b-d come from the full-set reading (24.11.2026, agent_workspace FREEZE2_AUSWERTUNG/fullset_scale.py:
the pool definitions applied to every molecule of the input set; registry curated.freeze2_fullset).

a  structural-class examples across chemical space (built frames without hard finding; vector
   ball-and-stick as in the other main figures, all H, metal bonds from the SMILES graph, one scale); read from the
   local candidates figures/assets/fig6_class_examples/EX-* (frame, input SMILES, public metadata; exported once by
   figures/tools/fig6a_export_class_examples_2026_12_01.py), so the panel needs no private file
b  hard-frame fraction per metal and coordination number (by_metal_cn_fullset[_per_molecule].csv)
c  wall time per built entry, per build path (runtime_fullset_hist.csv, counts on the panel's bins)
d  headline numbers of the full run (curated.freeze2_fullset, curated.frzdet)
"""
from __future__ import annotations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

import style as S
from lib.chem import formula_mathtext
from lib.molecules import place_scenes_common_scale
from lib.schematic import canvas, label, line_h, lw_scale, rbox, wrap_mm


# ---------------------------------------------------------------- layout constants (mm)
MARGIN = 2.0      # outer margin left/right
GUTTER = 3.0      # gap between the example boxes (also between the two rows of panel a)
PAD = 1.8         # inner padding of every box
MOL_H = 30.0      # molecule cell height (32 in two rows of panel a until 24.11.2026) (40 before the design pass of 23.11.2026, with AX_H 42: the figure was
                  # 207 mm high and printed at 0.653 of its width, its text below the 5.8 pt floor)
AX_H = 40.0       # axes height of b and c


def make_figure(fc):
    F = fc.fig_cfg("fig6")
    P, L = S.PALETTE, S.LABELS
    fs = S.TYPO.small
    lh = line_h(fs, 1.12)
    k_lw = lw_scale()
    # panel a: the examples in two rows, one per build path (constructor above, force-field path
    # below, as in the caption), on one column grid; a shorter row is centred
    ex = fc.pick("class_examples", "EX", n=5)
    rows_a = [[c for c in ex if c["meta"].get("path") == "FFFREI"],
              [c for c in ex if c["meta"].get("path") != "FFFREI"]]
    rows_a = [r for r in rows_a if r] or [[]]
    # one row (24.11.2026): constructor examples first, then the legacy path; two rows made the figure 184 mm high,
    # and with its caption it printed at about 0.77 of the text width, its text below the print floor
    rows_a = [[c for r in rows_a for c in r]]
    ncol = max(max(len(r) for r in rows_a), 1)
    TOP = 1.0 + S.TYPO.panel * S.PT_MM * 1.2 + lh + 1.0      # below the title and its subtitle line
    TXT = 3 * lh + 1.0                                       # three text lines under the molecule
    HA = PAD + MOL_H + TXT + PAD
    A_BOT = TOP + len(rows_a) * HA + (len(rows_a) - 1) * GUTTER
    R2 = A_BOT + 6.5                                         # panel letters of b-d
    AXT = R2 + S.TYPO.panel * S.PT_MM * 1.2 + 2 * lh + 1.6   # axes top of b-d (title, tag line, note line)
    fig = S.house_figure(F.get("width", "double"), AXT + AX_H + 24.5)
    ax0, W, H = canvas(fig)

    def T(y):
        return H - y

    # ------------------------------------------------------------------ a: class examples
    n_c = sum(1 for c in ex if c["meta"].get("path") == "FFFREI")
    S.panel_head(fig, "a", 1.0, 1.0, "Across chemical space: frames without hard finding from both build paths")
    ax0.text(1.0 + S.title_dx_mm(), T(1.0 + S.TYPO.panel * S.PT_MM * 1.2),
             f"{n_c} constructor, {len(ex) - n_c} force-field path (share not matched)",
             fontsize=fs, ha="left", va="top", color=P["ink3"])
    WB = (W - 2 * MARGIN - (ncol - 1) * GUTTER) / ncol
    scenes, cells = [], []
    i = 0
    for q, row in enumerate(rows_a):
        top = TOP + q * (HA + GUTTER)
        x0 = MARGIN + (ncol - len(row)) * (WB + GUTTER) / 2
        for j, c in enumerate(row):
            x = x0 + j * (WB + GUTTER)
            m = c["meta"]
            pc = P["constructor"] if m.get("path") == "FFFREI" else P["legacy"]
            rbox(ax0, x, T(top + HA), WB, HA, colour=P["rule"], fill=0, fc="white", lw=0.5)
            scenes += fc.scene_set("fig6", [(c, "main", c["frames"]["main"], f"class_{ex.index(c) + 1}")],
                                   highlight="none")
            cells.append((x + PAD, T(top + PAD + MOL_H), WB - 2 * PAD, MOL_H))
            yt = top + PAD + MOL_H + 0.6
            cls = ((fc.cfg.get("molecules") or {}).get(c["id"]) or {}).get("class_label") or m.get("example_class", "")
            ax0.text(x + WB / 2, T(yt), cls, fontsize=fs, fontweight="bold",
                     ha="center", va="top", color=P["ink"], zorder=6)
            ax0.text(x + WB / 2, T(yt + lh), formula_mathtext(m["formula"], m.get("charge") or 0),
                     fontsize=fs, ha="center", va="top", color=P["ink2"], zorder=6)
            ax0.text(x + WB / 2, T(yt + 2 * lh + 0.2), "constructor" if m.get("path") == "FFFREI" else "force-field path",
                     fontsize=fs, ha="center", va="top", color=pc, zorder=6)
            i += 1
    if scenes:
        place_scenes_common_scale(ax0, scenes, cells, pad=0.4)     # one scale for all examples

    y_tag = R2 + S.TYPO.panel * S.PT_MM * 1.2
    # ------------------------------------------------------------------ b: metal x CN heat map
    mc = fc.table("by_metal_cn_fullset.csv") or []
    nmax = int(F.get("metals_max", 14))
    metals = []
    for r in mc:
        if r["metal"] not in metals:
            metals.append(r["metal"])
    metals = metals[:nmax]
    cns = sorted({r["cn"] for r in mc if r["metal"] in metals})
    A = np.full((len(cns), len(metals)), np.nan)
    N = np.zeros_like(A)
    for r in mc:
        if r["metal"] in metals:
            A[cns.index(r["cn"]), metals.index(r["metal"])] = r["hard_frame_pct"]
            N[cns.index(r["cn"]), metals.index(r["metal"])] = r["n_systems"]
    ax = fig.add_axes(S.mm_rect(fig, 12, AXT, 66, AX_H))
    S.panel_head(fig, "b", 1.0, R2, "Hard frames by metal and coordination number")
    FS = fc.num("curated.freeze2_fullset") or {}

    def grp(n):
        return f"{int(n):,}".replace(",", "\u00a0")   # no-break space: a number never splits at a line end

    def sub_line(x_mm, y_mm, text):
        fig.text((x_mm + S.title_dx_mm()) / W, 1 - y_mm / H, text, fontsize=fs, color=P["ink3"], va="top")

    sub_line(1.0, y_tag + 0.4, "full input set, each molecule once; one WEDDELL reading")
    sub_line(1.0, y_tag + lh + 0.4, f"cells with ≥ 10 {fc.unit()}; metals ordered by their largest cell")
    cmap = LinearSegmentedColormap.from_list("hard", ["#FFF5EB", "#FDAE6B", "#D55E00", "#7F2704"])
    im = ax.pcolormesh(np.arange(len(metals) + 1) - 0.5, np.arange(len(cns) + 1) - 0.5, np.ma.masked_invalid(A),
                       cmap=cmap, vmin=0, vmax=100, edgecolors="white", linewidth=0.5 * k_lw)   # vector cells with a thin white gap, no bitmap
    ax.invert_yaxis()
    import matplotlib.patheffects as _pe
    for (i, j), v in np.ndenumerate(A):
        if not np.isnan(v):
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=fs,
                    color="white" if v > 60 else P["ink"],
                    path_effects=[_pe.withStroke(linewidth=1.0, foreground=cmap(v / 100.0))])
    ax.set_xticks(range(len(metals)))
    ax.set_xticklabels(metals, fontsize=fs)
    ax.set_yticks(range(len(cns)))
    ax.set_yticklabels([str(c) for c in cns], fontsize=fs)
    ax.set_ylabel("coordination number")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cax = fig.add_axes(S.mm_rect(fig, 79.5, AXT, 1.8, AX_H))
    cb = fig.colorbar(im, cax=cax)
    S.vector_colorbar(cb, k_lw, fs)          # vector colour bar without seams
    cb.set_label("hard frames (%)", fontsize=fs, labelpad=1.0)

    # ------------------------------------------------------------------ c: runtime per path
    # runtime_fullset_hist.csv: wall time of every built entry of the full run as it ran (server and cluster,
    # no build cache), counted on this panel's bins per build path by FREEZE2_AUSWERTUNG/fullset_scale.py;
    # an entry's path is the constructor when it carries constructor frames (its legacy frames' time included)
    rh = fc.table("runtime_fullset_hist.csv") or []
    ax = fig.add_axes(S.mm_rect(fig, 104, AXT, 31, AX_H))
    S.panel_head(fig, "c", 92.0, R2, "Wall time per entry", title_w_mm=46 - S.title_dx_mm())
    sub_line(92.0, y_tag + 0.4, "full input set, built entries")
    if rh:
        from matplotlib.lines import Line2D
        hh, ll = [], []
        for ck in ("constructor", "legacy"):
            rr = [r for r in rh if r["builder_path"] == ck]
            if not rr:
                continue
            edges = np.array([r["bin_lo_s"] for r in rr] + [rr[-1]["bin_hi_s"]])
            cnt = np.array([r["n_entries"] for r in rr], float)
            ax.stairs(100.0 * cnt / cnt.sum(), edges, color=P[ck], lw=0.75 * k_lw)
            hh.append(Line2D([], [], color=P[ck], lw=0.75 * k_lw))
            ll.append(f"{L[ck]} (median {FS['time_median_' + ck + '_s']:.0f} s)")   # n per path in the figure legend (caption)
        ax.set_xscale("log")
        ax.set_xlabel("seconds\n(as run, server and cluster)", linespacing=1.05)   # break at the parenthesis
        ax.set_ylabel("entries per bin (%)")
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        # legend under the axis label (the histograms fill the axes); line handles, not boxes
        ax.legend(hh, ll, loc="upper left", fontsize=fs, bbox_to_anchor=(-0.32, -0.36), frameon=False, ncol=1,
                  handlelength=1.2, borderaxespad=0.0)
        S.ygrid(ax)
    else:
        S.placeholder_panel(ax, "wall time per entry", "pending", tag="pending")

    # ------------------------------------------------------------------ d: headline of the full run
    # one value line (bold) and its label (grey, wrapped) per item; every number from the registry
    S.panel_head(fig, "d", 139.5, R2, "Full input set")
    xd = 139.5 + S.title_dx_mm()
    wd = W - MARGIN - xd
    det = fc.num("curated.frzdet") or {}

    def pc(k):
        return f"{FS[k]:.1f}\u00a0%"

    items = [
        (pc("built_pct_all"), f"of {grp(FS['molecules'])} molecules built"),
        (f"{FS['one_clean_pct_all']:.1f} % | {FS['one_clean_pct_read']:.1f} %",
         "with a frame free of hard findings: of all | of read molecules"),
        (f"{FS['hard_pooled_pct']:.1f} % | {FS['hard_mean_pct']:.1f} %", "hard frames: pooled | mean per molecule"),
        (pc("constructor_share_pct"), f"built with constructor frames ({pc('frames_constructor_pct')} of frames)"),
        (pc("crystal_isomer_pct"), f"crystal isomer built ({grp(FS['crystal_determinable'])} determinable)"),
        (f"{FS['time_median_s']:.0f} s", f"median per built entry; {pc('timeout_pct')} hit the limit"),
        (f"{grp(det['identical'])} / {grp(det['comparable'])}", "pool built twice: identical; full set not repeated"),
    ]
    lines = [(v, wrap_mm(t, wd, fs).split("\n")) for v, t in items]
    y0, y1 = y_tag + 0.4, AXT + AX_H + 22.0      # down to the foot of the figure (left of it: c's legend)
    used = sum(line_h(S.TYPO.base, 1.15) + len(t) * lh for _, t in lines)
    gap = max(0.6, (y1 - y0 - used) / max(1, len(lines) - 1))
    y = y0
    for v, t in lines:
        ax0.text(xd, T(y), v, fontsize=S.TYPO.base, fontweight="bold", ha="left", va="top", color=P["ink"])
        y += line_h(S.TYPO.base, 1.15)
        for s in t:
            ax0.text(xd, T(y), s, fontsize=fs, ha="left", va="top", color=P["ink3"])
            y += lh
        y += gap
    return fc.save(fig, "fig6_scale")
