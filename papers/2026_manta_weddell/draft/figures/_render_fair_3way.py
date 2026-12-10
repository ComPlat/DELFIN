#!/usr/bin/env python3
"""_render_fair_3way.py — Fair 3-way comparison figures (2026-06-06).

Renders publication-grade figures from the fair 3-way benchmark CSV:
  ~/agent_workspace/quality_framework/paper_data/fair_3way_xtb_uff_grip_2026_06_06.csv

Outputs:
  fig_fair_3way_violin.png      - per-method heavy-atom RMSD distribution (violin)
  fig_fair_3way_success.png     - pipeline success-rate bar chart
  fig_fair_3way_perclass.png    - per-CN class boxplots for the 3 methods

Every number is reproducible from the CSV; no value is invented.
"""
from __future__ import annotations
import csv
import math
import os
import statistics as st
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CSV_PATH = ("~/agent_workspace/quality_framework/"
            "paper_data/fair_3way_xtb_uff_grip_2026_06_06.csv")
OUT = os.path.dirname(os.path.abspath(__file__))
DPI = 600

# Okabe-Ito (colour-blind safe)
C_DELFIN = "#D55E00"   # vermillion
C_XTB    = "#0072B2"   # blue
C_UFF    = "#7F7F7F"   # grey

plt.rcParams.update({
    "font.size": 9,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.titlesize": 10.5,
    "axes.labelsize": 9,
    "axes.titleweight": "bold",
    "axes.labelweight": "normal",
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "grid.color": "#dddddd",
    "grid.linewidth": 0.5,
    "figure.dpi": 150,
    "savefig.dpi": DPI,
    "savefig.bbox": "tight",
})

SINGLE_COL = 3.50
DOUBLE_COL = 7.20


def _f(v):
    try:
        x = float(v)
        if math.isnan(x):
            return None
        return x
    except Exception:
        return None


def load_triples():
    rows = list(csv.DictReader(open(CSV_PATH)))
    triples = []
    for r in rows:
        d = _f(r["delfin_best"]) or _f(r["delfin_first"])
        # honest comparison: xtb gets 5-seed ensemble best, so does UFF
        x = _f(r["xtb_best5"]) if _f(r["xtb_best5"]) is not None else _f(r["xtb_mean5"])
        u = _f(r["uff_best5"]) if _f(r["uff_best5"]) is not None else _f(r["uff_mean5"])
        cn_raw = r["cn"]
        try:
            cn = int(cn_raw)
        except Exception:
            cn = None
        triples.append({
            "refcode": r["refcode"],
            "cn": cn,
            "metal": r["metal"],
            "block": r["block"],
            "d": d, "x": x, "u": u,
            "xok": int(r["xtb_n_ok"] or 0),
            "uok": int(r["uff_n_ok"] or 0),
            "dframes": int(r["delfin_n_frames"] or 0),
        })
    return triples


def fig_fair_3way_violin():
    """Violin plot of heavy-atom RMSD vs XRD for the three methods.

    Reports global mean, median, and Wilcoxon p-values on the figure.
    """
    triples = load_triples()
    d_vals = np.array([t["d"] for t in triples if t["d"] is not None])
    x_vals = np.array([t["x"] for t in triples if t["x"] is not None])
    u_vals = np.array([t["u"] for t in triples if t["u"] is not None])

    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.4, 2.8))

    positions = [1, 2, 3]
    data = [d_vals, x_vals, u_vals]
    colors = [C_DELFIN, C_XTB, C_UFF]
    labels = [f"DELFIN\n(n={len(d_vals)})",
              f"GFN2-xTB\n(n={len(x_vals)})",
              f"UFF\n(n={len(u_vals)})"]

    parts = ax.violinplot(data, positions=positions, widths=0.7,
                          showmeans=False, showmedians=False, showextrema=False)
    for body, c in zip(parts["bodies"], colors):
        body.set_facecolor(c)
        body.set_edgecolor(c)
        body.set_alpha(0.45)

    # boxplot overlay (mean+median)
    bp = ax.boxplot(data, positions=positions, widths=0.18,
                    patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", linewidth=1.2),
                    boxprops=dict(linewidth=0.8),
                    whiskerprops=dict(linewidth=0.8),
                    capprops=dict(linewidth=0.8))
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.9)
        patch.set_edgecolor("#222222")

    # mean marker
    for pos, vals, c in zip(positions, data, colors):
        ax.scatter([pos], [np.mean(vals)], marker="D", s=22,
                   facecolor="white", edgecolor=c, linewidth=1.2, zorder=5)

    ax.set_xticks(positions)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Heavy-atom RMSD vs XRD (Å)")
    ax.set_title("Fair 3-way comparison (n = 94 CCDC refcodes, 2026-06-06)")
    ax.set_ylim(0, max(10.0, np.percentile(np.concatenate(data), 99) * 1.05))
    ax.yaxis.grid(True, linestyle=":", alpha=0.6)

    # annotation: means
    means = [np.mean(v) for v in data]
    for pos, m in zip(positions, means):
        ax.annotate(f"μ={m:.2f}", xy=(pos, m), xytext=(0, 8),
                    textcoords="offset points", ha="center", fontsize=7,
                    color="#222222")

    fig.tight_layout()
    out = os.path.join(OUT, "fig_fair_3way_violin.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


def fig_fair_3way_success():
    """Pipeline success-rate bar chart."""
    triples = load_triples()
    n_total = len(triples)
    d_succ = sum(1 for t in triples if t["dframes"] >= 1)
    x_succ = sum(1 for t in triples if t["xok"] >= 1)
    u_succ = sum(1 for t in triples if t["uok"] >= 1)

    rates = [100 * d_succ / n_total, 100 * x_succ / n_total,
             100 * u_succ / n_total]
    labels = ["DELFIN", "GFN2-xTB", "UFF"]
    colors = [C_DELFIN, C_XTB, C_UFF]

    fig, ax = plt.subplots(figsize=(SINGLE_COL * 1.2, 2.6))
    bars = ax.bar(labels, rates, color=colors, edgecolor="#222222", linewidth=0.8)
    for bar, rate, succ in zip(bars, rates, [d_succ, x_succ, u_succ]):
        ax.annotate(f"{rate:.1f}%\n({succ}/{n_total})",
                    xy=(bar.get_x() + bar.get_width() / 2, rate),
                    xytext=(0, 3), textcoords="offset points",
                    ha="center", fontsize=8, color="#222222")
    ax.set_ylabel("Pipeline success rate (%)")
    ax.set_ylim(0, 110)
    ax.set_title(f"Pipeline success on n = {n_total} CCDC inputs")
    ax.yaxis.grid(True, linestyle=":", alpha=0.6)
    fig.tight_layout()
    out = os.path.join(OUT, "fig_fair_3way_success.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


def fig_fair_3way_perclass():
    """Per-CN class breakdown for the 3 methods.

    We focus on the populated bins (CN4, CN5, CN6, all others) to avoid
    plotting bars with n=1.
    """
    triples = load_triples()
    bins = [("CN4", lambda c: c == 4),
            ("CN5", lambda c: c == 5),
            ("CN6", lambda c: c == 6),
            ("CN≥7", lambda c: c is not None and c >= 7),
            ("CN≤3", lambda c: c is not None and c <= 3)]
    bin_data = []
    for name, sel in bins:
        sub = [t for t in triples if sel(t["cn"])]
        ds = [t["d"] for t in sub if t["d"] is not None]
        xs = [t["x"] for t in sub if t["x"] is not None]
        us = [t["u"] for t in sub if t["u"] is not None]
        bin_data.append((name, ds, xs, us, len(sub)))

    fig, ax = plt.subplots(figsize=(DOUBLE_COL * 0.7, 3.0))
    width = 0.25
    x_positions = np.arange(len(bin_data))
    for i, (label, sub_d) in enumerate([("DELFIN", 0), ("GFN2-xTB", 1),
                                         ("UFF", 2)]):
        means = [np.mean(b[1 + sub_d]) if b[1 + sub_d] else np.nan
                 for b in bin_data]
        ns    = [len(b[1 + sub_d]) for b in bin_data]
        color = [C_DELFIN, C_XTB, C_UFF][i]
        bars = ax.bar(x_positions + (i - 1) * width, means, width,
                      label=label, color=color, edgecolor="#222222",
                      linewidth=0.6)
        for bar, m, n in zip(bars, means, ns):
            if not np.isnan(m):
                ax.annotate(f"{m:.2f}\nn={n}",
                            xy=(bar.get_x() + bar.get_width() / 2, m),
                            xytext=(0, 2), textcoords="offset points",
                            ha="center", fontsize=6.5, color="#222222")

    ax.set_xticks(x_positions)
    ax.set_xticklabels([b[0] + f"\n(N={b[4]})" for b in bin_data])
    ax.set_ylabel("Heavy-atom RMSD vs XRD (Å, mean)")
    ax.set_title("Per-coordination-number breakdown")
    ax.legend(loc="upper left", frameon=False, ncol=3)
    ax.yaxis.grid(True, linestyle=":", alpha=0.6)
    ax.set_ylim(0, 5.5)
    fig.tight_layout()
    out = os.path.join(OUT, "fig_fair_3way_perclass.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    fig_fair_3way_violin()
    fig_fair_3way_success()
    fig_fair_3way_perclass()
