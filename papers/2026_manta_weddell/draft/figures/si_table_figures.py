#!/usr/bin/env python3
"""si_table_figures.py -- three Supplementary figures drawn from the aggregate tables only.

    python figures/si_table_figures.py            # all three
    python figures/si_table_figures.py --only d   # one (b, d, e)

Reads data/tables/*.csv and data/paper_numbers.json (written by data/build_paper_data.py) and
draws, in the house style of the main figures (figures/style, figures_config.yaml):

  figures/new/fig_b_hard_classes_vs_crystal   hard-finding classes per path against the clean crystals
  figures/new/fig_d_structural_classes        hard frames and clean molecules by class, per path,
                                              95 % per-molecule bootstrap intervals (class_hard_clean_ci)
  figures/new/fig_e_landing_trajectory_PRELIMINARY_mixed_eye
                                              absolute counts across the landings, four readings

No private data and no recomputation: every number comes from the tables.  data/build_paper_data.py
calls this script after it has written the tables, so the figures always follow the tables.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import style as S  # noqa: E402
from lib.labels import finding_name  # noqa: E402

TDIR = os.path.join(REPO, "data", "tables")
FDIR = os.path.join(HERE, "new")
TEXTWIDTH_MM = 131.0          # \textwidth of the manuscript (372 pt)
PATHS = (("FF-free constructor", "constructor"), ("legacy FF path", "legacy"), ("all systems", "all"))
CLASS_LABEL = {"CN <= 3": "CN ≤ 3", "CN 4": "CN 4", "CN 5": "CN 5", "CN 6": "CN 6", "CN >= 7": "CN ≥ 7",
               "hapto (eta)": "hapto (η)", "multinuclear": "multi-\nnuclear",
               "monodentate only": "monodentate\nonly", "bidentate": "bidentate", "tridentate": "tridentate",
               "tetradentate+": "tetra-\ndentate+"}
# the four readings of Supplementary Fig. 'trajectory' (caption of si_trajectories.tex)
FLAT_LABEL = {"CN <= 3": "CN ≤ 3", "CN >= 7": "CN ≥ 7", "hapto (eta)": "hapto (η)", "multinuclear": "multinuclear",
              "monodentate only": "monodentate only", "tetradentate+": "tetradentate or higher"}
SERIES_LABEL = {"RV4 reading (18.09)": "reading of day 80 (before version 16)",
                "RV8 reading (20.09)": "WEDDELL version 16",
                "RV10 reading (ship stand 19.09)": "version 19 (ship state of day 81)",
                "RV12 reading (EYE24, champion)": "version 24 (shipped configuration)"}
STAGE_LABEL = {"L5 + later (27.09)": "L5 and later"}


def table(name):
    p = os.path.join(TDIR, name)
    if not os.path.exists(p):
        return []
    out = []
    for r in csv.DictReader(open(p)):
        d = {}
        for k, v in r.items():
            try:
                d[k] = float(v) if v not in ("", None) else None
            except ValueError:
                d[k] = v
        out.append(d)
    return out


def house(drawn_mm, include_frac):
    """House style for a figure drawn ``drawn_mm`` wide and printed at ``include_frac`` x \\textwidth."""
    import yaml
    st = (yaml.safe_load(open(os.path.join(HERE, "figures_config.yaml"))) or {}).get("style") or {}
    S.apply_house_style(st, print_scale=include_frac * TEXTWIDTH_MM / drawn_mm)


def save(fig, name):
    return S.save_all_formats(fig, FDIR, name, formats=("pdf", "png", "svg"), dpi=600)


def wrap_lbl(s):
    return CLASS_LABEL.get(s, s)


# ------------------------------------------------------------------------------------------- b
def fig_b():
    rows = table("hard_classes_top12_per_molecule.csv")
    if not rows:
        return []
    pn = json.load(open(os.path.join(REPO, "data", "paper_numbers.json")))
    n_xtal = (pn.get("crystal_floor.n_clean_crystals") or {}).get("value")
    house(120.0, 0.85)
    P = S.PALETTE
    fig = S.house_figure("onehalf", 84)
    ax = fig.add_axes(S.mm_rect(fig, 44, 5, 70, 68))
    y = np.arange(len(rows))
    for i, r in enumerate(rows):
        xs = [r["rate_ffree_pct"], r["rate_legacy_pct"], r["rate_all_pct"], r["rate_clean_crystal_pct"]]
        ax.plot([min(x for x in xs if x is not None), max(x for x in xs if x is not None)], [i, i],
                color=P["rule"], lw=0.5 / S.TYPO.print_scale, zorder=1)
    ax.plot([r["rate_ffree_pct"] for r in rows], y, "o", color=P["constructor"], ms=3.2, mec="none", zorder=3,
            label=S.LABELS["constructor"])
    ax.plot([r["rate_legacy_pct"] for r in rows], y, "s", color=P["legacy"], ms=3.0, mec="none", zorder=3,
            label=S.LABELS["legacy"])
    ax.plot([r["rate_all_pct"] for r in rows], y, "D", mfc="white", mec=P["all"], ms=2.8, mew=0.7, zorder=2,
            label="All molecules")
    ax.plot([r["rate_clean_crystal_pct"] for r in rows], y, "|", color=P["crystal"], ms=6, mew=1.2, zorder=4,
            label=f"Clean crystals (n = {n_xtal:.0f})" if n_xtal else "Clean crystals")
    ax.set_yticks(y)
    ax.set_yticklabels([finding_name(r["finding_class"]) for r in rows])
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xlim(0, None)
    ax.set_xlabel("frames carrying the finding (%)")
    S.xgrid(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="lower right", frameon=False, handletextpad=0.4, borderaxespad=0.2)
    # no status tag since 24.11.2026: frozen build, final WEDDELL version
    return save(fig, "fig_b_hard_classes_vs_crystal")


# ------------------------------------------------------------------------------------------- d
def fig_d(min_n=10):
    ci = table("class_hard_clean_ci_per_molecule.csv")
    if not ci:
        return []
    house(183.0, 1.0)
    P = S.PALETTE
    fig = S.house_figure("double", 150)
    groups = [("structural class", ["CN <= 3", "CN 4", "CN 5", "CN 6", "CN >= 7", "hapto (eta)", "multinuclear"],
               "Structural class (SMILES graph)"),
              ("max. denticity", ["monodentate only", "bidentate", "tridentate", "tetradentate+"],
               "Largest denticity (mononuclear, not hapto)")]
    metrics = (("hard_frame_pct", "hard_ci_lo", "hard_ci_hi", "frames (%)", "Hard frames"),
               ("clean_system_pct_built", "clean_ci_lo", "clean_ci_hi", "molecules (%)", "Clean molecules"))
    w = 0.27
    letters = iter("abcd")
    for row, (grp, order, gttl) in enumerate(groups):
        for col, (key, lo_k, hi_k, ylab, mttl) in enumerate(metrics):
            x0, y0 = 16, 9 + (2 * row + col) * 34.5
            ax = fig.add_axes(S.mm_rect(fig, x0, y0 + 5, 164, 19))
            S.panel_head(fig, next(letters), 1.0, y0 - 1, f"{mttl} by {gttl[0].lower() + gttl[1:]}")
            xs = np.arange(len(order))
            ns = {}
            for j, (pname, ck) in enumerate(PATHS):
                for i, c in enumerate(order):
                    r = next((r for r in ci if r["grouping"] == grp and r["class"] == c
                              and r["builder_path"] == pname), None)
                    n = int(r["n_systems"] or 0) if r else 0
                    ns[(c, ck)] = n
                    if not r or n < min_n or r.get(key) is None:
                        continue
                    xx = i + (j - 1) * w
                    ax.bar(xx, r[key], width=w * 0.92, color=P[ck], lw=0, zorder=2,
                           label=(S.LABELS[ck] if ck != "all" else "All molecules") if (i == 1 and row == 0
                                                                                        and col == 0) else None)
                    if r.get(lo_k) is not None:
                        ax.plot([xx, xx], [r[lo_k], r[hi_k]], color=P["ink"], lw=0.5 / S.TYPO.print_scale, zorder=3)
            ax.set_xticks(xs)
            ax.set_xticklabels([f"{FLAT_LABEL.get(c, c)}\n{ns[(c, 'constructor')]} | {ns[(c, 'legacy')]}"
                                for c in order],
                               linespacing=1.05)
            ax.tick_params(axis="x", length=0)
            ax.set_ylim(0, 100)
            ax.set_ylabel(ylab)
            S.ygrid(ax)
    h, l_ = fig.axes[0].get_legend_handles_labels()
    fig.legend(h, l_, loc="upper left", bbox_to_anchor=(1.0 / 183, 1.0), ncol=3, frameon=False,
               handlelength=1.0, columnspacing=1.2)
    fig.text(0.005, 0.004, "under each class: molecules on the constructor | force-field path;\nbars omitted below "
             f"{min_n} molecules; whiskers: 95 % per-molecule bootstrap interval", ha="left", va="bottom",
             fontsize=S.TYPO.small, color=P["ink2"])
    # no status tag since 24.11.2026: frozen build, final WEDDELL version
    return save(fig, "fig_d_structural_classes")


# ------------------------------------------------------------------------------------------- e
def fig_e():
    pts = table("landing_trajectory_PRELIMINARY_mixed_eye.csv")
    if not pts:
        return []
    house(183.0, 1.0)
    P = S.PALETTE
    order = []
    series = []
    for d in pts:
        if d["landing"] not in order:
            order.append(d["landing"])
        if d["series"] not in series:
            series.append(d["series"])
    cols = ["#56B4E9", P["constructor"], P["weddell"], P["all"]]
    marks = ["o", "s", "^", "D"]
    fig = S.house_figure("double", 76)
    for k_, (key, ttl, ylab) in enumerate((("n_hard_frames", "Hard frames", "frames (count)"),
                                          ("n_clean", "Clean systems", "systems (count)"),
                                          ("n_valid", "Systems with a valid frame", "systems (count)"))):
        x0 = 19 + k_ * 61
        ax = fig.add_axes(S.mm_rect(fig, x0, 15, 41, 34))
        S.panel_head(fig, "abc"[k_], x0 - 18, 6.0, ttl)
        for j, sname in enumerate(series):
            ds = [d for d in pts if d["series"] == sname]
            off = (j - (len(series) - 1) / 2) * 0.08
            seen = {}
            xs = []
            for d in ds:
                x = order.index(d["landing"])
                xs.append(x + off + 0.12 * seen.get(x, 0))
                seen[x] = seen.get(x, 0) + 1
            ax.plot(xs, [d[key] for d in ds], marker=marks[j % 4], color=cols[j % 4], ms=2.6,
                    lw=0.75 / S.TYPO.print_scale, mec="none", label=SERIES_LABEL.get(sname, sname))
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([STAGE_LABEL.get(o, o) for o in order], rotation=35, ha="right", rotation_mode="anchor")
        ax.set_ylabel(ylab)
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax.text(0.0, 1.0, "axis not from zero", transform=ax.transAxes, ha="left", va="bottom",
                fontsize=S.TYPO.small, color=P["ink3"])
        S.ygrid(ax)
    h, l_ = fig.axes[0].get_legend_handles_labels()
    fig.legend(h, l_, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False,
               handlelength=1.6, columnspacing=1.5)
    # historical record since 24.11.2026 (no re-reading under the final version; si_trajectories.tex): neutral note,
    # not a preliminary tag
    fig.text(0.995, 0.995, "historical record: each reading by the WEDDELL version of its time", ha="right",
             va="top", fontsize=S.TYPO.small, color=P["ink3"])
    return save(fig, "fig_e_landing_trajectory_PRELIMINARY_mixed_eye")


FIGS = {"b": fig_b, "d": fig_d, "e": fig_e}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="*", choices=sorted(FIGS), default=None)
    a = ap.parse_args(argv)
    out = []
    for k in a.only or sorted(FIGS):
        out += FIGS[k]() or []
    for p in out:
        print("  ", os.path.relpath(p, REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main())
