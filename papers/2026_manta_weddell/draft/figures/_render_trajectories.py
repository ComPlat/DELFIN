#!/usr/bin/env python3
"""_render_trajectories.py — SI per-metric trajectory pages, three-track branch
development.

Reads paper_data/metric_trajectory.json and produces compact, Nature-style SI
panels: one metric per panel. Each panel shows up to THREE development curves,
one per build-mode track:

  * UFF        (blue)      — force-field baseline
  * Ligand-FF  (green)     — construction + ligand-internal MM polish
  * FF-free    (vermillion)— pure construction (default; recovery / iteration line)

x-axis = branch progression (the ordered sequence of that track's comparison-
grade voll-pool milestones, in commit/iteration order, left->right). y-axis =
the measured metric value. Only real measured points are plotted (NaN / missing
values dropped, no sentinels). The current FF-free HEAD is the right-most point
of the FF-free line, marked with a filled star; HEAD's own 50k pool is still
computing, so it is annotated "HEAD (pending 50k)" rather than fabricated.

Track assignment + branch ordering live in _traj_tracks.py (shared with the
main Fig. 4 renderer).

Outputs: fig_traj_si_<NN>.png (one per page, 4x5 grid).
"""
from __future__ import annotations

import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import _traj_tracks as T  # noqa: E402

DATA = os.path.join(HERE, os.pardir, "paper_data", "metric_trajectory.json")
OUT = HERE

# ---------------------------------------------------------------------------
# BLIND / NON-DISCRIMINATING metrics — EXCLUDED from the SI trajectory panels.
# A metric whose value is constant across every evaluated pool cannot tell a
# good construction from a bad one (the falsification test passes trivially),
# so plotting it as a flat line is at best dead space and at worst misleading.
# Source registry: MANTA/DOCS/BLIND_METRICS.md (2026-06-12). Two classes:
#
#   (iii) GENUINELY-INVARIANT / disclosure-only — legitimately constant
#         (measures something the construction cannot move, a definitional or
#         sample-size constant, or a deliberately-disabled detector path).
#         These "bring nothing" as trajectory signal -> dropped entirely.
#
#   (i)/(ii) FIXED-BUT-STALE — dead-scalar / broken-aggregation wrapper bugs
#         that have been corrected in code, but whose *measured* values in the
#         current trajectory JSON are still the OLD constant (e.g. topodiag
#         "100% clean" while the true clean rate is ~42%). Plotting the stale
#         constant would assert a FALSE result, so these are dropped here until
#         they are re-measured at the next large-N run (then they will VARY and
#         can be plotted normally). The SI prose flags them as pending.
#
# Both classes are excluded from the figures; the difference (genuinely-
# invariant vs fixed-pending-remeasure) is documented in the SI caption/text.
_BLIND_CLASS_III = {  # genuinely-invariant / disclosure-only -> remove
    "charge_pct_balanced",
    "structqual_cn_drop_per_frame",
    "frame_pct_bond_graph_drift",
    "macrocycle_n_collapsed",
    "macrocycle_pct_collapsed",
    "csd_diff_n_csd_files",
    "energy_n_files",
    "energy_n_xtb_fail",
    "polya_n_zero_emit",
}
_BLIND_CLASS_I_II = {  # fixed-in-code but trajectory value still stale -> remove pending re-measure
    "topodiag_n_added_heavy",
    "topodiag_n_broken_heavy",
    "topodiag_pct_clean",
    "topodiag_v2_n_added_bonds_total",
    "topodiag_v2_n_broken_bonds_total",
    "topodiag_v2_pct_clean",
    "substructure_n_broken",
    "substructure_pct_broken",
    "severe_overlap_pct_with_overlap",
    "dihed_n_eclipsed_per_frame",
    "bondord_pct_correct",
    "bondord_pct_wrong_order",
    "bondord_pct_aromatic_correct",
    "bondord_pct_double_correct",
    "bondord_pct_triple_correct",
    "bondord_pct_single_correct",
    "bondord_n_perception_fail",
}
BLIND_METRICS = _BLIND_CLASS_III | _BLIND_CLASS_I_II

OI_BLACK = "#111111"
TRACK = T.track_table()

plt.rcParams.update({
    "font.size": 7,
    "font.family": "sans-serif",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.6,
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "grid.color": "#dddddd",
    "grid.linewidth": 0.4,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
})

# higher-is-better metric heuristic (unchanged)
_HIGHER_BETTER_SUBSTR = (
    "pct_match", "pct_correct", "pct_balanced", "pct_consistent",
    "pct_clean", "pct_realistic", "pct_intact", "pct_fully_intact",
    "intactness", "completeness", "_score", "score_", "quotient",
    "n_match", "_correct", "achiral_quotient",
)
_HIGHER_BETTER_EXACT = {
    "topo_pct_match", "topo_M_L_intactness", "topo_iso_score",
    "cn_mean_intactness", "cn_pct_fully_intact", "charge_pct_balanced",
    "stereo_pct_match", "stereo_pct_consistent", "lig_pct_realistic",
    "bondord_pct_correct", "bondord_pct_aromatic_correct",
    "bondord_pct_single_correct", "bondord_pct_double_correct",
    "bondord_pct_triple_correct", "symmetry_score_mean",
    "polya_frac_full_completeness", "polya_achiral_quotient",
    "topodiag_pct_clean", "topodiag_v2_pct_clean",
    "topology_preservation_pct_files",
}
_NEUTRAL_SUBSTR = (
    "n_records", "n_files", "n_frames", "n_input", "n_scanned",
    "elapsed_s", "stdout_chars", "n_pairs", "n_groups", "n_donors",
    "n_methyls", "n_total_methyls", "total_methyls", "n_is_aromatic",
    "n_with_label", "n_csd_files", "n_files_with_metal", "n_fragments_evaluated",
    "n_reference", "total_reference",
)


def direction(metric):
    if metric in _HIGHER_BETTER_EXACT:
        return "higher"
    for s in _NEUTRAL_SUBSTR:
        if s in metric:
            return "neutral"
    for s in _HIGHER_BETTER_SUBSTR:
        if s in metric:
            return "higher"
    return "lower"


def load():
    with open(DATA) as fh:
        return json.load(fh)


# ----------------------- short, friendly metric labels ----------------------
def friendly(metric):
    s = metric
    s = s.replace("_per_frame", " /frame")
    s = s.replace("_pct_frames_viol", " (% frames)")
    s = s.replace("_pct_files_viol", " (% files)")
    s = s.replace("_pct_files", " (% files)")
    s = s.replace("_per_1k_h", " /1k H")
    s = s.replace("_per_1k_frames", " /1k frames")
    s = s.replace("_pct", " %")
    s = s.replace("_mean_mean", " (mean)")
    s = s.replace("_max_max", " (worst)")
    s = s.replace("_n_viol", " violations")
    s = s.replace("_", " ")
    return s


def _plot_one(ax, metric, pts):
    """Plot one metric panel: up to three branch-progression lines (UFF /
    Ligand-FF / FF-free), x = per-track milestone index, y = metric value.
    NaN / missing points dropped; HEAD marked at the FF-free tip."""
    prog = T.build_progressions(pts)
    any_data = False
    for tr, (col, lab, z, mk) in TRACK.items():
        series = prog.get(tr, [])
        if not series:
            continue
        any_data = True
        xs = [s[0] for s in series]
        ys = [s[1] for s in series]
        ax.plot(xs, ys, marker=mk, ms=2.6, lw=0.9,
                color=col, alpha=0.92, zorder=z, linestyle="-")

    # HEAD star at the right-most FF-free point (HEAD's own 50k pool pending).
    fff = prog.get("fffree", [])
    if fff:
        hx, hy = fff[-1][0], fff[-1][1]
        ax.scatter([hx], [hy], s=42, marker="*",
                   facecolor=OI_BLACK, edgecolor=TRACK["fffree"][0],
                   linewidth=0.9, zorder=9)

    d = direction(metric)
    arrow = "v" if d == "lower" else ("^" if d == "higher" else "*")
    ax.text(0.02, 0.97, arrow, transform=ax.transAxes, fontsize=7,
            va="top", ha="left", color="#666")
    ax.set_title(friendly(metric), fontsize=6.5, pad=2)
    ax.tick_params(labelsize=5.5)
    ax.set_xlabel("branch progression", fontsize=5.0, color="#777", labelpad=1)
    if not any_data:
        ax.text(0.5, 0.5, "no measured points", transform=ax.transAxes,
                ha="center", va="center", fontsize=6, color="#aaa")
    ax.grid(True, lw=0.3, alpha=0.3)


def _make_legend_handles():
    handles = []
    for tr, (col, lab, _z, mk) in TRACK.items():
        h = mlines.Line2D([], [], color=col, marker=mk, linestyle="-",
                          markersize=4.5, linewidth=1.0, alpha=0.92, label=lab)
        handles.append(h)
    handles.append(mlines.Line2D([], [], color="none", marker="*",
                                 markerfacecolor=OI_BLACK,
                                 markeredgecolor=TRACK["fffree"][0],
                                 markeredgewidth=1.0, markersize=9,
                                 label="HEAD (FF-free tip; 50k pending)"))
    return handles


def fig_si(data):
    main_keys = {"cshm_mean_mean", "topo_pct_match", "md_break_pct_files",
                 "F3_bond_n_viol_per_frame", "angles_n_viol_per_frame",
                 "fragfit_n_viol_per_frame"}
    # keep a metric only if at least one of the three tracks has a measured
    # branch milestone for it
    keys = []
    skipped_blind = []
    for k in sorted(data):
        if k in main_keys:
            continue
        if k in BLIND_METRICS:
            # constant-across-all-pools => non-discriminating (class iii) or
            # fixed-but-still-stale (class i/ii); excluded from the panels.
            skipped_blind.append(k)
            continue
        prog = T.build_progressions(data[k])
        if any(prog.get(tr) for tr in ("uff", "ligandff", "fffree")):
            keys.append(k)
    if skipped_blind:
        print(f"excluded {len(skipped_blind)} blind/non-discriminating metrics "
              f"({len(_BLIND_CLASS_III)} genuinely-invariant, "
              f"{len(_BLIND_CLASS_I_II)} fixed-pending-remeasure): "
              + ", ".join(sorted(skipped_blind)))

    ncols, nrows = 4, 5
    per_page = ncols * nrows
    n_pages = math.ceil(len(keys) / per_page)
    legend_handles = _make_legend_handles()
    written = []
    for page in range(n_pages):
        chunk = keys[page * per_page:(page + 1) * per_page]
        fig, axes = plt.subplots(nrows, ncols, figsize=(7.2, 9.4))
        axes = axes.ravel()
        for ax in axes:
            ax.axis("off")
        for j, metric in enumerate(chunk):
            ax = axes[j]
            ax.axis("on")
            _plot_one(ax, metric, data.get(metric, []))
        fig.suptitle(
            f"Supplementary trajectories ({page + 1}/{n_pages}) — "
            f"branch development per track (UFF / Ligand-FF / FF-free)",
            fontsize=9, y=0.995)
        fig.legend(handles=legend_handles, loc="lower center",
                   ncol=4, fontsize=6.5, frameon=False,
                   bbox_to_anchor=(0.5, -0.005))
        fig.tight_layout(rect=[0, 0.025, 1, 0.97])
        out = os.path.join(OUT, f"fig_traj_si_{page + 1:02d}.png")
        fig.savefig(out)
        plt.close(fig)
        written.append(os.path.basename(out))
    print(f"wrote {n_pages} SI pages ({len(keys)} metric panels, "
          f"three-track branch progression, HEAD at FF-free tip)")
    return written, n_pages


def main():
    data = load()
    written, n_pages = fig_si(data)


if __name__ == "__main__":
    main()
