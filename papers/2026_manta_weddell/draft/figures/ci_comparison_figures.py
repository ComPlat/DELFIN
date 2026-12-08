#!/usr/bin/env python3
"""ci_comparison_figures.py -- tool comparison with per-molecule bootstrap intervals (staging figures).

    python figures/ci_comparison_figures.py --tables DIR --tag dev [--only eye identity] [--out figures/staging]
           [--set-label "development calibration set"] [--manta-label "MANTA (...)"] [--B 200000] [--seed 12]
           [--per-entry]

Reads the private per-entry tables written by data/ci_per_molecule.py (DIR/<instrument>_<tag>_ccdc_.csv; refcodes
stay in DIR), collapses entries to molecules (one molecule, one vote), computes estimates and paired
differences MANTA - tool with data/paired_bootstrap.py and writes into --out (default figures/staging; never
figures/main or figures/new, so nothing the manuscript includes is replaced):

  ci_<instrument>_<tag>.pdf/.svg/.png    a: estimate per tool with 95 % interval; b: paired difference
                                         MANTA - tool, thick = 95 %, thin = family-wise, filled marker =
                                         family-wise interval excludes 0
  ci_<instrument>_<tag>_intervals.csv    every number of the figure, the secondary metrics and the sensitivity
                                         subsets (aggregates only)
  ci_<instrument>_<tag>_caption.txt      caption draft with every n
and SUMMARY_<tag>.md (all instruments; percentile-vs-BCa disagreements at both levels).

Choices (see also data/paired_bootstrap.py):
* Unit = molecule (distinct canonical input SMILES); --per-entry is the secondary reading.
* Primary metrics are per-molecule quantities (shares of molecules, means of per-molecule values, means of
  per-molecule frame rates); pooled frame rates (weighted by how many frames a tool built) are secondary (CSV).
* Frame-count neutrality: wherever "at least one frame" rewards tools that build many frames, the primary metric
  is the k-frame version (k random frames per molecule; for the eye the exact hypergeometric expectation).
* Intention to treat is stated per instrument in the caption (INSTRUMENTS[..]['itt']).
* Multiplicity: ONE Bonferroni family over every difference drawn in panel b of every instrument of the run
  (secondary metrics and subsets are descriptive and use the same adjustment).
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
import textwrap
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "data"))

import numpy as np  # noqa: E402

import paired_bootstrap as pb  # noqa: E402

TOOLS = ("manta", "architector", "molsimplify", "mace", "mace_ext", "rxembed", "molassembler")
TOOL_LABEL = {"manta": "MANTA", "architector": "Architector", "molsimplify": "molSimplify", "mace": "epic-MACE",
              "mace_ext": "epic-MACE (ext.)", "rxembed": "rxembed", "molassembler": "Molassembler"}
# house colours (figures_config.yaml) + two new tools; validated with the dataviz palette script (all-pairs CVD
# dE >= 8.3 among the five competitor hues).  Every tool is a labelled row, colour is redundant (the two
# epic-MACE specifications share the hue and are told apart by their row label).
TOOL_COLOR = {"manta": "#5A5A5A", "architector": "#AA3377", "molsimplify": "#DDAA33", "mace": "#332288",
              "mace_ext": "#332288", "rxembed": "#56B4E9", "molassembler": "#117733"}
B_DEFAULT = 200_000          # family-wise bounds sit far in the tails (see fw_tail_replicates in the CSV)
PP = "MANTA − tool (pp)"

M = pb.Metric
INSTRUMENTS = {
    "identity": dict(
        title="Identity of the built molecule (external connectivity check, xyz2mol_tm)",
        short="Identity check",
        itt="molecules with a valid crystal reference; a molecule a tool did not build counts as no match; the "
            "frame rate is the mean over molecules of the share of a molecule's frames with the reference "
            "connectivity (molecules without frames do not enter it)",
        metrics=[
            M("id_graph", "id_graph", scale=100, label="≥ 1 frame with the reference connectivity",
              axis="molecules (%)", diff_axis=PP),
            M("id_exact", "id_exact", scale=100, label="≥ 1 frame with the exact reference SMILES",
              axis="molecules (%)", diff_axis=PP),
            M("id_k", "id_k", scale=100, label="≥ 1 match among 3 random frames (frame-count neutral)",
              axis="molecules (%)", diff_axis=PP),
            M("id_frac", "id_frac", scale=100, unit="frame", label="frames with the reference connectivity",
              axis="mean per molecule (%)", diff_axis=PP),
        ],
        extra=[M("id_frames_pooled", "id_frames_graph", "id_frames", scale=100, unit="frame",
                 label="frames with the reference connectivity, pooled over frames")],
        base="base", subsets={"faithful": "faithful"}),
    "conformers": dict(
        title="Conformer coverage (distinct clean frames, 0.40 Å heavy-atom RMSD)",
        short="Conformer coverage",
        itt="all molecules; a molecule a tool did not build counts 0; distinct clean frames per 10 frames is "
            "the mean over the built molecules of 10 x distinct clean / frames. Larger is more coverage, "
            "not better geometry; the raw count grows with the number of frames a tool builds",
        metrics=[
            M("ndc", "ndc", better=None, label="distinct clean frames, all frames",
              axis="per molecule (mean)", diff_axis="MANTA − tool"),
            M("ndc_k", "ndc_k", better=None, label="distinct clean frames among 10 random frames",
              axis="per molecule (mean)", diff_axis="MANTA − tool"),
            M("cb_basin_k", "cb_basin_k", better=None, label="ring-conformation basins among 10 random frames",
              axis="per molecule (mean)", diff_axis="MANTA − tool"),
            M("ndc_frac10", "ndc_frac10", better=None, unit="frame",
              label="distinct clean frames per 10 frames built", axis="mean per molecule",
              diff_axis="MANTA − tool"),
        ],
        extra=[M("ndc_per10_pooled", "ndc", "frames", scale=10, better=None, unit="frame",
                 label="distinct clean frames per 10 frames, pooled"),
               M("cb_fine_k", "cb_fine_k", better=None, label="fine ring combinations among 10 random frames")],
        base=None, subsets={}),
    "eye": dict(
        title="WEDDELL reading (one eye version for every tool)",
        short="WEDDELL reading",
        itt="molecules the eye read for at least one tool; a molecule a tool did not build or whose output the "
            "eye did not read counts as failure; the hard-frame rate is the mean over molecules of the share "
            "of a molecule's frames with a hard finding (molecules without read frames do not enter it); "
            "crystal isomer: molecules with a crystal-isomer reading for at least one tool of the figure, a tool "
            "without a reading counts 0 (complete-case version in the table)",
        metrics=[
            M("clean_k", "clean_k", scale=100, label="no hard frame among 3 random frames (frame-count neutral)",
              axis="molecules (%)", diff_axis=PP),
            M("one_clean", "one_clean", scale=100, label="≥ 1 frame without a hard finding",
              axis="molecules (%)", diff_axis=PP),
            M("cryst", "cryst_itt", scale=100, label="crystal isomer among the frames", axis="molecules (%)",
              diff_axis=PP),
            M("hard_frac", "hard_frac", scale=100, better="lower", unit="frame", label="frames with a hard finding",
              axis="mean per molecule (%)", diff_axis=PP),
        ],
        extra=[M("clean_all", "clean", scale=100, label="no hard frame among all frames (not frame-count neutral)"),
               M("hard_pooled", "hard", "frames", scale=100, better="lower", unit="frame",
                 label="hard frames, pooled over frames"),
               M("cryst_cc", "cryst_raw", scale=100, label="crystal isomer, complete cases"),
               M("valid", "valid", scale=100, label="≥ 1 valid frame")],
        base="eye_base", subsets={"read_by_all": "read"}),
    "isomers": dict(
        title="Isomer coverage (Molassembler stereoisomer sets, metal level)",
        short="Isomer coverage",
        itt="molecules of the isomer sample; a molecule a tool did not build or the instrument did not finish "
            "(time-out) counts 0 (complete-case version in the table)",
        metrics=[
            M("iso_default", "iso_default", scale=100, label="share of the default-shape set built",
              axis="mean per molecule (%)", diff_axis=PP),
            M("iso_dominant", "iso_dominant", scale=100, label="share of the set of the dominant shape",
              axis="mean per molecule (%)", diff_axis=PP),
            M("iso_complete", "iso_complete", scale=100, label="default-shape set complete",
              axis="molecules (%)", diff_axis=PP),
        ],
        extra=[], base=None, subsets={"complete_case": "ok"}),
}


# ----------------------------------------------------------------------------------------------- data
def cif_load(path):
    """-> entries (ordered), mol map, tools (ordered), data[tool][col] = array over entries."""
    rows = list(csv.DictReader(open(path)))
    entries, mol, tools = [], {}, []
    for r in rows:
        if r["entry"] not in mol:
            entries.append(r["entry"])
            mol[r["entry"]] = r["mol"]
        if r["tool"] not in tools:
            tools.append(r["tool"])
    cols = [c for c in rows[0] if c not in ("entry", "mol", "tool")]
    pos = {e: i for i, e in enumerate(entries)}
    data = {t: {c: np.full(len(entries), np.nan) for c in cols} for t in tools}
    seen = defaultdict(set)
    for r in rows:
        if r["entry"] in seen[r["tool"]]:
            raise SystemExit(f"{path}: duplicate row {r['tool']} {r['entry']}")
        seen[r["tool"]].add(r["entry"])
        for c in cols:
            if r[c] != "":
                data[r["tool"]][c][pos[r["entry"]]] = float(r[c])
    for t in tools:
        if len(seen[t]) != len(entries):
            raise SystemExit(f"{path}: tool {t} lacks {len(entries) - len(seen[t])} entries (tables must be complete)")
    order = [t for t in TOOLS if t in tools] + [t for t in tools if t not in TOOLS]
    return entries, mol, order, data


def cif_molecule_table(entries, mol, tools, data, entry_mask):
    """Collapse entries to molecules for every tool; entries outside entry_mask become NaN first, molecules
    without any entry in the mask are dropped."""
    out, keys, k = {}, None, None
    for t in tools:
        cols = {c: np.where(entry_mask, v, np.nan) for c, v in data[t].items()}
        keys, out[t], k = pb.collapse_by_molecule(entries, mol, cols)
    alive = pb.collapse_by_molecule(entries, mol, {"m": entry_mask.astype(float)})[1]["m"] > 0
    for t in tools:
        out[t] = {c: v[alive] for c, v in out[t].items()}
    return out, int(alive.sum()), k[alive]


def cif_compute(spec, entries, mol, tools, data, B, seed, m_family):
    """Primary block (all molecules of the base, figure + secondary metrics) and sensitivity subsets."""
    base = np.ones(len(entries), bool)
    if spec["base"]:
        base = np.nan_to_num(data[tools[0]][spec["base"]]) > 0
    mets = spec["metrics"] + spec["extra"]
    tab, n_mol, k = cif_molecule_table(entries, mol, tools, data, base)
    out = {"all": (pb.compare_tools(tab, tools, mets, ref="manta", B=B, seed=seed, m_family=m_family), n_mol,
                   int(base.sum()), int(np.sum(k > 1)))}
    for name, col in spec["subsets"].items():
        m = base & np.all([np.nan_to_num(data[t][col]) > 0 for t in tools], axis=0)
        stab, sn, sk = cif_molecule_table(entries, mol, tools, data, m)
        if sn:
            out[name] = (pb.compare_tools(stab, tools, mets, ref="manta", B=B, seed=seed, m_family=m_family), sn,
                         int(m.sum()), int(np.sum(sk > 1)))
    return out


# ----------------------------------------------------------------------------------------------- drawing
def cif_direction(me):
    if me.better == "higher":
        return "MANTA higher (better) →", "right"
    if me.better == "lower":
        return "← MANTA lower (better)", "left"
    return "positive: MANTA larger →", "right"


def cif_draw(name, spec, res, n_mol, tools, outdir, tag, set_label, manta_label):
    import yaml
    import style as S
    st = (yaml.safe_load(open(os.path.join(HERE, "figures_config.yaml"))) or {}).get("style") or {}
    S.apply_house_style(st, print_scale=1.0)          # drawn at 183 mm = printed width (double column)
    P = S.PALETTE
    lw = S.TYPO.line
    mets = spec["metrics"]
    nm = len(mets)
    W = 183.0
    left, gap, right = 25.0, 6.0, 3.0
    pw = (W - left - right - gap * (nm - 1)) / nm
    ph_est = 6.0 * len(tools) + 2
    ph_dif = 6.0 * (len(tools) - 1) + 2
    top = 6.5
    H = top + 7 + ph_est + 16.0 + ph_dif + 11.0
    fig = S.house_figure(W, H)
    labels = {t: (manta_label if t == "manta" else TOOL_LABEL.get(t, t)) for t in tools}
    get = {(r.kind, r.metric, r.tool): r for r in res}
    S.panel_head(fig, "a", 1.0, 1.0, f"{spec['short']}: estimate per tool with 95 % interval ({n_mol} molecules)",
                 tag=f"dry run: {set_label}", tag_x_mm=W - 2)
    for j, me in enumerate(mets):
        x0 = left + j * (pw + gap)
        ax = fig.add_axes(S.mm_rect(fig, x0, top + 7, pw, ph_est))
        ys = np.arange(len(tools))[::-1]
        est = [get[("estimate", me.key, t)] for t in tools]
        for y, t, r in zip(ys, tools, est):
            if not math.isfinite(r.est):
                continue
            ax.plot([r.lo, r.hi], [y, y], color=TOOL_COLOR.get(t, P["ink"]), lw=2.2 * lw, solid_capstyle="butt")
            ax.plot([r.est], [y], "o", ms=3.4, mfc="white", mec=TOOL_COLOR.get(t, P["ink"]), mew=1.1 * lw)
        ax.set_yticks(ys)
        ax.set_yticklabels([labels[t] for t in tools] if j == 0 else [])
        ax.set_ylim(-0.6, len(tools) - 0.4)
        xlab = me.axis
        if "%" in me.axis:
            ax.set_xlim(0, 100)
        else:
            fin = [r for r in est if math.isfinite(r.est)]
            hi = max(r.hi for r in fin)
            lo = min(r.lo for r in fin)
            if lo > 0 and hi / lo > 8:                 # counts spanning an order of magnitude: log axis, stated
                ax.set_xscale("log")
                ax.set_xlim(lo / 1.3, hi * 1.3)
                xlab += ", log scale"
            else:
                ax.set_xlim(0, hi * 1.08 if hi > 0 else 1)
        if me.better == "lower":
            xlab += ", lower is better"
        ax.set_xlabel(xlab)
        ax.set_title(textwrap.fill(me.label, 34), fontsize=S.TYPO.small, loc="left")
        S.xgrid(ax)
    yb = top + 7 + ph_est + 16.0
    S.panel_head(fig, "b", 1.0, yb - 6.0, "Paired difference MANTA − tool on the same molecules: thick 95 %, "
                 "thin family-wise (Bonferroni, all panels b of the run); filled = family-wise interval excludes 0")
    others = [t for t in tools if t != "manta"]
    for j, me in enumerate(mets):
        x0 = left + j * (pw + gap)
        ax = fig.add_axes(S.mm_rect(fig, x0, yb, pw, ph_dif))
        ys = np.arange(len(others))[::-1]
        lim = 0.0
        for y, t in zip(ys, others):
            r = get[("difference", me.key, t)]
            if not math.isfinite(r.est):
                continue
            c = TOOL_COLOR.get(t, P["ink"])
            ax.plot([r.lo_fw, r.hi_fw], [y, y], color=c, lw=0.8 * lw, solid_capstyle="butt")
            ax.plot([r.lo, r.hi], [y, y], color=c, lw=2.2 * lw, solid_capstyle="butt")
            ax.plot([r.est], [y], "o", ms=3.4, mfc=(c if r.excludes_zero_fw else "white"), mec=c, mew=1.1 * lw)
            lim = max(lim, abs(r.lo_fw), abs(r.hi_fw))
        lim = lim * 1.1 if lim > 0 else 1.0
        ax.set_xlim(-lim, lim)                          # symmetric about 0: no side looks larger by layout
        ax.axvline(0, color=P["ink3"], lw=0.6 * lw, ls=(0, (2, 2)), zorder=0)
        ax.set_yticks(ys)
        ax.set_yticklabels([TOOL_LABEL.get(t, t) for t in others] if j == 0 else [])
        ax.set_ylim(-0.6, len(others) - 0.4)
        ax.set_xlabel(me.diff_axis)
        txt, side = cif_direction(me)
        ax.text(1.0 if side == "right" else 0.0, 1.02, txt, transform=ax.transAxes, ha=side, va="bottom",
                fontsize=S.TYPO.small, color=P["ink2"])
        S.xgrid(ax)
    return S.save_all_formats(fig, outdir, f"ci_{name}_{tag}", formats=("pdf", "png", "svg"), dpi=600)


# ----------------------------------------------------------------------------------------------- text outputs
def cif_fmt(v, d=1):
    return "" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:.{d}f}"


def cif_write_csv(path, name, spec, blocks):
    fig_keys = {m.key for m in spec["metrics"]}
    hdr = ["instrument", "subset", "n_molecules", "n_entries", "n_repeat_molecules", "metric", "role", "kind",
           "tool", "ref", "n", "est", "lo", "hi", "lo_bca", "hi_bca", "lo_fw", "hi_fw", "lo_fw_bca", "hi_fw_bca",
           "m_family", "fw_tail_replicates", "excl0_95", "excl0_fw", "bca_fallback"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        for sub, (res, n_mol, n_ent, n_rep) in blocks.items():
            for r in res:
                d = r.as_row()
                role = "primary" if (sub == "all" and d["metric"] in fig_keys) else "secondary"
                w.writerow([name, sub, n_mol, n_ent, n_rep, d["metric"], role, d["kind"], d["tool"], d["ref"] or "",
                            d["n"], cif_fmt(d["est"], 3), cif_fmt(d["lo"], 3), cif_fmt(d["hi"], 3),
                            cif_fmt(d["lo_bca"], 3), cif_fmt(d["hi_bca"], 3), cif_fmt(d["lo_fw"], 3),
                            cif_fmt(d["hi_fw"], 3), cif_fmt(d.get("lo_fw_bca"), 3), cif_fmt(d.get("hi_fw_bca"), 3),
                            d["m_family"], "" if d.get("fw_tail_replicates") is None else d["fw_tail_replicates"],
                            "" if d["excl0_95"] is None else int(d["excl0_95"]),
                            "" if d["excl0_fw"] is None else int(d["excl0_fw"]), int(d["bca_fallback"])])


def cif_caption(spec, blocks, tools, set_label, manta_label, B, seed, extra_note=""):
    res, n_mol, n_ent, n_rep = blocks["all"]
    m_fam = next((r.m_family for r in res if r.kind == "difference"), 0)
    keys = [m.key for m in spec["metrics"]]
    ne, nd = defaultdict(list), defaultdict(list)
    for r in res:
        if r.metric in keys:
            (ne if r.kind == "estimate" else nd)[r.tool].append(r.n)

    def rng(v):
        return f"{min(v)}" if min(v) == max(v) else f"{min(v)}–{max(v)}"
    n_est = "; ".join(f"{TOOL_LABEL.get(t, t)} {rng(ne[t])}" for t in tools)
    n_dif = "; ".join(f"{TOOL_LABEL.get(t, t)} {rng(nd[t])}" for t in tools if t != "manta")
    return (f"{spec['title']}. {set_label[0].upper() + set_label[1:]}: {n_mol} molecules ({n_ent} entries; "
            f"{n_rep} molecules with more than one entry are averaged over their entries, one molecule one vote). "
            f"MANTA = {manta_label}. Denominator: {spec['itt']}. a, estimate per tool. b, paired difference "
            f"MANTA − tool computed on the same resampled molecules (molecules determinable for both). Intervals: "
            f"percentile bootstrap over molecules ({B} replicates, seed {seed}); thick 95 %, thin Bonferroni-"
            f"adjusted for the {m_fam} differences shown in panels b of all figures of this set (level "
            f"{100 * (1 - 0.05 / max(m_fam, 1)):.3f} %); filled markers: the adjusted interval excludes 0. "
            f"Molecules per estimate (range over the panels): {n_est}. Molecules per difference: {n_dif}."
            + (f" {extra_note}" if extra_note else ""))


def cif_summary(name, spec, blocks, tools):
    lines = [f"## {name}"]
    fig_keys = [m.key for m in spec["metrics"]]
    for sub, (res, n_mol, n_ent, n_rep) in blocks.items():
        lines.append(f"\n### subset {sub}: {n_mol} molecules ({n_ent} entries, {n_rep} repeat molecules)\n")
        lines.append("| metric | " + " | ".join(TOOL_LABEL.get(t, t) for t in tools) + " |")
        lines.append("|---|" + "---|" * len(tools))
        get = {(r.kind, r.metric, r.tool): r for r in res}
        for me in spec["metrics"] + spec["extra"]:
            cells = []
            for t in tools:
                e = get[("estimate", me.key, t)]
                s = f"{cif_fmt(e.est, 2)} [{cif_fmt(e.lo, 2)}; {cif_fmt(e.hi, 2)}] (n {e.n})"
                if t != "manta":
                    d = get[("difference", me.key, t)]
                    flag = " **fw**" if d.excludes_zero_fw else (" *95*" if d.excludes_zero else "")
                    s += f"<br>Δ {cif_fmt(d.est, 2)} [{cif_fmt(d.lo, 2)}; {cif_fmt(d.hi, 2)}]{flag} (n {d.n})"
                cells.append(s)
            role = "" if (sub == "all" and me.key in fig_keys) else " (secondary)"
            lines.append(f"| {me.key}{role} | " + " | ".join(cells) + " |")
        dis = [(r, lv) for r, lv in pb.disagreements(res) if r.metric in fig_keys or sub != "all"]
        if dis:
            lines.append("\nPercentile and BCa disagree on excluding 0 (fragile): "
                         + ", ".join(f"{d.metric} vs {TOOL_LABEL.get(d.tool, d.tool)} ({lv})" for d, lv in dis))
        tails = [r.extra.get("fw_tail_replicates") for r in res if r.kind == "difference"]
        if tails:
            lines.append(f"\nReplicates beyond each family-wise bound: {min(tails)}.")
    lines.append("\nΔ = MANTA − tool; **fw** = family-wise (Bonferroni) interval excludes 0; *95* = only the "
                 "marginal 95 % interval excludes 0.\n")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--out", default=os.path.join(HERE, "staging"))
    ap.add_argument("--set-label", default="development calibration set")
    ap.add_argument("--manta-label", default="MANTA")
    ap.add_argument("--B", type=int, default=B_DEFAULT)
    ap.add_argument("--seed", type=int, default=pb.DEFAULT_SEED)
    ap.add_argument("--per-entry", action="store_true",
                    help="secondary reading: every entry its own unit (no molecule collapse); tag gets _per_entry")
    a = ap.parse_args(argv)
    outdir = os.path.realpath(a.out)
    otag = a.tag + ("_per_entry" if a.per_entry else "")
    for forbidden in ("main", "new"):
        if outdir == os.path.realpath(os.path.join(HERE, forbidden)):
            raise SystemExit(f"refused: {outdir} holds figures the manuscript includes")
    os.makedirs(outdir, exist_ok=True)
    loaded = {}
    for name, spec in INSTRUMENTS.items():
        if a.only and name not in a.only:
            continue
        path = os.path.join(a.tables, f"{name}_{a.tag}_ccdc_.csv")
        if not os.path.exists(path):
            print(f"skip {name}: no {path}")
            continue
        entries, mol, tools, data = cif_load(path)
        if "manta" not in tools:
            raise SystemExit(f"{path}: no MANTA rows")
        if a.per_entry:
            mol = {e: e for e in entries}
        loaded[name] = (entries, mol, tools, data)
    # one multiplicity family: every difference drawn in panels b of this run
    m_family = max(1, sum((len(v[2]) - 1) * len(INSTRUMENTS[k]["metrics"]) for k, v in loaded.items()))
    unit = "entry (secondary reading)" if a.per_entry else "molecule"
    summary = [f"# Bootstrap intervals, tag {otag} ({a.set_label})\n",
               f"B = {a.B}, seed = {a.seed}, unit = {unit}, percentile primary, BCa as check; one Bonferroni "
               f"family of {m_family} differences (all panels b of this run).\n"]
    for name, (entries, mol, tools, data) in loaded.items():
        spec = INSTRUMENTS[name]
        blocks = cif_compute(spec, entries, mol, tools, data, a.B, a.seed, m_family)
        res, n_mol, n_ent, _ = blocks["all"]
        note = ""
        if name == "eye":
            nb = int(np.sum(np.nan_to_num(data[tools[0]]["eye_base"]) == 0))
            nr = {t: int(np.nansum(data[t]["cryst_noreading"])) for t in tools}
            note = (f"{nb} entries the eye read for no tool are excluded. Built and read without a crystal-isomer "
                    f"reading (entries): " + "; ".join(f"{TOOL_LABEL.get(t, t)} {nr[t]}" for t in tools) + ".")
        cif_draw(name, spec, res, n_mol, tools, outdir, otag, a.set_label, a.manta_label)
        cif_write_csv(os.path.join(outdir, f"ci_{name}_{otag}_intervals.csv"), name, spec, blocks)
        with open(os.path.join(outdir, f"ci_{name}_{otag}_caption.txt"), "w") as fh:
            fh.write(cif_caption(spec, blocks, tools, a.set_label, a.manta_label, a.B, a.seed, note) + "\n")
        summary.append(cif_summary(name, spec, blocks, tools))
        print(f"{name}: {n_mol} molecules ({n_ent} entries), {len(tools)} tools -> {outdir}")
    with open(os.path.join(outdir, f"SUMMARY_{otag}.md"), "w") as fh:
        fh.write("\n".join(summary) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
