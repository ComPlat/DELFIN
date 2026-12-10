#!/usr/bin/env python3
"""karte_offene_probleme.py -- map of open problems (preregistration addendum 3, point 2; descriptive, no hypothesis).

Per stratum of the stage-1 stratification (metal row x topology x CN class x denticity class, select_heldout.py bins)
and per tool: share of molecules with >= 1 CLEAN frame; share for which NO tool has a clean frame; share for which
EXACTLY ONE tool has one (and which); the most frequent hard finding classes in the molecules where all tools fail.
Unweighted and weighted (design weight = universe members of the stratum / set members of the stratum, the rule of
si_analyses.analysis_heldout_repr); 95 % percentile bootstrap intervals, clusters = CSD family (first 6 letters of the
refcode), resampled with replacement (B draws, fixed seed).

clean frame = the primary-endpoint definition already in use (VORREGISTRIERUNG_PAPER_2026_10_28 endpoint 2), taken by
IMPORT from ANALYSE_2026_10_20_ml_targets/skripte/distinct.py (dk_read_frames, dk_flags, SEVERE), exactly as in
dk_system and MESSUNG_KONFORMERE/konformere.py: eye frame (rows fv_frame_types, archive frame -> eye frame through the
byte-identical-copy map) without a hard finding AND probe frame without a severe class (A_inter A_intrab B_intra C_hstr
G_broken D_lost E_extraX); a frame the eye or the probe did not judge is not clean.  A molecule without an archive
file or eye row counts with 0 clean frames.  A molecule the eye refuses for the molecule itself (a row without a frame
reading, e.g. status formula_mismatch: crystal and SMILES formulas differ) is no tool's failure: out of the
denominator, counted (n_eye_refused).

Inputs per arm label L (cmp_part.sh layout): MANTA2/results/rows_RVF_canon_L.json, MANTA2/results/archive_canon_L/,
FREEZE2_AUSWERTUNG/out/probe_canon_L_ccdc_.jsonl.  Tool name = L without "cmp_" and without the set suffix, or TOOL=L.
Strata: --set stage1 -> primary_stratum of stages_v2/stage_features_v2.tsv; any other id list (e.g. the calibration
set, which is not in the universe) -> select_heldout.featurize on the Batch_v2 SMILES, same bins (checked against
stage_features_v2.tsv on stage-2 rows with --check-featurize).  Universe counts: stages_v2/strata_v2.csv members.

Stage-1 guard: labels ending in _s1, or --set stage1, need --stage1 (the user orders the stage-1 reading).

    python karte_offene_probleme.py --ids IDS --out OUT.json [--boot 2000] [--seed 12] [--top 10] LABEL|TOOL=LABEL ...
    python karte_offene_probleme.py --check-featurize [--n 2000]

Output: JSON (OUT) + a short text table on stdout and OUT with .txt.  Counts and shares only; no crystal values (the
probe file's crystal fields are never read beyond the severe flags).
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HOME = Path.home()
R = HOME / "agent_workspace/MANTA2/results"
OUTD = HOME / "agent_workspace/FREEZE2_AUSWERTUNG/out"
ST = HOME / "agent_workspace/justus_batch/competitors/stages_v2"
BATCH = HOME / "agent_workspace/SMILES2XYZ/Batch_v2.txt"
sys.path.insert(0, str(HOME / "agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte"))
sys.path.insert(0, str(HOME / "agent_workspace/justus_batch/competitors"))
import distinct as DK  # noqa: E402
import select_heldout as SH  # noqa: E402

DIMS = ("row", "topo", "cn", "dent")
MIN_N_TEXT = 5


# ------------------------------------------------------------------ inputs
def read_ids(path):
    out = []
    for ln in open(path):
        s = ln.strip()
        if s:
            out.append(s.replace("|", ";").split(";", 1)[0].strip())
    return list(dict.fromkeys(out))


def stratum_of_features(f):
    if not f.get("ok"):
        return "unparsed"
    return "|".join((f["row"], f["topo"], SH.cn_bin(int(f["cn"])), SH.dent_bin(int(f["dent"]))))


def batch_smiles(ids):
    want, out = set(ids), {}
    for ln in open(BATCH):
        r, _, s = ln.rstrip("\n").replace("|", ";").partition(";")
        if r in want and r not in out:
            out[r] = s
    return out


def strata_for(ids, set_name):
    if set_name == "stage1":
        st = {}
        for r in csv.DictReader(open(ST / "stage_features_v2.tsv"), delimiter="\t"):
            if r["refcode"] in ids:
                st[r["refcode"]] = r["primary_stratum"]
        return {i: st.get(i, "unknown") for i in ids}, "stage_features_v2.tsv"
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    smi = batch_smiles(ids)
    return ({i: (stratum_of_features(SH.featurize(smi[i])) if i in smi else "no_smiles") for i in ids},
            "select_heldout.featurize on Batch_v2 SMILES")


def universe_counts():
    u = {}
    for r in csv.DictReader(open(ST / "strata_v2.csv")):
        u["|".join((r["row"], r["topo"], r["cn"], r["max_dent"]))] = int(r["members"])
    return u


def load_arm(label):
    allrows = [r for r in json.load(open(R / f"rows_RVF_canon_{label}.json")) if isinstance(r, dict) and "refcode" in r]
    rows = {r["refcode"]: r for r in allrows if "n_frames" in r}
    refused = {r["refcode"]: str(r.get("status")) for r in allrows if "n_frames" not in r}
    probe = {}
    pp = OUTD / f"probe_canon_{label}_ccdc_.jsonl"
    for ln in open(pp):
        r = json.loads(ln)
        probe[r["rid"]] = {"frames": [{k: f.get(k) for k in ("k", "skip") + DK.SEVERE if k in f}
                                      for f in (r.get("frames") or [])]}
    return rows, probe, refused


def mol_reading(label, rid, row, prow):
    """-> dict(n_frames, n_clean, hard_classes, severe_classes, n_unjudged) for one molecule of one arm."""
    p = R / f"archive_canon_{label}" / f"{rid}.xyz"
    if not p.exists():
        return {"n_frames": 0, "n_clean": 0, "hard": set(), "severe": set(), "n_unjudged": 0, "no_file": True}
    fr = DK.dk_read_frames(p)
    first, eye_idx = {}, []
    for _l, _e, _X, blk in fr:
        if blk not in first:
            first[blk] = len(first)
        eye_idx.append(first[blk])
    nf = len(fr)
    if row is None:
        return {"n_frames": nf, "n_clean": 0, "hard": set(), "severe": set(), "n_unjudged": nf, "no_row": True}
    fl = DK.dk_flags(row, prow, nf, eye_idx)
    ft = list(row.get("fv_frame_types") or [])
    pf = {int(f["k"]): f for f in ((prow or {}).get("frames") or []) if "k" in f}
    hard, sev = set(), set()
    for k in range(nf):
        ke = eye_idx[k]
        if ke < len(ft) and ft[ke]:
            hard.update(ft[ke])
        f = pf.get(k)
        if f is not None and "skip" not in f:
            sev.update(c for c in DK.SEVERE if f.get(c))
    return {"n_frames": nf, "n_clean": sum(1 for x in fl if x[2]), "hard": hard, "severe": sev,
            "n_unjudged": sum(1 for x in fl if x[0] is None or x[1] is None)}


# ------------------------------------------------------------------ statistics
def boot_shares(num_cols, den_cols, fam, n_boot, seed, chunk=100):
    """Cluster bootstrap (families resampled with replacement) of sum(num)/sum(den), column-wise.
    num_cols (n x K), den_cols (n x K) -> (point (K), lo (K), hi (K)) in %."""
    fams, inv = np.unique(fam, return_inverse=True)
    C = len(fams)
    with np.errstate(invalid="ignore", divide="ignore"):
        point = 100 * num_cols.sum(0) / den_cols.sum(0)
    rng = np.random.default_rng(seed)
    vals = []
    for b0 in range(0, n_boot, chunk):
        b = min(chunk, n_boot - b0)
        draw = rng.integers(0, C, size=(b, C))
        cnt = np.zeros((b, C))
        np.add.at(cnt, (np.repeat(np.arange(b), C), draw.ravel()), 1)
        mult = cnt[:, inv]                                  # b x n
        nn, dd = mult @ num_cols, mult @ den_cols
        with np.errstate(invalid="ignore", divide="ignore"):
            vals.append(np.where(dd > 0, 100 * nn / np.where(dd > 0, dd, 1), np.nan))
    v = np.concatenate(vals)
    lo = np.nanpercentile(v, 2.5, axis=0)
    hi = np.nanpercentile(v, 97.5, axis=0)
    return point, lo, hi


def r1(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 1)


# ------------------------------------------------------------------ main
def check_featurize(n):
    """featurize + bins of this script against stage_features_v2.tsv primary_stratum on stage-2 rows (never stage 1)."""
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    want = {}
    for r in csv.DictReader(open(ST / "stage_features_v2.tsv"), delimiter="\t"):
        if r["stage"] == "2" and len(want) < n:
            want[r["refcode"]] = r["primary_stratum"]
    smi = {}
    for ln in open(ST / "stage2_v2.txt"):
        r, _, s = ln.rstrip("\n").partition(";")
        if r in want:
            smi[r] = s
    ok = sum(1 for r, s in want.items() if r in smi and stratum_of_features(SH.featurize(smi[r])) == s)
    print(f"featurize check on {len(want)} stage-2 rows: {ok} identical strata ({100 * ok / max(1, len(want)):.2f} %)")
    return 0 if ok == len(want) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("arms", nargs="*")
    ap.add_argument("--ids")
    ap.add_argument("--set", default="dev", help="stage1 -> strata from stage_features_v2.tsv; else featurize")
    ap.add_argument("--out")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=12)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--stage1", action="store_true", help="user-ordered stage-1 reading")
    ap.add_argument("--check-featurize", action="store_true")
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--keep-eye-refused", action="store_true",
                    help="keep molecules the eye refuses (0 clean frames, denominator = whole list, as konformere.py)")
    a = ap.parse_args()
    if a.check_featurize:
        return check_featurize(a.n)
    if not (a.ids and a.out and a.arms):
        ap.error("--ids, --out and at least one arm are required")
    arms = []
    for s in a.arms:
        tool, _, lab = s.partition("=") if "=" in s else ("", "", s)
        if not tool:
            tool = lab[4:] if lab.startswith("cmp_") else lab
            for suf in ("_calib", "_s1"):
                if tool.endswith(suf):
                    tool = tool[: -len(suf)]
        arms.append((tool, lab))
    if (a.set == "stage1" or any(l.endswith("_s1") for _, l in arms)) and not a.stage1:
        sys.exit("REFUSED: stage-1 labels or --set stage1 need --stage1 (the user orders the stage-1 reading)")
    ids_all = read_ids(a.ids)
    loaded = {lab: load_arm(lab) for _, lab in arms}
    # molecules the eye refuses to read for the molecule itself (a row without a frame reading, e.g. status
    # formula_mismatch: crystal and SMILES formulas differ) are no tool's failure -> out of the denominator, counted
    refused = {}
    for lab, (_rows, _probe, ref) in loaded.items():
        for i, s in ref.items():
            refused.setdefault(i, set()).add(s)
    ids = ids_all if a.keep_eye_refused else [i for i in ids_all if i not in refused]
    refused_status = Counter(s for i in ids_all if i in refused for s in refused[i])
    stratum, strata_src = strata_for(ids, a.set)
    U = universe_counts()
    n_in = Counter(stratum[i] for i in ids)
    w = np.array([U.get(stratum[i], 0) / n_in[stratum[i]] for i in ids], float)
    n_w0 = int((w == 0).sum())
    fam = np.array([i[:6] for i in ids])
    tools = [t for t, _ in arms]
    T = len(tools)

    read = {}
    for tool, lab in arms:
        rows, probe, _ref = loaded[lab]
        read[tool] = {i: mol_reading(lab, i, rows.get(i), probe.get(i)) for i in ids}
    X = np.array([[read[t][i]["n_clean"] > 0 for t in tools] for i in ids], bool)   # n x T
    n_clean_tools = X.sum(1)
    none = n_clean_tools == 0
    one = n_clean_tools == 1

    # groups: overall, every primary stratum, every marginal value of row / topo / cn / dent
    groups = [("all", "all", np.ones(len(ids), bool))]
    for s in sorted(set(stratum.values())):
        groups.append(("stratum", s, np.array([stratum[i] == s for i in ids])))
    parts = {i: dict(zip(DIMS, stratum[i].split("|"))) if stratum[i].count("|") == 3 else {d: stratum[i] for d in DIMS}
             for i in ids}
    for d in DIMS:
        for v in sorted({parts[i][d] for i in ids}):
            groups.append((d, v, np.array([parts[i][d] == v for i in ids])))
    # indicator columns: each tool, none, exactly one, exactly one by tool
    ind = [("tool:" + t, X[:, k]) for k, t in enumerate(tools)] + [("none", none), ("exactly_one", one)]
    ind += [("only:" + t, one & X[:, k]) for k, t in enumerate(tools)]
    res = {}
    for wname, wv in (("unweighted", np.ones(len(ids))), ("weighted", w)):
        num, den, keys = [], [], []
        for g, v, m in groups:
            for name, x in ind:
                num.append(m * x * wv)
                den.append(m * wv)
                keys.append((g, v, name))
        num, den = np.array(num, float).T, np.array(den, float).T
        p, lo, hi = boot_shares(num, den, fam, a.boot, a.seed)
        for (g, v, name), pp, ll, hh in zip(keys, p, lo, hi):
            res.setdefault(f"{g}={v}", {}).setdefault(wname, {})[name] = [r1(pp), r1(ll), r1(hh)]
    for g, v, m in groups:
        res[f"{g}={v}"]["n"] = int(m.sum())
        res[f"{g}={v}"]["n_weight"] = round(float(w[m].sum()), 1)

    # hard finding classes where all tools fail
    def tally(mask):
        idx = np.where(mask)[0]
        any_hard, any_sev, per_tool, ww = Counter(), Counter(), {t: Counter() for t in tools}, Counter()
        for j in idx:
            i = ids[j]
            hu, su = set(), set()
            for t in tools:
                rd = read[t][i]
                hc = set(rd["hard"]) | ({"no_frame"} if rd["n_frames"] == 0 else set())
                per_tool[t].update(hc)
                hu |= hc
                su |= rd["severe"]
            any_hard.update(hu)
            any_sev.update(su)
            for c in hu:
                ww[c] += w[j]
        return {"n_molecules": int(len(idx)),
                "eye_hard_in_any_tool": [[c, n, round(ww[c], 1)] for c, n in any_hard.most_common(a.top)],
                "probe_severe_in_any_tool": any_sev.most_common(a.top),
                "eye_hard_by_tool": {t: per_tool[t].most_common(a.top) for t in tools}}
    allfail = {"all": tally(none)}
    for g, v, m in groups:
        if g == "stratum" and (m & none).any():
            allfail[v] = tally(m & none)
            allfail[v]["eye_hard_by_tool"] = None            # per stratum: the union only (short)
    summary = {
        "definition": __doc__.split("\n\n")[1].replace("\n", " "),
        "ids": os.path.abspath(a.ids), "n_ids_list": len(ids_all), "n_ids": len(ids),
        "n_eye_refused": len(ids_all) - len(ids), "eye_refused_status": dict(refused_status),
        "set": a.set, "strata_source": strata_src,
        "arms": {t: l for t, l in arms}, "boot": a.boot, "seed": a.seed,
        "n_weight_zero": n_w0,
        "weight_note": "design weight = universe members (strata_v2.csv) / set members of the stratum; strata without "
                       "universe members weigh 0 (n_weight_zero); within one primary stratum weighted == unweighted",
        "per_tool_reading": {t: {"n_no_file": sum(1 for i in ids if read[t][i].get("no_file")),
                                 "n_no_row": sum(1 for i in ids if read[t][i].get("no_row")),
                                 "frames": sum(read[t][i]["n_frames"] for i in ids),
                                 "clean_frames": sum(read[t][i]["n_clean"] for i in ids),
                                 "unjudged_frames": sum(read[t][i]["n_unjudged"] for i in ids)} for t in tools},
        "shares_pct_point_lo_hi": res,
        "all_fail": allfail,
    }
    Path(a.out).write_text(json.dumps(summary, indent=1))
    txt = text_table(summary, tools, a.top)
    Path(str(a.out)[:-5] + ".txt" if a.out.endswith(".json") else a.out + ".txt").write_text(txt)
    print(txt)
    return 0


def text_table(S, tools, top):
    L = []
    res = S["shares_pct_point_lo_hi"]
    L.append(f"Map of open problems: {S['n_ids']} molecules ({S['set']}; {S['n_ids_list']} listed, {S['n_eye_refused']} "
             f"refused by the eye for the molecule: {S['eye_refused_status']}), strata: {S['strata_source']}; "
             f"bootstrap {S['boot']} x families; weight 0 for {S['n_weight_zero']} molecules")
    L.append("reading per tool (frames / clean frames / no file / no eye row / unjudged frames):")
    for t in tools:
        p = S["per_tool_reading"][t]
        L.append(f"  {t:18s} {p['frames']:7d} {p['clean_frames']:7d} {p['n_no_file']:5d} {p['n_no_row']:5d} "
                 f"{p['unjudged_frames']:5d}")
    def cell(d, k):
        v = d.get(k)
        return f"{v[0]:5.1f} [{v[1]:5.1f},{v[2]:5.1f}]" if v and v[0] is not None else "    -"
    for wname in ("unweighted", "weighted"):
        L.append(f"\n{wname}: share of molecules with >= 1 clean frame, % [95 % CI] (strata with n >= {MIN_N_TEXT}; all in the JSON)")
        hdr = f"{'group':28s} {'n':>5s} " + " ".join(f"{t[:20]:>20s}" for t in tools) + f" {'none':>20s} {'exactly one':>20s}"
        L.append(hdr)
        keys = ["all=all"] + [k for k in res if k.split("=")[0] in DIMS] + \
               sorted((k for k in res if k.startswith("stratum=") and res[k]["n"] >= MIN_N_TEXT), key=lambda k: -res[k]["n"])
        for k in keys:
            d = res[k][wname]
            L.append(f"{k[:28]:28s} {res[k]['n']:5d} " + " ".join(f"{cell(d, 'tool:' + t):>20s}" for t in tools)
                     + f" {cell(d, 'none'):>20s} {cell(d, 'exactly_one'):>20s}")
        d = res["all=all"][wname]
        L.append("exactly one tool clean, by tool (all): " + ", ".join(f"{t} {cell(d, 'only:' + t).strip()}" for t in tools))
    af = S["all_fail"]["all"]
    L.append(f"\nall tools without a clean frame: {af['n_molecules']} molecules; eye hard classes present in any tool "
             f"(molecules, design-weight sum):")
    for c, n, ww in af["eye_hard_in_any_tool"][:top]:
        L.append(f"  {c:40s} {n:5d} {ww:10.1f}")
    L.append("probe severe classes present in any tool: " + ", ".join(f"{c} {n}" for c, n in af["probe_severe_in_any_tool"]))
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    sys.exit(main())
