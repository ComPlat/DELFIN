#!/usr/bin/env python3
"""geom_report.py -- aggregates of geom_audit.py arm files (29.10.2026).  Prints aggregates only; the
20-worst lists per category (refcode, frame, value) go to --worst DIR as *_ccdc_* files (gitignored).

    python geom_report.py --dir AUDIT_DIR --arms main,base,cand --pair main,cand \
        [--ref ref_a,ref_b] [--worst AUDIT_DIR]
Category of a frame = any unit beyond the crystal sev threshold; 'topo' = frame not mappable onto the
SMILES graph (bond broken / formed), counted defective in every 'any' column.
"""
import argparse
import json
import re
from collections import Counter, defaultdict

import numpy as np

CATS = ["pi", "mpl", "dang", "hyb", "con", "bnd"]
QCAT = {"ring_oop": "pi", "chel_twist": "pi", "donor_oop": "mpl", "ring_mdist": "mpl", "lp_misdir": "dang",
        "sp_donor": "dang", "mdx_1sub": "dang", "sp2_sum": "hyb", "sp3_dev": "hyb", "sp_lin": "hyb",
        "m_contact": "con", "nb_clash": "con", "bond_len": "bnd", "ml_len": "bnd"}


def gr_load(path):
    out = {}
    for ln in open(path):
        r = json.loads(ln)
        if r.get("st") == "ok" and r.get("frames"):
            out[r["rid"]] = r
    return out


def gr_mapped(fr):
    return "sev" in fr


def gr_def(fr, cats=CATS):
    if not gr_mapped(fr):
        return True
    return any(fr["sev"].get(c, 0) > 0 for c in cats)


def gr_pattern(lab):
    s = re.sub(r"-conf\d+", "-conf*", lab)
    s = re.sub(r"chelate-\d+", "chelate-*", s)
    s = re.sub(r"_mirror", "", s)
    return s[:26] or "(none)"


def gr_boot(rids, val, reps=2000, seed=7):
    """Family-clustered bootstrap (family = refcode root) of the mean of val[rid]."""
    fam = defaultdict(list)
    for r in rids:
        fam[r[:6]].append(val[r])
    keys = list(fam)
    sums = np.array([sum(fam[k]) for k in keys], float)
    cnts = np.array([len(fam[k]) for k in keys], float)
    rng = np.random.default_rng(seed)
    est = []
    for _ in range(reps):
        idx = rng.integers(0, len(keys), len(keys))
        est.append(sums[idx].sum() / cnts[idx].sum())
    return float(sums.sum() / cnts.sum()), float(np.percentile(est, 2.5)), float(np.percentile(est, 97.5))


def gr_order(r):
    """Score order (lowest first, stable; unmapped frames last)."""
    fr = r["frames"]
    return sorted(range(len(fr)), key=lambda k: (fr[k].get("score") is None, fr[k].get("score") or 0, k))


def gr_arm_table(name, D, rids):
    fr_all = [f for r in rids for f in D[r]["frames"]]
    n = len(fr_all)
    row = {"arm": name, "systems": len(rids), "frames": n, "fps": n / max(len(rids), 1)}
    row["topo_fr"] = sum(not gr_mapped(f) for f in fr_all) / n
    for c in CATS:
        row[c + "_fr"] = sum(gr_mapped(f) and f["sev"].get(c, 0) > 0 for f in fr_all) / n
        row[c + "_f0"] = sum(gr_mapped(D[r]["frames"][0]) and D[r]["frames"][0]["sev"].get(c, 0) > 0 for r in rids) / len(rids)
    row["any_fr"] = sum(gr_def(f) for f in fr_all) / n
    row["any_f0"] = sum(gr_def(D[r]["frames"][0]) for r in rids) / len(rids)
    row["clean1"] = sum(any(not gr_def(f) for f in D[r]["frames"]) for r in rids) / len(rids)
    nob = [c for c in CATS if c != "bnd"]
    row["any_f0_nobnd"] = sum(gr_def(D[r]["frames"][0], nob) for r in rids) / len(rids)
    row["clean1_nobnd"] = sum(any(not gr_def(f, nob) for f in D[r]["frames"]) for r in rids) / len(rids)
    row["dup_fr"] = sum(f.get("dup_of") is not None for f in fr_all) / n
    row["sorted_f0"] = sum(gr_def(D[r]["frames"][gr_order(D[r])[0]]) for r in rids) / len(rids)
    return row


def gr_print_table(rows):
    cols = ["systems", "frames", "fps", "any_fr", "any_f0", "any_f0_nobnd", "clean1", "clean1_nobnd", "sorted_f0",
            "topo_fr", "dup_fr"] + [c + "_fr" for c in CATS] + [c + "_f0" for c in CATS]
    print("| arm | " + " | ".join(cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for r in rows:
        cells = []
        for c in cols:
            v = r[c]
            cells.append(f"{v:.0f}" if c in ("systems", "frames") else f"{v:.1f}" if c == "fps" else f"{100 * v:.1f}")
        print(f"| {r['arm']} | " + " | ".join(cells) + " |")


def gr_family(name, D, rids):
    fam = defaultdict(lambda: [0, 0, Counter()])
    for r in rids:
        for f in D[r]["frames"]:
            x = fam[f["fam"]]
            x[0] += 1
            if gr_def(f):
                x[1] += 1
            if not gr_mapped(f):
                x[2]["topo"] += 1
            else:
                for c in CATS:
                    if f["sev"].get(c, 0):
                        x[2][c] += 1
    print(f"\n#### {name}: defect rate by frame family (share of frames)")
    print("| family | frames | any | " + " | ".join(CATS) + " | topo |")
    print("|---" * (len(CATS) + 4) + "|")
    for k, (n, d, cc) in sorted(fam.items(), key=lambda t: -t[1][0]):
        print(f"| {k} | {n} | {100 * d / n:.1f} | " + " | ".join(f"{100 * cc[c] / n:.1f}" for c in CATS) +
              f" | {100 * cc['topo'] / n:.1f} |")
    # frame-0 family
    f0 = Counter(D[r]["frames"][0]["fam"] for r in rids)
    print(f"frame-0 family: " + ", ".join(f"{k} {100 * v / len(rids):.1f} %" for k, v in f0.most_common()))


def gr_paths(name, D, rids, top=6):
    print(f"\n#### {name}: top label patterns per category (defective frames, share of all defective in category; rate)")
    for c in CATS + ["topo"]:
        cnt, tot = Counter(), Counter()
        for r in rids:
            for f in D[r]["frames"]:
                p = gr_pattern(f["lab"])
                tot[p] += 1
                hit = (not gr_mapped(f)) if c == "topo" else (gr_mapped(f) and f["sev"].get(c, 0) > 0)
                if hit:
                    cnt[p] += 1
        s = sum(cnt.values())
        if not s:
            continue
        items = ", ".join(f"{p} {100 * v / s:.0f} % (rate {100 * v / tot[p]:.0f} %)" for p, v in cnt.most_common(top))
        print(f"- {c} (n={s}): {items}")
    # worst quantity mix
    qc = Counter()
    for r in rids:
        for f in D[r]["frames"]:
            for q, w in f.get("worst", {}).items():
                if w[3] == 2:
                    qc[q] += 1
    n = sum(len(D[r]["frames"]) for r in rids)
    print("- sev frames per quantity: " + ", ".join(f"{q} {100 * v / n:.1f} %" for q, v in qc.most_common()))


def gr_pair(A, B, na, nb, rids):
    print(f"\n#### paired {na} -> {nb} (n = {len(rids)} common systems; family-clustered bootstrap 95 % CI)")
    for what, fn in (("best-frame defect-free", lambda r, D: any(not gr_def(f) for f in D[r]["frames"])),
                     ("frame 0 defect-free", lambda r, D: not gr_def(D[r]["frames"][0])),
                     ("score-sorted frame 0 defect-free", lambda r, D: not gr_def(D[r]["frames"][gr_order(D[r])[0]]))):
        va = {r: fn(r, A) for r in rids}
        vb = {r: fn(r, B) for r in rids}
        worse = sum(va[r] and not vb[r] for r in rids)
        better = sum(vb[r] and not va[r] for r in rids)
        m, lo, hi = gr_boot(rids, {r: float(vb[r]) - float(va[r]) for r in rids})
        print(f"- {what}: {na} {100 * np.mean([va[r] for r in rids]):.1f} %, {nb} {100 * np.mean([vb[r] for r in rids]):.1f} %; "
              f"worse {worse}, better {better}; net {100 * m:+.1f} pp [{100 * lo:+.1f}, {100 * hi:+.1f}]")
    # frame multiplication
    da = np.array([len(A[r]["frames"]) for r in rids])
    db = np.array([len(B[r]["frames"]) for r in rids])
    print(f"- frames/system: {na} mean {da.mean():.1f} median {np.median(da):.0f}; {nb} mean {db.mean():.1f} median {np.median(db):.0f}; "
          f"systems with more frames {np.sum(db > da)}, fewer {np.sum(db < da)}; systems x>=5 more {np.sum(db >= 5 * np.maximum(da, 1))}")
    fa = Counter(f["fam"] for r in rids for f in A[r]["frames"])
    fb = Counter(f["fam"] for r in rids for f in B[r]["frames"])
    for k in sorted(set(fa) | set(fb), key=lambda k: -(fb[k] - fa[k])):
        da_ = sum(gr_def(f) for r in rids for f in A[r]["frames"] if f["fam"] == k)
        db_ = sum(gr_def(f) for r in rids for f in B[r]["frames"] if f["fam"] == k)
        dupb = sum(f.get("dup_of") is not None for r in rids for f in B[r]["frames"] if f["fam"] == k)
        print(f"  - {k}: {na} {fa[k]} frames ({100 * da_ / max(fa[k], 1):.0f} % def), {nb} {fb[k]} frames "
              f"({100 * db_ / max(fb[k], 1):.0f} % def, {100 * dupb / max(fb[k], 1):.0f} % near-dup)")


def gr_score(name, D, rids):
    """Task D: is the score-best frame closer to the crystal than frame 0 / the median frame?"""
    d_rmsd, d_k2, rho, win, n = [], [], [], 0, 0
    for r in rids:
        fr = [f for f in D[r]["frames"] if f.get("score") is not None and f.get("rmsd") is not None]
        if len(fr) < 2:
            continue
        o = min(fr, key=lambda f: (f["score"], f["k"]))
        f0 = D[r]["frames"][0]
        if f0.get("rmsd") is None:
            continue
        n += 1
        d_rmsd.append(o["rmsd"] - f0["rmsd"])
        if o.get("k2") is not None and f0.get("k2") is not None:
            d_k2.append(o["k2"] - f0["k2"])
        s = np.array([f["score"] for f in fr])
        q = np.array([f["rmsd"] for f in fr])
        if np.ptp(s) > 0 and np.ptp(q) > 0:
            rs = np.argsort(np.argsort(s))
            rq = np.argsort(np.argsort(q))
            rho.append(float(np.corrcoef(rs, rq)[0, 1]))
        med = np.median(q)
        win += o["rmsd"] <= med
    if not n:
        return
    d_rmsd, d_k2 = np.array(d_rmsd), np.array(d_k2)
    print(f"- {name}: n={n}; RMSD(score-best) - RMSD(frame 0): mean {d_rmsd.mean():+.3f} A, median {np.median(d_rmsd):+.3f}, "
          f"closer {np.mean(d_rmsd < -0.05) * 100:.0f} %, farther {np.mean(d_rmsd > 0.05) * 100:.0f} %; "
          f"K2 diff mean {d_k2.mean():+.3f} A (closer {np.mean(d_k2 < -0.02) * 100:.0f} %, farther {np.mean(d_k2 > 0.02) * 100:.0f} %); "
          f"score-best at or below the system's median RMSD {100 * win / n:.0f} %; within-system Spearman(score, RMSD) median {np.median(rho):+.2f}")


def gr_worst(name, D, rids, out):
    with open(out, "w") as fh:
        for c in CATS:
            lst = []
            for r in rids:
                for f in D[r]["frames"]:
                    for q, w in f.get("worst", {}).items():
                        if QCAT[q] == c and w[3] == 2:
                            lst.append((w[0], r, f["k"], q, w[1], w[2], f["lab"]))
            lst.sort(reverse=True)
            seen, uniq = set(), []
            for x in lst:                       # one (the worst) frame per system
                if x[1] not in seen:
                    seen.add(x[1])
                    uniq.append(x)
            lst = uniq
            fh.write(f"## {c}\n")
            for e, r, k, q, v, wh, lab in lst[:20]:
                fh.write(f"{r}\t{k}\t{q}\t{v}\texceed={e}\t{wh}\t{lab}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--arms", required=True)
    ap.add_argument("--pair", default="")
    ap.add_argument("--ref", default="")
    ap.add_argument("--worst", default="")
    a = ap.parse_args()
    arms = a.arms.split(",")
    D = {x: gr_load(f"{a.dir}/arm_{x}_ccdc_.jsonl") for x in arms}
    common = sorted(set.intersection(*[set(D[x]) for x in arms]))
    print(f"### common systems of {', '.join(arms)}: {len(common)}\n")
    gr_print_table([gr_arm_table(x, D[x], common) for x in arms])
    for x in arms:
        gr_family(x, D[x], common)
    for x in arms:
        gr_paths(x, D[x], common)
    if a.pair:
        p, q = a.pair.split(",")
        gr_pair(D[p], D[q], p, q, common)
    print("\n#### Task D: score-best frame vs crystal (heavy-atom RMSD, K2 = max |M-D - crystal|)")
    for x in arms:
        gr_score(x, D[x], common)
    if a.worst:
        for x in arms:
            gr_worst(x, D[x], common, f"{a.worst}/worst20_{x}_ccdc_.txt")
    if a.ref:
        for x in a.ref.split(","):
            R = gr_load(f"{a.dir}/arm_{x}_ccdc_.jsonl")
            base = arms[0]
            cm = sorted(set(R) & set(D[base]))
            print(f"\n### reference {x} vs {base} on their {len(cm)} common systems\n")
            gr_print_table([gr_arm_table(base, D[base], cm), gr_arm_table(x, R, cm)])
            gr_family(x, R, cm)
            gr_score(x, R, cm)
            if a.worst:
                gr_worst(x, R, cm, f"{a.worst}/worst20_{x}_ccdc_.txt")


if __name__ == "__main__":
    main()
