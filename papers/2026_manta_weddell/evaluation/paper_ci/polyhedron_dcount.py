"""polyhedron_dcount.py OUT.json LABEL ROWS.json ARCHIVE_DIR POOL.txt [LABEL ROWS ARCHIVE POOL ...]

12.11.2026: four-coordinate centres whose polyhedron contradicts the d-electron count.
  d8  (Pt, Pd, Au, Rh, Ir): a tetrahedral frame (tau4 > 0.7) is implausible.
  d10 (Zn, Cd, Hg, Cu, Ag): a square-planar frame (tau4 < 0.3) is implausible.
  tau4 = (360 - a - b) / 141 with a, b the two largest L-M-L angles (Yang, Powell, Houser 2007);
  the cut-offs 0.7 and 0.3 are ours.  Ni d8 is reported apart (tetrahedral Ni(II) is real).
Systems: one metal (elec_metals), modal CN 4, class from WEDDELL's d-electron count of that tool's
reading.  Donors = the four nearest non-H atoms of the metal.  Systems whose crystal has the
'implausible' polyhedron (crystal T-4 for d8, SP-4 for d10; poly_ccdc, continuous-shape label) are
counted apart ('crystal exceptions') and left out of the main numbers.
Per tool: frames with the implausible polyhedron (per frame and as mean of per-molecule shares),
how many WEDDELL calls hard (for other reasons; no WEDDELL type tests the polyhedron), and the
molecules that count as clean (>= 1 frame without hard finding) only through implausible frames.
Every count is given per entry and per distinct molecule (draft data/per_molecule.py: weight
1/|entries of the molecule|).  fv_frame_types None with n_hard_frames 0 = every frame clean.
Labels from the second on are the comparison tools; their 'common' summary keeps the molecules that
every comparison tool has, in the same class (one molecule set for all tools)."""
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.expanduser("~/draft_SMILES2xyz/data"))
from per_molecule import molecule_map, molecule_weights  # noqa: E402

D8 = {"Pt", "Pd", "Au", "Rh", "Ir"}
D10 = {"Zn", "Cd", "Hg", "Cu", "Ag"}
CLASSES = ("d8", "d10", "Ni_d8")


def _xyz_frames(path):
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0])
        at = [l.split() for l in lines[i + 2:i + 2 + n]]
        yield [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at])
        i += n + 2


def tau4(el, X, metal):
    m = el.index(metal)
    d = np.linalg.norm(X - X[m], axis=1)
    c = [j for j in np.argsort(d) if j != m and el[j] != "H"][:4]
    v = [(X[j] - X[m]) / d[j] for j in c]
    a = sorted((np.degrees(np.arccos(np.clip(v[p] @ v[q], -1, 1))) for p in range(4) for q in range(p + 1, 4)),
               reverse=True)
    return (360 - a[0] - a[1]) / 141.0


def klass(r):
    me, dc = r.get("elec_metals"), str(r.get("elec_dcounts"))
    if not me or not me.isalpha() or r.get("modal_metal_CN") != 4:
        return None
    if me == "Ni" and dc == "8":
        return "Ni_d8"
    if me in D8 and dc == "8":
        return "d8"
    if me in D10 and dc == "10":
        return "d10"
    return None


def poly_records(rows_path, arch):
    """one record per measured system"""
    per = {}
    for r in json.load(open(rows_path)):
        k = klass(r)
        f = os.path.join(arch, r["refcode"] + ".xyz") if k else None
        if not k or not os.path.exists(f):
            continue
        try:
            t = [tau4(el, X, r["elec_metals"]) for el, X in _xyz_frames(f)]
        except (ValueError, IndexError):
            continue
        if not t:
            continue
        bad = [bool(x > 0.7) if k != "d10" else bool(x < 0.3) for x in t]
        ft = r.get("fv_frame_types")
        if ft is not None and len(ft) == len(t):
            hard = [bool(x) for x in ft]
        elif ft is None and r.get("n_hard_frames") == 0:
            hard = [False] * len(t)
        else:
            hard = None
        pc = r.get("poly_ccdc") or ""
        cr = "T-4" if pc.startswith("T-4") else "SP-4" if pc.startswith("SP-4") else "SS-4" if pc.startswith("SS-4") \
            else "other" if pc else None
        clean = [not h for h in hard] if hard is not None else None
        per[r["refcode"]] = dict(
            k=k, n=len(t), nbad=sum(bad), any_bad=any(bad), all_bad=all(bad),
            bad_hard=sum(b and h for b, h in zip(bad, hard)) if hard is not None else None,
            clean_only_bad=bool(clean and any(clean) and all(b for b, c in zip(bad, clean) if c)),
            hard_known=hard is not None, cr=cr,
            crystal_exception=(k == "d10" and cr == "SP-4") or (k != "d10" and cr == "T-4"))
    return per


def class_totals(per, mol_of, keep=None):
    out = {}
    for k in CLASSES:
        allk = {rc: p for rc, p in per.items() if p["k"] == k and (keep is None or rc in keep)}
        P = {rc: p for rc, p in allk.items() if not p["crystal_exception"]}
        if not P:
            continue
        w = molecule_weights(list(P), mol_of)
        mol = defaultdict(list)
        for rc, p in P.items():
            mol[mol_of.get(rc, rc)].append(p)
        s = dict(entries=len(P), molecules=len(mol),
                 crystal_exception_entries=len(allk) - len(P),
                 crystal_exception_molecules=len({mol_of.get(rc, rc) for rc, p in allk.items() if p["crystal_exception"]}),
                 hard_unknown_entries=sum(not p["hard_known"] for p in P.values()),
                 frames=sum(p["n"] for p in P.values()), frames_bad=sum(p["nbad"] for p in P.values()),
                 frames_bad_hard=sum(p["bad_hard"] or 0 for p in P.values()),
                 frames_per_molecule_mean=float(np.mean([np.mean([q["n"] for q in g]) for g in mol.values()])),
                 entries_any_bad=sum(p["any_bad"] for p in P.values()),
                 entries_all_bad=sum(p["all_bad"] for p in P.values()),
                 entries_clean_only_bad=sum(p["clean_only_bad"] for p in P.values()),
                 mol_any_bad=sum(w[rc] * p["any_bad"] for rc, p in P.items()),
                 mol_clean_only_bad=sum(w[rc] * p["clean_only_bad"] for rc, p in P.items()),
                 mol_frame_share_bad_pct=100 * float(np.mean(
                     [np.mean([q["nbad"] / q["n"] for q in g]) for g in mol.values()])),
                 crystal_n=sum(p["cr"] is not None for p in allk.values()),
                 crystal_T4=sum(p["cr"] == "T-4" for p in allk.values()),
                 crystal_SP4=sum(p["cr"] == "SP-4" for p in allk.values()),
                 crystal_SS4=sum(p["cr"] == "SS-4" for p in allk.values()))
        s["frames_bad_pct"] = 100 * s["frames_bad"] / s["frames"]
        out[k] = s
    return out


def show(label, out):
    for k, s in out.items():
        print(f"{label:22s} {k:6s} mol {s['molecules']:4d} (entries {s['entries']:4d}, crystal exc. "
              f"{s['crystal_exception_molecules']} mol, hard unknown {s['hard_unknown_entries']}) | frames/mol "
              f"{s['frames_per_molecule_mean']:.1f} | bad frames {s['frames_bad']}/{s['frames']} "
              f"({s['frames_bad_pct']:.1f} %), per molecule {s['mol_frame_share_bad_pct']:.2f} % | bad+hard "
              f"{s['frames_bad_hard']} | clean only via bad: {s['mol_clean_only_bad']:.1f} mol | "
              f"crystal T4/SP4/SS4/n {s['crystal_T4']}/{s['crystal_SP4']}/{s['crystal_SS4']}/{s['crystal_n']}")


if __name__ == "__main__":
    a = sys.argv[2:]
    labels = [a[i] for i in range(0, len(a), 4)]
    res, recs, mols = {}, {}, {}
    for i in range(0, len(a), 4):
        label, rows_path, arch, pool_path = a[i:i + 4]
        pool = dict(l.strip().split("|", 1) for l in open(pool_path) if "|" in l)
        mols[label] = molecule_map(pool)[0]
        recs[label] = poly_records(rows_path, arch)
        res[label] = class_totals(recs[label], mols[label])
        show(label, res[label])
    cmp_labels = labels[1:]
    if len(cmp_labels) > 1:
        common = set.intersection(*[set(recs[l]) for l in cmp_labels])
        common = {rc for rc in common if len({recs[l][rc]["k"] for l in cmp_labels}) == 1}
        res["_common_refcodes_n"] = len(common)
        for l in cmp_labels:
            res[l + "_common"] = class_totals(recs[l], mols[l], keep=common)
            show(l + "_common", res[l + "_common"])
    res["_command"] = " ".join(sys.argv)
    json.dump(res, open(sys.argv[1], "w"), indent=1, default=float)
