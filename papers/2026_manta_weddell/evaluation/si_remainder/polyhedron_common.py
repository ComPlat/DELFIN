"""Polyhedron defaults on the held-out common set (pending item ~line 302 of the manuscript).

Usage: python polyhedron_common.py ROWS[,ROWS2,...] COMMON_IDS.txt OUT.json LABEL=CANON_DIR[@ORIG_DIR1,ORIG_DIR2] ...

Question: on how many molecules of the common set does a tool emit a four-coordinate polyhedron that contradicts
the d-electron count (rxembed square-planar at d10, Molassembler tetrahedral Pt(II)/Pd(II), ...)?

Class of a molecule (one definition for every tool, independent of the tool's frames): single metal, WEDDELL's
d-electron count from the input (elec_metals / elec_dcounts) and coordination number 4 in the crystal
(coord_cn_ccdc == [4]), read from the first reading in ROWS that has a read row for the system (the frozen MANTA
reading first; these fields are input- and crystal-derived).  d8 = Pt, Pd, Au, Rh, Ir with d count 8; d10 = Zn,
Cd, Hg, Cu, Ag with d count 10; Ni d8 apart (tetrahedral Ni(II) is real).  Crystal exceptions (crystal
continuous-shape label T-4 for d8, SP-4 for d10; poly_ccdc) are left out, as in PAPER_CI/polyhedron_dcount.py.
Implausible frame: tau4 > 0.7 (d8) or tau4 < 0.3 (d10), tau4 from the four nearest non-H atoms of the metal
(PAPER_CI/polyhedron_dcount.tau4, Yang, Powell, Houser 2007; cut-offs ours).
Per tool and class, share of the class molecules (a molecule the tool did not build counts as not affected; the
number of built molecules is reported):
  first     the first frame the tool emitted (original archive, emitted order; the canonical archive is md5-sorted)
            is implausible -- the tool's default choice as a user receives it
  majority  more than half of the emitted frames are implausible
  all       every emitted frame is implausible
  any       at least one emitted frame is implausible (rises with the number of frames: MANTA and the
            conformer-generating tools emit many, a distorted frame can cross the cut-off without a polyhedron choice)
  frame_share  mean over built molecules of the share of implausible frames
95 % percentile bootstrap over molecules (2000 resamples, seed 12; one replicate set for all tools).  The held-out
set is SMILES-deduplicated, so one entry is one molecule.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.expanduser("~/agent_workspace/PAPER_CI"))
from polyhedron_dcount import D8, D10, _xyz_frames, tau4  # noqa: E402

B, SEED = 2000, 12
INDICATORS = ("first", "majority", "all", "any")


def cls_of(r):
    me, dc = r.get("elec_metals"), str(r.get("elec_dcounts"))
    if not me or not me.isalpha() or r.get("coord_cn_ccdc") != [4]:
        return None
    if me == "Ni" and dc == "8":
        return "Ni_d8"
    if me in D8 and dc == "8":
        return "d8"
    if me in D10 and dc == "10":
        return "d10"
    return None


def frames_tau(args):
    """(tau4 of every frame of the canonical file, tau4 of the first emitted frame or None)."""
    path, origs, metal = args
    if not os.path.exists(path):
        return None
    try:
        allt = [tau4(el, X, metal) for el, X in _xyz_frames(path)]
    except (ValueError, IndexError):
        return "error"
    first = None
    op = next((p for p in origs if os.path.exists(p)), None)
    if op is not None:
        try:
            for el, X in _xyz_frames(op):
                first = tau4(el, X, metal)
                break
        except (ValueError, IndexError):
            first = None
    return allt, first


def boot(vals_by_tool, n):
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, n, size=(B, n))
    return {t: (100 * float(np.percentile(v[idx].mean(axis=1), 2.5)), 100 * float(np.percentile(v[idx].mean(axis=1), 97.5)))
            for t, v in vals_by_tool.items()}


def run():
    rows_f, ids_f, out_f = sys.argv[1:4]
    tools = {}
    for a in sys.argv[4:]:
        lab, spec = a.split("=", 1)
        canon, _, orig = spec.partition("@")
        tools[lab] = (canon, [d for d in orig.split(",") if d])
    ids = [l.strip() for l in open(ids_f) if l.strip()]
    idset = set(ids)
    rows, src_n = {}, {}
    for f in rows_f.split(","):
        n0 = len(rows)
        for r in json.load(open(f)):
            rc = r.get("refcode")
            if rc not in idset or rc in rows or r.get("n_frames") is None:
                continue
            rows[rc] = r
        src_n[os.path.basename(f)] = len(rows) - n0
    C = {}
    for rc in ids:
        r = rows.get(rc)
        k = cls_of(r) if r else None
        if k is None:
            continue
        pc = r.get("poly_ccdc") or ""
        exc = (k == "d10" and pc.startswith("SP-4")) or (k != "d10" and pc.startswith("T-4"))
        C[rc] = dict(k=k, metal=r["elec_metals"], exc=exc, cr=pc.split(" ")[0] if pc else None)
    out = {"n_common": len(ids), "n_common_with_class_row": len(rows), "class_rows_from": src_n,
           "classes": {}, "tools": {t: {"canon": os.path.basename(c), "orig": [os.path.basename(o) for o in oo]}
                                    for t, (c, oo) in tools.items()}, "B": B, "seed": SEED}
    per_tool = {}
    keys = sorted(C)
    with ProcessPoolExecutor(max_workers=16) as ex:
        for t, (cdir, odirs) in tools.items():
            args = [(os.path.join(cdir, rc + ".xyz"), [os.path.join(o, rc + ".xyz") for o in odirs], C[rc]["metal"])
                    for rc in keys]
            per_tool[t] = dict(zip(keys, ex.map(frames_tau, args, chunksize=20)))
    tot = {t: {i: 0 for i in INDICATORS} for t in tools}
    for k in ("d8", "d10", "Ni_d8"):
        allk = [rc for rc in keys if C[rc]["k"] == k]
        mol = [rc for rc in allk if not C[rc]["exc"]]
        d = {"n_molecules": len(mol), "n_crystal_exceptions": len(allk) - len(mol),
             "crystal_labels": {lab: sum(1 for rc in allk if C[rc]["cr"] == lab) for lab in ("T-4", "SP-4", "SS-4")},
             "metals": {m: sum(1 for rc in mol if C[rc]["metal"] == m) for m in sorted({C[rc]["metal"] for rc in mol})},
             "tools": {}}
        out["classes"][k] = d
        if not mol:
            continue
        V = {i: {} for i in INDICATORS}
        for t in tools:
            vals = {i: [] for i in INDICATORS}
            sh, nb, err, nofirst = [], 0, 0, 0
            per_metal = {}
            for rc in mol:
                res = per_tool[t][rc]
                if res is None or res == "error" or not res[0]:
                    nb += res is None
                    err += res == "error"
                    for i in INDICATORS:
                        vals[i].append(0.0)
                    continue
                ta, first = res
                isbad = (lambda x: x < 0.3) if k == "d10" else (lambda x: x > 0.7)
                bad = [isbad(x) for x in ta]
                f = isbad(first) if first is not None else False
                nofirst += first is None
                v = {"first": f, "majority": sum(bad) > len(bad) / 2, "all": all(bad), "any": any(bad)}
                for i in INDICATORS:
                    vals[i].append(float(v[i]))
                sh.append(sum(bad) / len(bad))
                pm = per_metal.setdefault(C[rc]["metal"], {"built": 0, **{i: 0 for i in INDICATORS}})
                pm["built"] += 1
                for i in INDICATORS:
                    pm[i] += int(v[i])
            s = {"n_not_built": nb, "n_unreadable": err, "n_built": len(mol) - nb - err, "n_first_missing": nofirst,
                 "frame_share_pct_mean_built": 100 * float(np.mean(sh)) if sh else None, "per_metal": per_metal}
            for i in INDICATORS:
                V[i][t] = np.array(vals[i])
                s[i] = int(sum(vals[i]))
                s[i + "_pct"] = 100 * sum(vals[i]) / len(mol)
                if k in ("d8", "d10"):
                    tot[t][i] += int(sum(vals[i]))
            d["tools"][t] = s
        for i in INDICATORS:
            ci = boot(V[i], len(mol))
            for t in tools:
                d["tools"][t][i + "_pct_ci95"] = ci[t]
    nk = sum(out["classes"][k]["n_molecules"] for k in ("d8", "d10"))
    out["d8_d10"] = {"n_molecules": nk, "pct_of_common": 100 * nk / len(ids),
                     "tools": {t: {**{i: tot[t][i] for i in INDICATORS},
                                   **{i + "_pct_of_d8_d10": 100 * tot[t][i] / nk for i in INDICATORS},
                                   **{i + "_pct_of_common": 100 * tot[t][i] / len(ids) for i in INDICATORS}}
                               for t in tools}}
    json.dump(out, open(out_f, "w"), indent=1)
    for k, d in out["classes"].items():
        print(k, d["n_molecules"], "exc", d["n_crystal_exceptions"], d["metals"])
        for t, s in d.get("tools", {}).items():
            print(f"   {t:20s} built {s['n_built']:4d} nofirst {s['n_first_missing']:4d} | " +
                  " | ".join(f"{i} {s[i + '_pct']:5.1f} [{s[i + '_pct_ci95'][0]:.1f}-{s[i + '_pct_ci95'][1]:.1f}]"
                             for i in INDICATORS) + f" | share {s['frame_share_pct_mean_built'] or 0:.1f}")
    print(json.dumps(out["d8_d10"], indent=1))


if __name__ == "__main__":
    run()
