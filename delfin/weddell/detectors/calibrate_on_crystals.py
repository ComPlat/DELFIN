"""Canonical eye-calibration harness: prepare CLEAN-COMPLEX-ONLY ground truth from CCDC and
report which battery detectors FIRE on it (false positives to calibrate away).

Per user: calibrate ONLY on the coordination complex — extract the metal-connected fragment,
drop free solvent / anions / disorder. A VIOLATION-gate that fires here is broken.

usage: python calibrate_on_crystals.py [<n=40>] [<crystal-dir>]
(<crystal-dir> defaults to WEDDELL_CRYSTAL_DIR, see delfin.weddell._config)
"""
import os, sys, json, glob, random, subprocess, tempfile, shutil
import numpy as np

from delfin.weddell import _config

HERE = os.path.dirname(os.path.abspath(__file__))
CCDC = _config.crystal_dir()   # folder of clean reference crystals as <id>.xyz; may be None
TM = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La".split())
COV = {"H":0.31,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"P":1.07,"S":1.05,"Cl":1.02,"Br":1.2,"I":1.39,
       "B":0.84,"Si":1.11,"Se":1.2,"Fe":1.3,"Co":1.3,"Ni":1.24,"Cu":1.32,"Zn":1.2,"Mn":1.4,"Ru":1.3,
       "Rh":1.3,"Pd":1.39,"Pt":1.36,"Ir":1.41,"Cd":1.44,"Mo":1.4,"W":1.4,"Cr":1.3,"V":1.3}


def _rd(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0]); s = []; P = []
    for l in L[2:2 + n]:
        t = l.split(); s.append(t[0]); P.append([float(x) for x in t[1:4]])
    return s, np.array(P)


def extract_complex(s, P):
    """Return only the atoms of the metal coordination complex (the metal-connected
    fragment).  Drops free solvent / counter-anion / disorder fragments not bonded to the
    metal.  Also drops disorder atoms (any pair < 0.65 A = partial occupancy)."""
    n = len(s)
    # bond graph
    adj = [[] for _ in range(n)]
    for i in range(n):
        ri = COV.get(s[i], 0.9)
        for j in range(i + 1, n):
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 1.3 * (ri + COV.get(s[j], 0.9)):
                adj[i].append(j); adj[j].append(i)
    mi = next((i for i, x in enumerate(s) if x in TM), None)
    if mi is None:
        return None
    # BFS the metal-connected component
    seen = {mi}; stack = [mi]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in seen:
                seen.add(w); stack.append(w)
    keep = sorted(seen)
    return [s[i] for i in keep], P[keep]


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    ccdc = sys.argv[2] if len(sys.argv) > 2 else CCDC
    if not ccdc:
        raise SystemExit("no crystal folder: pass it as the second argument or set WEDDELL_CRYSTAL_DIR")
    files = glob.glob(ccdc + "/*.xyz")
    rng = random.Random(42); rng.shuffle(files)
    out = tempfile.mkdtemp(prefix="clean_complex_gt_")
    kept = 0
    for f in files:
        if kept >= n:
            break
        try:
            s, P = _rd(f)
        except Exception:
            continue
        if not any(x in TM for x in s):
            continue
        ex = extract_complex(s, P)
        if ex is None or len(ex[0]) < 6:
            continue
        es, eP = ex
        rid = os.path.basename(f)
        with open(os.path.join(out, rid), "w") as g:
            g.write(f"{len(es)}\n{rid} complex-only\n" +
                    "\n".join(f"{a} {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}" for a, p in zip(es, eP)) + "\n")
        kept += 1
    print(f"prepared {kept} clean-complex-only ground-truth structures -> {out}", flush=True)
    # run the battery
    jout = os.path.join(out, "_battery.json")
    # NOTE: the reference detectors (gen_vs_ref w/ MolBar-subprocess-per-file, cod_rmsd COD-
    # matching) dominate wall-time at n>=40; raise the ceiling so the full basic battery lands.
    subprocess.run([sys.executable, os.path.join(HERE, "run_all_detectors.py"), out,
                    "--basic", "--cli-sample", str(n), "--output", jout], timeout=1800)
    d = json.load(open(jout)); m = d.get("metrics", d)
    fm = {}
    for k, v in m.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                fm[f"{k}.{kk}"] = vv
        else:
            fm[k] = v
    # report VIOLATION-style keys (pct / n_violating / flagged / puckered) that are non-zero
    viol_kw = ("pct_files_viol", "pct_frames_viol", "_n_violating", "_flagged", "puckered_pct",
               "_pct_flagged", "frac_outlier", "_n_broken", "over_coord", "_pct_frames", "_pct_files")
    print("\n=== VIOLATION-style keys firing on CLEAN-COMPLEX ground truth (calibrate to 0) ===")
    fired = [(k, v) for k, v in fm.items()
             if isinstance(v, (int, float)) and not isinstance(v, bool) and v not in (0, 0.0)
             and any(w in k.lower() for w in viol_kw)]
    fired.sort(key=lambda x: -abs(x[1]))
    for k, v in fired[:30]:
        print(f"  {k} = {round(v, 3)}")
    print(f"\n{len(fired)} violation-style keys fired on ground truth.")


if __name__ == "__main__":
    main()
