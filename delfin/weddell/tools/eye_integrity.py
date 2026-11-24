"""BOND-GRAPH INTEGRITY vs the SMILES graph (user 2026-07-16, precise): "for every SMILES bond,
is it realised or TORN?  Diagnose destruction via the GRAPH (A should be bonded to B, but B is
elsewhere in space), NOT via raw-distance clashes ... report WHICH bonds are torn."

Two roles in ONE module:
  * LIBRARY (import-safe): smiles_bond_graph(smi) + torn_ligand_bonds(frames, smi) — the per-bond
    ligand-scoped torn/collapsed diagnosis the GATE consumes.  COMPREHENSIVE: every heavy-heavy
    SMILES ligand bond (flying methyls, torn backbone/rings) AND every flying H (an H detached from
    its heavy parent).  LIGAND-scoped: metal-donor bonds are the coordination sphere (the decoord /
    completeness axes own them), excluded here.  Severity ranks a fully-TORN bond (the ROOT — e.g. a
    C-CH3 that flew off) ABOVE the small angle/hybridisation symptoms it causes, so the eye always
    surfaces the strongest defect first.
  * CLI (unchanged): <off_pool> <on_pool> <out_dir> <label> -> the 2-frame before/after integrity
    viewer.  The SMILES of each system come from the pool file configured through
    ``WEDDELL_SMILES_POOL`` (see delfin.weddell._config).  Guarded under __main__ so importing the
    library has NO side effects.
"""
import math
import os
import numpy as np

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:
    Chem = None

# self-contained (no fragile cross-import at library import time)
_COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07,
        "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Sn": 1.39, "Sb": 1.39,
        "Te": 1.38, "I": 1.39, "Ge": 1.20, "Ga": 1.22, "Al": 1.21, "Ti": 1.60, "Zr": 1.75}
_METALS = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Pb "
    "Sn Sb Bi Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu U Th Al Ga In Tl Mg Ca Sr Ba Li Na K".split())
_BROKEN_FAC = 1.35      # d > this * (covalent-radius sum) -> the bond is TORN (not realised)
_COLLAPSE_FAC = 0.72    # d < this * sum -> the bond COLLAPSED (crushed sub-covalent)
_FLYING_H_FAC = 1.35    # an H whose nearest NON-metal heavy atom is beyond this * sum has flown off its parent
_HYDRIDE_FAC = 1.30     # an H within this * (covM+covH) of a metal is a plausible hydride/agostic -> skip (metal sphere)


def smiles_bond_graph(smi):
    """(heavy_syms, bonds) for the SMILES.  heavy_syms[k] = element of the k-th RDKit heavy atom;
    bonds = [(i, j, is_metal_bond)] over the heavy-atom SMILES graph (i,j are RDKit heavy indices).
    is_metal_bond = EITHER endpoint is a metal (the coordination sphere -> excluded from the LIGAND
    torn axis).  License-clean: the SMILES is the input."""
    if Chem is None:
        return None, None
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None, None
    hs = [a.GetSymbol() for a in m.GetAtoms()]
    metal = {i for i, s in enumerate(hs) if s in _METALS}
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
              (b.GetBeginAtomIdx() in metal or b.GetEndAtomIdx() in metal)) for b in m.GetBonds()]
    return hs, bonds


def _torn_one_frame(syms, P, hs, bonds):
    """Per-frame ligand bond-graph integrity.  Returns {n_torn, max_sev, bonds:[...]} or None when
    the frame's heavy-atom element sequence does not match the SMILES (not a DELFIN identity build)."""
    heavy_idx = [i for i in range(len(syms)) if syms[i] != "H"]
    if [syms[i] for i in heavy_idx] != hs:
        return None                                       # identity map invalid -> cannot ground the graph
    P = np.asarray(P, float)
    hpos = [P[i] for i in heavy_idx]                      # RDKit heavy atom k -> position
    out = []
    for (i, j, ism) in bonds:
        if ism:
            continue                                      # metal-donor bond = coordination sphere (excluded)
        d = float(np.linalg.norm(hpos[i] - hpos[j]))
        cov = _COV.get(hs[i], 0.9) + _COV.get(hs[j], 0.9)
        if d > _BROKEN_FAC * cov:
            out.append({"bond": f"{hs[i]}{heavy_idx[i]}-{hs[j]}{heavy_idx[j]}", "kind": "torn",
                        "d": round(d, 2), "ideal": round(cov, 2),
                        "severity": round(min(8.0, (d / cov - 1.0) * 12.0), 1)})
        elif d < _COLLAPSE_FAC * cov:
            out.append({"bond": f"{hs[i]}{heavy_idx[i]}-{hs[j]}{heavy_idx[j]}", "kind": "collapsed",
                        "d": round(d, 2), "ideal": round(cov, 2),
                        "severity": round(min(8.0, (1.0 - d / cov) * 12.0), 1)})
    # FLYING H (the coordinator's flying-H case): an H detached from its heavy parent.  Geometric
    # (no per-H SMILES mapping needed): every H in an organic build IS bonded to a heavy atom per the
    # SMILES; an H whose NEAREST heavy atom is beyond covalent range has flown off = a torn X-H.
    for h in range(len(syms)):
        if syms[h] != "H":
            continue
        nm_d = nm_k = None                                # nearest NON-metal heavy (the ligand parent)
        hydride = False                                   # sits at a plausible metal-H distance -> metal sphere
        for k in heavy_idx:
            d = float(np.linalg.norm(P[h] - P[k]))
            if syms[k] in _METALS:
                if d < _HYDRIDE_FAC * (_COV.get(syms[k], 0.9) + _COV["H"]):
                    hydride = True
                continue
            if nm_d is None or d < nm_d:
                nm_d, nm_k = d, k
        if hydride or nm_k is None:
            continue                                      # LIGAND-scoped: hydride/agostic H is the metal's, not a torn ligand X-H
        cov = _COV.get(syms[nm_k], 0.9) + _COV["H"]
        if nm_d > _FLYING_H_FAC * cov:
            out.append({"bond": f"H{h}..{syms[nm_k]}{nm_k}", "kind": "flying_h",
                        "d": round(nm_d, 2), "ideal": round(cov, 2),
                        "severity": round(min(8.0, (nm_d / cov - 1.0) * 12.0), 1)})
    out.sort(key=lambda b: -b["severity"])
    return {"n_torn": len(out), "max_sev": (out[0]["severity"] if out else 0.0), "bonds": out}


def torn_ligand_bonds(frames, smi):
    """MANIFOLD bond-graph integrity, LIGAND-scoped.  frames = list of (syms, P) (heavy + H).  Reports
    the WORST frame (most torn bonds, then highest severity) so a defect on ANY frame is surfaced (not
    just the luckiest), and best-of realized (some frame has 0 torn = the manifold CAN realise the
    graph).  None when no frame maps to the SMILES.  XRD-silent by construction on a clean build."""
    hs, bonds = smiles_bond_graph(smi)
    if hs is None:
        return None
    per = [r for r in (_torn_one_frame(s, P, hs, bonds) for s, P in frames) if r is not None]
    if not per:
        return None
    worst = max(per, key=lambda r: (r["n_torn"], r["max_sev"]))
    # 24.09.2026: the WORST frame is chosen by COUNT, and the gate compares ITS severity.  Healing the
    # 2-finding frame then exposes a 1-finding frame with a higher severity (one metal complex: a flying
    # H at 4.3 healed -> another flying H at 6.8 surfaces, present in BOTH arms) and reads as
    # torn_ligand_regressed -- a healing as a regression (the recurring pattern: every extremum over
    # frames must run over ALL findings).  Under
    # DELFIN_EYE_TORN_SEV_GLOBAL=1 the reported severity is the maximum over ALL frames' findings: it
    # cannot rise when a frame is healed, only when some frame gets worse.  Default 0 = byte-identical.
    if os.environ.get("DELFIN_EYE_TORN_SEV_GLOBAL", "0") == "1":
        _sev_global = max(r["max_sev"] for r in per)
    else:
        _sev_global = worst["max_sev"]
    return {
        "n_frames_scored": len(per),
        "worst_n_torn": worst["n_torn"],
        "worst_max_sev": _sev_global,
        "worst_bonds": worst["bonds"][:16],               # WHICH bonds are torn (the diagnosis)
        "n_frames_torn": sum(1 for r in per if r["n_torn"] > 0),
        "torn_realized": min(r["n_torn"] for r in per) == 0,   # best-of: does ANY frame realise the whole graph?
    }


# ============================== CLI (guarded — no import side effects) =========================
def _cli_main():
    import os, sys, glob
    from pathlib import Path
    from delfin.weddell import _config
    from delfin.weddell.detectors import find_inter_ligand_clash as F
    OFF, ON, OUT, LBL = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    os.makedirs(OUT, exist_ok=True)
    COV = F._COV_RADII
    pool = _config.smiles_pool()
    if not pool:
        sys.exit("eye_integrity: no SMILES pool configured (set WEDDELL_SMILES_POOL to an "
                 "<id>|<SMILES> file)")
    smi = {l.split("|")[0]: l.rstrip().split("|", 1)[1]
           for l in open(pool) if "|" in l}

    def smiles_bonds(rid):
        m = Chem.MolFromSmiles(smi[rid], sanitize=False)
        if m is None:
            return None, None
        hs = [a.GetSymbol() for a in m.GetAtoms()]
        metal = {i for i, s in enumerate(hs) if F._SYMBOL_TO_Z.get(s, 0) in F._METAL_Z}
        sb = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
               (b.GetBeginAtomIdx() in metal or b.GetEndAtomIdx() in metal)) for b in m.GetBonds()]
        return hs, sb

    def best_frame(rid, xyzpath):
        hs, sb = smiles_bonds(rid)
        if hs is None or not Path(xyzpath).exists():
            return None
        best = None
        for h, atoms in F.parse_multiframe_xyz(Path(xyzpath)):
            heavy = [a for a in atoms if a[0] != "H"]
            xs = [a[0] for a in heavy]; P = np.array([[a[1], a[2], a[3]] for a in heavy])
            if xs != hs:
                continue
            dec = bro = col = 0
            for i, j, ism in sb:
                d = float(np.linalg.norm(P[i] - P[j])); cs = COV.get(xs[i], .9) + COV.get(xs[j], .9)
                if ism:
                    if d > 1.5 * cs:
                        dec += 1
                else:
                    if d > 1.45 * cs:
                        bro += 1
                    elif d < 0.72 * cs:
                        col += 1
            key = (dec + col, bro)
            if best is None or key < best[0]:
                best = (key, atoms, dec, bro, col)
        return best

    def block(atoms, hdr):
        return f"{len(atoms)}\n{hdr}\n" + "\n".join(
            f"{a[0]} {a[1]:.6f} {a[2]:.6f} {a[3]:.6f}" for a in atoms) + "\n"

    idx = ["refcode\toff_decoord\toff_broken\toff_collapsed\ton_decoord\ton_broken\ton_collapsed"]
    n = 0
    for fp in sorted(glob.glob(f"{OFF}/*.xyz")):
        rid = Path(fp).name[:-4]; onp = f"{ON}/{rid}.xyz"
        bo = best_frame(rid, fp); bn = best_frame(rid, onp)
        if bo is None or bn is None:
            continue
        with open(f"{OUT}/{rid}.xyz", "w") as fh:
            fh.write(block(bo[1], f"{rid} BEFORE ({LBL} off) decoord={bo[2]} broken={bo[3]} collapsed={bo[4]}"))
            fh.write(block(bn[1], f"{rid} AFTER ({LBL} on) decoord={bn[2]} broken={bn[3]} collapsed={bn[4]}"))
        idx.append(f"{rid}\t{bo[2]}\t{bo[3]}\t{bo[4]}\t{bn[2]}\t{bn[3]}\t{bn[4]}")
        n += 1
    open(f"{OUT}/INDEX.tsv", "w").write("\n".join(idx) + "\n")
    print(f"wrote {n} integrity before/after files to {OUT}")
    print("\n".join(idx))


if __name__ == "__main__":
    _cli_main()
