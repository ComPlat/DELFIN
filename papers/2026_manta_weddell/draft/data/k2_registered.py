#!/usr/bin/env python3
"""k2_registered.py -- the closeness endpoint K2 exactly as registered (pre-registration 28.10.2026, primary 1):
a system meets it when ONE frame is clean AND every crystal M-L distance on that frame is within 0.05 A AND every
donor-metal-donor angle on THE SAME frame is within 5 degrees of the crystal's angle for the same donor pair.

The fair comparison (fair_heldout.py) had only the M-L part per frame (probe ml_dev) and the judge's best-of angle
(coord_angle_best_maxdev, minimum over ALL frames, possibly another frame), hence the upper bound k2_005_ang_ub.
This script measures the angle on the candidate frames themselves, with the judge's own functions:

  donors           the atoms bonded to the metal in the SMILES graph that lie in the crystal's donor sphere (the
                   donors whose distances the distance part checks); version 2
  candidate frame  archive frame i (canonical order) that is clean (judge + probe, distinkt.dk_flags) and whose
                   largest |d M-L| against the crystal is <= 0.05 A (probe ml_dev) -- the frames behind k2_005;
  angle reference  WEDDELL's coordination-angle axis (weddell/detectors/find_coord_angle.py, final version):
                   crystal_coord_angle_reference anchored on frame 0 of the judge's package (as the judge does),
                   the judge's own SMILES (eye._smiles_for), crystal fragment and electronic whitelist;
  two readings     'judge'  = the frame's worst |delta| as the judge's axis measures it (check_coord_angles with
                              report 0: cis/trans swap pairs belong to the arrangement axis and are skipped there,
                              Jahn-Teller whitelisted pairs up to 30 deg are skipped, a frame without any compared
                              pair reads 0) -- the same quantity whose minimum over frames is coord_angle_best_maxdev;
                   'strict' = every donor pair of the crystal reference, measured on the frame through the same
                              atom map, nothing skipped; a pair that cannot be mapped fails the frame.
                   The registered endpoint is reported in the strict reading; the judge reading shows the size of
                   the difference.
Validation: on a fixed sample of systems with at most VALIDATE_MAX_FRAMES judge frames (md5 of the refcode, one in
ten) the minimum over ALL judge frames of the 'judge' reading must reproduce the row's coord_angle_best_maxdev
(rounded to 0.1 deg); the share reproduced is printed and stored.

Output (private, per refcode): {private}/fair_cache/k2_registered_<label>.json
  {"version", "label", "sys": {rid: {"cand": n candidate frames, "judge": 0/1, "strict": 0/1, "ang_none": bool,
   "val": [best_all_judge, row_best] or null, "is_cand": bool}}}
fair_heldout.py reads it (endpoints k2_005_reg, k2_005_reg_judge).  Aggregates only leave this file.

Run with the judge's environment (data/k2_registered.sh); nice 15, ionice idle, at most 48 workers.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import hashlib
import json
import os
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_inputs as PI  # noqa: E402

VERSION = 2
WEDDELL = _paper_path("MANTA2/weddell", workspace=True)
VALIDATE_MAX_FRAMES = 60
ML_T = 0.05
ANG_T = 5.0
SEVERE_KEYS = ("A_inter", "A_intrab", "B_intra", "C_hstr", "G_broken", "D_lost", "E_extraX")

_G = {}


def _k2reg_worker_setup(scripts):
    """worker: import the judge (eye.py sets its own paths and the delfin import) and its axis modules once."""
    sys.path.insert(0, scripts)
    sys.path.insert(0, WEDDELL)
    sys.path.insert(0, os.path.join(WEDDELL, "scorers"))
    sys.path.insert(0, os.path.join(WEDDELL, "detectors"))
    cwd = os.getcwd()
    os.chdir(WEDDELL)
    import eye as E
    os.chdir(cwd)
    import csd_rmsd_best_isomer as R
    import find_coord_angle as CA
    import find_electronic_geometry as EG
    import distinkt as DK
    from rdkit import Chem
    _G.update(E=E, R=R, CA=CA, EG=EG, DK=DK, Chem=Chem)


def _k2reg_nframes(path):
    n = 0
    with open(path) as fh:
        for ln in fh:
            s = ln.strip()
            if s.isdigit():
                n += 1
                fh.readline()
                for _ in range(int(s)):
                    fh.readline()
    return n


def _k2reg_pkg(pkgs, rid, nf_row):
    """the judge's package of this system: (ON, CCDC) whose frame count equals the row's n_frames."""
    for d in pkgs:
        on, cc = os.path.join(d, rid + "_ON.xyz"), os.path.join(d, rid + "_CCDC.xyz")
        if os.path.exists(on) and os.path.exists(cc) and _k2reg_nframes(on) == nf_row:
            return on, cc
    return None, None


def _k2reg_strict(syms, P, smi_mol, smi, ref):
    CA = _G["CA"]
    P = np.asarray(P, float)
    imap = CA._structure_mapping(list(syms), P, smi, smi_mol)
    if imap is None or not ref:
        return None
    worst = 0.0
    for (mr, l1, l2), ca in ref.items():
        if mr not in imap or l1 not in imap or l2 not in imap:
            return None
        ba = CA._angle(P[imap[l1]], P[imap[mr]], P[imap[l2]])
        if ba is None:
            return None
        worst = max(worst, abs(ba - ca))
    return worst


# Deterministic limit (27.11.2026): a count of enumerated automorphisms, no wall clock.  Until 27.11. the enumeration
# also stopped after 90 s, so under different server load the same system could be capped or not (independent check:
# 63 systems changed their capped / lenient fields between two readings, no endpoint flipped).  A count gives the
# same result on every run.
AUTO_MAX_ISO = 500000      # automorphisms enumerated per system at most (then 'auto_capped')


def _k2reg_graph_ref(smi, mol, cs, cP):
    """graph reading: crystal map by topology (find_arrangement.crystal_atom_mapping, graph isomorphism of the
    SMILES on the crystal), crystal donor sphere (same donor rule as the judge), reference angles per donor pair,
    and the distinct permutations of (metals + donors) induced by the automorphisms of the SMILES heavy-atom graph
    (symmetry-equivalent donors are interchangeable).  Returns (ref, perms, capped) or (None, None, False)."""
    CA = _G["CA"]
    import find_arrangement as AR
    import networkx as nx
    from networkx.algorithms import isomorphism
    cP = np.asarray(cP, float)
    cmap = AR.crystal_atom_mapping(smi, list(cs), cP)
    if not cmap:
        return None, None, False, None
    md = AR._coord_donors_from_crystal(AR._metal_rdkit_idxs(smi), cmap, list(cs), cP, None, smi=smi)
    ref = {}
    for mr, dons in (md or {}).items():
        if mr not in cmap:
            continue
        # the donors whose distances the closeness endpoint checks: atoms bonded to the metal in the SMILES graph
        # (the probe compares exactly these, per donor class); a crystal contact that the input does not bond
        # (e.g. a weakly bound solvent oxygen) enters neither part (version 2, 24.11.2026)
        dons = [d for d in dons if mol.GetBondBetweenAtoms(int(mr), int(d)) is not None]
        for x in range(len(dons)):
            for y in range(x + 1, len(dons)):
                l1, l2 = dons[x], dons[y]
                if l1 in cmap and l2 in cmap:
                    ca = CA._angle(cP[cmap[l1]], cP[cmap[mr]], cP[cmap[l2]])
                    if ca is not None:
                        ref[(mr, l1, l2)] = ca
    if not ref:
        return None, None, False, None
    key = sorted({i for k in ref for i in k})
    G = nx.Graph()
    for at in mol.GetAtoms():
        if at.GetSymbol() != "H":
            G.add_node(at.GetIdx(), el=at.GetSymbol())
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in G and j in G:
            G.add_edge(i, j)
    GM = isomorphism.GraphMatcher(G, G, node_match=lambda x, y: x["el"] == y["el"])
    perms, n, t0, capped = set(), 0, time.time(), False
    for iso in GM.isomorphisms_iter():
        perms.add(tuple(iso[k] for k in key))
        n += 1
        if n >= AUTO_MAX_ISO:
            capped = True
            break
    perms.add(tuple(key))
    lenient = None
    if capped:
        # enumeration capped: the permutations found are a subset (conservative); the lenient bound lets every
        # key atom take any position of its symmetry class (RDKit canonical ranks without tie breaking), which
        # includes permutations no automorphism realises -- the true value lies between the two
        import itertools
        from rdkit import Chem as _C
        rk = list(_C.CanonicalRankAtoms(mol, breakTies=False))
        cls = {}
        for k in key:
            cls.setdefault(rk[k], []).append(k)
        groups = list(cls.values())
        lenient = []
        for combo in itertools.product(*[itertools.permutations(g) for g in groups]):
            d = {}
            for g, p in zip(groups, combo):
                d.update(zip(g, p))
            lenient.append(d)
            if len(lenient) >= 50000:
                break
    return ref, [dict(zip(key, p)) for p in sorted(perms)], capped, lenient


def _k2reg_graph_dev(syms, P, mol, smi, ref, perms):
    """smallest (over the symmetry permutations) worst |build angle - crystal angle| over EVERY donor pair of the
    crystal sphere; a pair that cannot be placed on the frame fails the permutation.  None = not measurable."""
    CA = _G["CA"]
    P = np.asarray(P, float)
    imap = CA._structure_mapping(list(syms), P, smi, mol)
    if imap is None:
        return None
    best = None
    for s in perms:
        worst = 0.0
        for (mr, l1, l2), ca in ref.items():
            a, m_, b = s[l1], s[mr], s[l2]
            if a not in imap or m_ not in imap or b not in imap:
                worst = None
                break
            ba = CA._angle(P[imap[a]], P[imap[m_]], P[imap[b]])
            if ba is None:
                worst = None
                break
            worst = max(worst, abs(ba - ca))
            if best is not None and worst >= best:
                break
        if worst is not None and (best is None or worst < best):
            best = worst
            if best <= 1e-9:
                break
    return best


def k2reg_system(a):
    rid, row, prow, arch_p, pkgs, validate = a
    E, R, CA, EG, DK, Chem = (_G[k] for k in ("E", "R", "CA", "EG", "DK", "Chem"))
    out = {"cand": 0, "judge": 0, "strict": 0, "ang_none": False, "val": None, "err": None}
    try:
        nf_row = int(row["n_frames"])
        npr = len((prow or {}).get("frames") or [])
        eidx = None
        if npr != nf_row:
            fr = DK.dk_read_frames(arch_p)
            first, eidx = {}, []
            for _l, _e, _X, blk in fr:
                if blk not in first:
                    first[blk] = len(first)
                eidx.append(first[blk])
            nf = len(fr)
        else:
            nf = npr
        fl = DK.dk_flags(row, prow, nf, eidx)
        pf = {int(f["k"]): f for f in (prow or {}).get("frames") or [] if f.get("k") is not None}
        cand_arch = [i for i in range(nf) if fl[i][2] and pf.get(i) and pf[i].get("ml_dev")
                     and max(abs(x[0]) for x in pf[i]["ml_dev"]) <= ML_T]
        J = sorted({(i if eidx is None else eidx[i]) for i in cand_arch})
        out["cand"] = len(J)
        out["cj"] = J[:5]
        if not J and not validate:
            return rid, out
        on, cc = _k2reg_pkg(pkgs, rid, nf_row)
        if on is None:
            out["err"] = "no_pkg"
            return rid, out
        frames = list(R.parse_xyz_multiframe(on))
        csd_atoms = R.parse_xyz_single(__import__("pathlib").Path(cc))
        f0_heavy = R.heavy_only(frames[0][1])
        csd_heavy = R.heavy_only(R.extract_metal_fragment(csd_atoms, Counter(s for s, _ in f0_heavy)))
        smi = E._smiles_for(rid)
        if not csd_heavy or not smi:
            out["ang_none"] = True
            return rid, out
        cs, cP = [s for s, _ in csd_heavy], [p for _, p in csd_heavy]
        fr2 = [([s for s, _ in at], np.array([p for _, p in at])) for _lbl, at in frames]
        wl = None
        if os.environ.get("DELFIN_EYE_ELECTRONIC", "1") == "1":
            try:
                wl = EG.electronic_whitelist(fr2[0][0], fr2[0][1], smi, cs, cP)
            except Exception:
                wl = None
        try:
            _md, _cm, ref = CA.crystal_coord_angle_reference(smi, list(cs), np.asarray(cP, float),
                                                             list(fr2[0][0]), np.asarray(fr2[0][1], float))
        except Exception:
            ref = {}
        if not ref:
            out["ang_none"] = True
            if validate:
                out["val"] = [None, row.get("coord_angle_best_maxdev")]
        mol = Chem.MolFromSmiles(smi)
        gref, gperm, out["auto_capped"], glen = _k2reg_graph_ref(smi, mol, cs, cP) if J else (None, None, False, None)
        out["graph_none"] = bool(J) and gref is None
        out["graph"] = 0
        out["graph_best"] = None

        def judge_dev(j):
            an = CA.check_coord_angles(list(fr2[j][0]), np.asarray(fr2[j][1], float), smi, ref, whitelist=wl,
                                       report=0.0)
            if an is None:
                return None
            return max((abs(x["delta"]) for x in an), default=0.0)

        jd = {}
        for j in J:
            if j >= len(fr2):
                continue
            jd[j] = judge_dev(j) if ref else None
            if jd[j] is not None and jd[j] <= ANG_T:
                out["judge"] = 1
            if ref and out["strict"] == 0:
                sd = _k2reg_strict(fr2[j][0], fr2[j][1], mol, smi, ref)
                if sd is not None and sd <= ANG_T:
                    out["strict"] = 1
            if gref is not None and out["graph"] == 0:
                gd = _k2reg_graph_dev(fr2[j][0], fr2[j][1], mol, smi, gref, gperm)
                if gd is not None:
                    out["graph_best"] = gd if out["graph_best"] is None else min(out["graph_best"], gd)
                    if gd <= ANG_T:
                        out["graph"] = 1
            if glen and out.get("graph_len", 0) == 0 and out["graph"] == 0:
                gl = _k2reg_graph_dev(fr2[j][0], fr2[j][1], mol, smi, gref, glen)
                if gl is not None and gl <= ANG_T:
                    out["graph_len"] = 1
        if not glen:
            out["graph_len"] = out["graph"]
        elif out["graph"] == 1:
            out["graph_len"] = 1
        if validate and ref:
            vals = [jd[j] if j in jd else judge_dev(j) for j in range(len(fr2))]
            vals = [v for v in vals if v is not None]
            out["val"] = [round(min(vals), 1) if vals else None, row.get("coord_angle_best_maxdev")]
    except Exception as ex:                                   # recorded and counted, never silently met
        out["err"] = f"{type(ex).__name__}: {ex}"[:200]
    return rid, out


def _k2reg_in_validation(rid):
    return int(hashlib.md5(("k2reg-validate|" + rid).encode()).hexdigest(), 16) % 10 == 0


def k2reg_main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default=PI.DEFAULT_INPUTS)
    ap.add_argument("--tools", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--limit", type=int, default=0, help="first N candidate systems only (smoke test)")
    a = ap.parse_args()
    cfg = PI.load_paper_inputs(a.inputs)
    fc = cfg["stage1_fair"]
    roots = cfg["roots"]
    results, ext, scripts = roots["results"], fc["extern"], fc["scripts"]
    cache_dir = os.path.join(roots["private"], "fair_cache")
    tools = a.tools or list(fc["tools"])
    W = max(1, min(a.workers, 48))
    import fair_heldout as FH
    for t in tools:
        L = fc["tools"][t]["label"]
        rp, _rd = FH.rows_choice(results, L, bool(fc["tools"][t].get("provisional")), rows_dir=fc.get("rows_dir"))
        D = json.load(open(os.path.join(cache_dir, f"fair_digest_{L}.json")))["sys"]
        cand = sorted(r for r, rec in D.items() if rec.get("row") == "read"
                      and (rec.get("b") or {}).get("all") is not None and rec["b"]["all"] <= ML_T)
        valid = sorted(r for r, rec in D.items() if rec.get("row") == "read"
                       and (rec.get("ne") or 0) <= VALIDATE_MAX_FRAMES and _k2reg_in_validation(r))
        if a.limit:
            cand, valid = cand[:a.limit], valid[:max(1, a.limit // 4)]
        want = set(cand) | set(valid)
        t0 = time.time()
        print(f"[k2reg] {t}: {len(cand)} candidate systems (k2_005 met), {len(valid)} validation systems; rows "
              f"{os.path.basename(rp)}", flush=True)
        Rw = json.load(open(rp))
        Rw = list(Rw.values()) if isinstance(Rw, dict) else Rw
        rows = {r["refcode"]: {k: r.get(k) for k in ("n_frames", "n_hard_frames", "fv_frame_types",
                                                    "coord_angle_best_maxdev")}
                for r in Rw if isinstance(r, dict) and r.get("refcode") in want and r.get("n_frames") is not None}
        del Rw
        probe = {}
        rx = re.compile(r'\{"rid": ?"([^"]+)"')
        probe_p = FH.probe_path(ext, L)          # the re-run with the element-order fix when present
        for ln in open(probe_p):
            m = rx.match(ln)
            if m and m.group(1) in want:
                FH.probe_element_skips(ln, probe_p)
                p = json.loads(ln)
                probe[m.group(1)] = {"frames": [{k: f[k] for k in f if k in ("k", "skip", "ml_dev") + SEVERE_KEYS}
                                                for f in p.get("frames") or []]}
        if t == "manta":
            pkgs = [os.path.join(results, "eyepkg_RVF_canon_manta_freeze2"),
                    os.path.join(results, "eyepkg_RVF_canon_manta_freeze2_srv"),
                    os.path.join(results, "eyepkg_RVF_canon_manta_freeze2_all_nl6")]
        else:
            pkgs = [os.path.join(results, f"eyepkg_RVF_{L}"), os.path.join(results, f"eyepkg_RVF_{L}_nl6")]
        arch = os.path.join(results, f"archive_{L}")
        vset = set(valid)
        jobs = [(r, rows[r], probe.get(r), os.path.join(arch, r + ".xyz"), pkgs, r in vset)
                for r in sorted(want) if r in rows]
        jobs.sort(key=lambda j: -int(j[1]["n_frames"]))          # long systems first
        res = {}
        with Pool(W, initializer=_k2reg_worker_setup, initargs=(scripts,)) as pl:
            for i, (rid, o) in enumerate(pl.imap_unordered(k2reg_system, jobs, chunksize=1)):
                o["is_cand"] = rid in cand
                res[rid] = o
                if (i + 1) % 500 == 0:
                    print(f"[k2reg] {t}: {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)
        outp = os.path.join(cache_dir, f"k2_registered_{L}{'_smoke' if a.limit else ''}.json")
        json.dump({"version": VERSION, "label": L, "rows": os.path.basename(rp), "probe": os.path.basename(probe_p),
                   "ml_t": ML_T, "ang_t": ANG_T,
                   "n_cand": len(cand), "n_valid": len(valid), "sys": res}, open(outp, "w"))
        c = [o for o in res.values() if o["is_cand"]]
        v = [o["val"] for o in res.values() if o.get("val") and o["val"][1] is not None]
        ok = sum(1 for b, r in v if b is not None and abs(b - r) <= 0.051)
        err = Counter((o.get("err") or "")[:40] for o in res.values() if o.get("err"))
        print(f"[k2reg] {t}: done {len(res)} in {time.time() - t0:.0f} s; candidates {len(c)}: judge "
              f"{sum(o['judge'] for o in c)}, strict {sum(o['strict'] for o in c)}, graph "
              f"{sum(o.get('graph', 0) for o in c)} [lenient {sum(o.get('graph_len', 0) for o in c)}] (automorphisms capped "
              f"{sum(1 for o in c if o.get('auto_capped'))}, no graph reference "
              f"{sum(1 for o in c if o.get('graph_none'))}), no angle reference "
              f"{sum(1 for o in c if o['ang_none'])}; validation {ok}/{len(v)} reproduce coord_angle_best_maxdev; "
              f"errors {dict(err)}", flush=True)


if __name__ == "__main__":
    k2reg_main()
