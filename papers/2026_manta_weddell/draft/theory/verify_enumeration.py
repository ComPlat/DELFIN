#!/usr/bin/env python3
"""verify_enumeration.py -- reproducible checks behind theory_enumeration.tex.

Runs against a checkout of DELFIN origin/main put on PYTHONPATH (the tree that
`git archive origin/main delfin` produces).  Subcommands:

  groups    every registered rotation group: order, closure, realised as a PROPER
            rotation of the assembler's own reference vertices (polyhedra.ref_vectors),
            and compared with the full proper symmetry group of that vertex set
            obtained by brute force over all n! vertex permutations.
  counts    Burnside count (count_isomers) vs enumerator (enumerate_isomers) vs an
            independent brute-force orbit count, for the textbook donor multisets.
  chelate   enumerate_chelate_configs vs an independent brute-force orbit count
            for chelate cases (bidentate on cis edges, proper rotations only).
  cisedges  cis-edge / meridional-triple / equatorial-square sets per geometry.
  e2e SMILES OUTDIR   run the shipped CLI (champion construction) on one SMILES.
  analyse OUTDIR      independent per-frame coordination-isomer fingerprint of an
            e2e output: donors = CN nearest heavy atoms to the metal, mapped onto the
            best-fitting ideal polyhedron by a determinant-corrected (no reflection)
            Kabsch over all vertex permutations, canonicalised over the proper group.

No construction logic is re-implemented here; the enumerator and the CLI are the
shipped code.  Only the brute-force references and the frame fingerprint are
independent re-implementations, written to be checked against the shipped code.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

GEOM_SHAPE = {
    "linear": "L-2 linear",
    "trigonal_planar": "SP-3 trigonal planar",
    "tshape": "T-3 T-shape",
    "trigonal_pyramidal": "TPY-3 trigonal pyramidal",
    "tetrahedron": "T-4 tetrahedron",
    "square_planar": "SP-4 square planar",
    "trigonal_bipyramid": "TBP-5 trigonal bipyramid",
    "square_pyramid": "SPY-5 square pyramid",
    "octahedron": "OC-6 octahedron",
    "trigonal_prism": "TPR-6 trigonal prism",
    "pentagonal_bipyramid": "PB-7 pentagonal bipyramid",
    "square_antiprism": "SQAP-8 square antiprism",
    "tricapped_trigonal_prism": "TTP-9 tricapped trigonal prism",
}


def _kabsch_proper(A, B):
    """Rotation R (det +1) minimising |R A_i - B_i|; returns (R, rmsd)."""
    H = A.T @ B
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    diff = (A @ R.T) - B
    return R, float(np.sqrt((diff ** 2).sum(axis=1).mean()))


def _proper_perm_ok(V, g, tol=1e-6):
    """Is vertex permutation g (i -> g[i]) realised by a proper rotation of V?"""
    n = len(V)
    B = np.array([V[g[i]] for i in range(n)])
    if n == 2:
        # two antipodal points: any perm is a proper rotation (C2 perpendicular)
        return True
    _R, r = _kabsch_proper(np.asarray(V), B)
    return r < tol


def cmd_groups():
    from delfin.manta import polya_isomer_count as PIC
    from delfin.manta import polyhedra as PLY
    rows = []
    for key, (group, n) in PIC._GROUPS.items():
        V = PLY.ref_vectors(GEOM_SHAPE[key])
        gs = set(group)
        closed = all(tuple(a[b[i]] for i in range(n)) in gs for a in gs for b in gs)
        all_proper = all(_proper_perm_ok(V, g) for g in group)
        # brute force: full proper symmetry group of the assembler's vertex set
        full = [p for p in itertools.permutations(range(n)) if _proper_perm_ok(V, p, 1e-4)]
        rows.append({"geometry": key, "shape": GEOM_SHAPE[key], "n": n, "order": len(group),
                     "closed": closed, "every_g_is_proper_rotation_of_ref_vertices": all_proper,
                     "brute_force_proper_order": len(full),
                     "equal_to_brute_force": set(full) == gs})
    for r in rows:
        print(json.dumps(r))
    return rows


def _brute_orbits(n, group, assignments, key):
    """Number of orbits of a finite set of assignments under group (independent)."""
    seen = set()
    count = 0
    for a in assignments:
        k = key(a)
        if k in seen:
            continue
        count += 1
        for g in group:
            seen.add(key(tuple(a[g[i]] for i in range(n))))
    return count


CASES_MONO = [
    ("octahedron", {"A": 6}),
    ("octahedron", {"A": 5, "B": 1}),
    ("octahedron", {"A": 4, "B": 2}),
    ("octahedron", {"A": 3, "B": 3}),
    ("octahedron", {"A": 4, "B": 1, "C": 1}),
    ("octahedron", {"A": 3, "B": 2, "C": 1}),
    ("octahedron", {"A": 2, "B": 2, "C": 2}),
    ("octahedron", {"A": 2, "B": 2, "C": 1, "D": 1}),
    ("octahedron", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1, "F": 1}),
    ("trigonal_prism", {"A": 4, "B": 2}),
    ("trigonal_prism", {"A": 3, "B": 3}),
    ("trigonal_prism", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1, "F": 1}),
    ("square_planar", {"A": 2, "B": 2}),
    ("square_planar", {"A": 1, "B": 1, "C": 1, "D": 1}),
    ("tetrahedron", {"A": 2, "B": 2}),
    ("tetrahedron", {"A": 1, "B": 1, "C": 1, "D": 1}),
    ("trigonal_bipyramid", {"A": 3, "B": 2}),
    ("trigonal_bipyramid", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1}),
    ("square_pyramid", {"A": 3, "B": 2}),
    ("square_pyramid", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1}),
    ("pentagonal_bipyramid", {"A": 5, "B": 2}),
    ("square_antiprism", {"A": 4, "B": 4}),
    ("tricapped_trigonal_prism", {"A": 6, "B": 3}),
]


def _cycle_type(g):
    n = len(g)
    seen = [False] * n
    cyc = []
    for i in range(n):
        if seen[i]:
            continue
        j, L = i, 0
        while not seen[j]:
            seen[j] = True
            j = g[j]
            L += 1
        cyc.append(L)
    return tuple(sorted(cyc, reverse=True))


def cmd_counts():
    from delfin.manta import polya_isomer_count as PIC
    out = []
    for geom, spec in CASES_MONO:
        group, n = PIC._GROUPS[geom]
        labels = []
        for k, c in spec.items():
            labels += [k] * c
        b = PIC.count_isomers(geom, spec)
        e = PIC.enumerate_isomers(geom, spec)
        reps_are_lexmin = all(
            rep == min(tuple(rep[g[i]] for i in range(n)) for g in group) for rep in e)
        brute = _brute_orbits(n, group, sorted(set(itertools.permutations(labels))), lambda a: a)
        # chiral pairs: orbits that are not closed under a reflection of the ref vertices
        out.append({"geometry": geom, "spec": spec, "burnside": b, "enumerated": len(e),
                    "brute_force": brute, "reps_lexmin": reps_are_lexmin,
                    "cycle_types": {str(k): v for k, v in Counter(_cycle_type(g) for g in group).items()}})
    for r in out:
        print(json.dumps(r))
    return out


def _chelate_brute(geom, specs):
    """Independent orbit count for bidentate(+mono) specs, proper rotations only.
    Assignment = for each ligand instance the vertex tuple it occupies; a bidentate
    occupies a cis edge (angle < 100 deg on the assembler's reference vertices);
    symmetric bidentates are unordered, asymmetric ones ordered (arm0, arm1).
    Identical ligand instances are interchangeable (multiset of (type, vertices))."""
    from delfin.manta import polya_isomer_count as PIC
    from delfin.manta import polyhedra as PLY
    group, n = PIC._GROUPS[geom]
    V = PLY.ref_vectors(GEOM_SHAPE[geom])
    cos_max = math.cos(math.radians(100.0))
    cis = [(i, j) for i in range(n) for j in range(n) if i != j and float(V[i] @ V[j]) > cos_max]

    def key(state):
        items = []
        for spec, verts in state:
            if spec["denticity"] == 2 and not spec.get("asym"):
                verts = tuple(sorted(verts))
            items.append((spec["type"] + ("*" if spec.get("asym") else ""), verts))
        return tuple(sorted(items))

    states = []

    def rec(k, used, cur):
        if k == len(specs):
            states.append(list(cur))
            return
        s = specs[k]
        if s["denticity"] == 1:
            for v in range(n):
                if v not in used:
                    rec(k + 1, used | {v}, cur + [(s, (v,))])
        else:
            for (i, j) in cis:
                if i in used or j in used:
                    continue
                rec(k + 1, used | {i, j}, cur + [(s, (i, j))])

    rec(0, frozenset(), [])
    seen, count = set(), 0
    for st in states:
        k0 = key(st)
        if k0 in seen:
            continue
        count += 1
        for g in group:
            seen.add(key([(s, tuple(g[v] for v in vs)) for s, vs in st]))
    return count


CASES_CHEL = [
    ("M(AA)3", "octahedron", [{"type": "ox", "denticity": 2}] * 3),
    ("M(AA)2B2", "octahedron", [{"type": "ox", "denticity": 2}] * 2 + [{"type": "Cl", "denticity": 1}] * 2),
    ("M(AA)B4", "octahedron", [{"type": "ox", "denticity": 2}] + [{"type": "Cl", "denticity": 1}] * 4),
    ("M(AA)2BC", "octahedron", [{"type": "ox", "denticity": 2}] * 2
     + [{"type": "Cl", "denticity": 1}, {"type": "Br", "denticity": 1}]),
    ("M(AB)3", "octahedron", [{"type": "gly", "denticity": 2, "asym": True}] * 3),
    ("M(AB)2C2", "octahedron", [{"type": "gly", "denticity": 2, "asym": True}] * 2
     + [{"type": "Cl", "denticity": 1}] * 2),
    ("M(AA)2 sq-pl", "square_planar", [{"type": "ox", "denticity": 2}] * 2),
    ("M(AB)2 sq-pl", "square_planar", [{"type": "gly", "denticity": 2, "asym": True}] * 2),
    ("M(AA)B2 sq-pl", "square_planar", [{"type": "ox", "denticity": 2}] + [{"type": "Cl", "denticity": 1}] * 2),
    ("M(AA)2 tet", "tetrahedron", [{"type": "ox", "denticity": 2}] * 2),
    ("M(AA)B3 TBP", "trigonal_bipyramid", [{"type": "ox", "denticity": 2}] + [{"type": "Cl", "denticity": 1}] * 3),
    ("M(AA)B3 SPY", "square_pyramid", [{"type": "ox", "denticity": 2}] + [{"type": "Cl", "denticity": 1}] * 3),
]


def cmd_chelate():
    from delfin.manta import polya_isomer_count as PIC
    out = []
    for name, geom, specs in CASES_CHEL:
        specs = [dict(s) for s in specs]
        try:
            cfg = PIC.enumerate_chelate_configs(geom, specs)
            ncfg = len(cfg)
        except Exception as exc:          # noqa: BLE001
            ncfg = "EXC %s" % type(exc).__name__
        out.append({"case": name, "geometry": geom, "enumerate_chelate_configs": ncfg,
                    "brute_force_orbits": _chelate_brute(geom, specs)})
    # kappa>=3 in the shipped champion: rigid_planar is False (PLANAR_MER off), so a
    # tridentate falls to the generic branch (vertex subset, identity arm order).
    for name, specs in (("M(dien)2 [kappa3 sym, vertex-set only]",
                         [{"type": "dien", "denticity": 3}] * 2),
                        ("M(kappa3-NNO)2 [asym, identity arm order]",
                         [{"type": "nno", "denticity": 3, "asym": True}] * 2),
                        ("M(kappa3)B3", [{"type": "dien", "denticity": 3}]
                         + [{"type": "Cl", "denticity": 1}] * 3)):
        try:
            n = len(PIC.enumerate_chelate_configs("octahedron", [dict(s) for s in specs]))
        except Exception as exc:          # noqa: BLE001
            n = "EXC %s" % type(exc).__name__
        out.append({"case": name, "geometry": "octahedron", "enumerate_chelate_configs": n})
    try:
        out.append({"case": "count_chelate_isomers(octahedron,2) [en2X2]",
                    "value": PIC.count_chelate_isomers("octahedron", 2)})
        out.append({"case": "count_chelate_isomers(octahedron,3) [en3]",
                    "value": PIC.count_chelate_isomers("octahedron", 3)})
    except Exception as exc:              # noqa: BLE001
        out.append({"case": "count_chelate_isomers", "error": str(exc)})
    for r in out:
        print(json.dumps(r))
    return out


def cmd_cisedges():
    from delfin.manta import polya_isomer_count as PIC
    for key, (group, n) in PIC._GROUPS.items():
        try:
            ce = PIC._chelate_cis_edges(key, n)
        except Exception as exc:          # noqa: BLE001
            ce = "EXC %s" % type(exc).__name__
        mer = PIC._meridional_triples(key, n)
        sq = PIC._equatorial_squares(key, n)
        print(json.dumps({"geometry": key, "shape_mapped": PIC._geom_shape(key),
                          "n_cis_edges": (len(ce) if isinstance(ce, list) else ce),
                          "n_mer_triples": len(mer), "n_eq_squares": len(sq)}))


def cmd_e2e(smiles, outdir):
    from delfin import cli_manta
    rc = cli_manta.main([smiles, "-o", outdir, "-q"])
    print(json.dumps({"smiles": smiles, "rc": rc, "outdir": outdir}))


# ---------------------------------------------------------------- frame analysis
_COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05,
        "Cl": 1.02, "Br": 1.20, "I": 1.39}
_METALS = {"Co", "Pt", "Zn", "Ni", "Pd", "Fe", "Cr", "Mo", "W", "Ru", "Rh", "Ir", "Cu", "Mn", "Ti"}


def _read_xyz(p):
    L = p.read_text().splitlines()
    n = int(L[0].split()[0])
    syms, P = [], []
    for ln in L[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        P.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.array(P), L[1]


def _frame_fp(syms, P, cn):
    from delfin.manta import polya_isomer_count as PIC
    from delfin.manta import polyhedra as PLY
    mi = next(i for i, s in enumerate(syms) if s in _METALS)
    heavy = [i for i, s in enumerate(syms) if i != mi and s != "H"]
    heavy.sort(key=lambda i: float(np.linalg.norm(P[i] - P[mi])))
    donors = heavy[:cn]
    # ligand connectivity (non-metal covalent bonds) -> chelate partners
    nm = [i for i in range(len(syms)) if i != mi]
    adj = defaultdict(set)
    for a in nm:
        for b in nm:
            if a < b:
                d = float(np.linalg.norm(P[a] - P[b]))
                if d < 1.25 * (_COV.get(syms[a], 0.8) + _COV.get(syms[b], 0.8)):
                    adj[a].add(b)
                    adj[b].add(a)
    comp = {}
    cid = 0
    for s in nm:
        if s in comp:
            continue
        stack = [s]
        comp[s] = cid
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in comp:
                    comp[y] = cid
                    stack.append(y)
        cid += 1
    U = np.array([(P[d] - P[mi]) / np.linalg.norm(P[d] - P[mi]) for d in donors])
    best = None
    for key, (group, n) in PIC._GROUPS.items():
        if n != cn:
            continue
        V = PLY.ref_vectors(GEOM_SHAPE[key])
        for perm in itertools.permutations(range(cn)):       # donor k -> vertex perm[k]
            B = np.array([V[perm[k]] for k in range(cn)])
            _R, r = _kabsch_proper(U, B)
            if best is None or r < best[0]:
                best = (r, key, perm)
    r, key, perm = best
    group, n = PIC._GROUPS[key]
    elem = [None] * n
    partner = [None] * n
    for k, d in enumerate(donors):
        elem[perm[k]] = syms[d]
    by_comp = defaultdict(list)
    for k, d in enumerate(donors):
        by_comp[comp[d]].append(perm[k])
    edges = [tuple(sorted(vs)) for vs in by_comp.values() if len(vs) == 2]
    kbest = None
    for g in group:
        lab = tuple(e for _, e in sorted((g[v], elem[v]) for v in range(n)))
        ge = tuple(sorted(tuple(sorted((g[a], g[b]))) for a, b in edges))
        k = (lab, ge)
        if kbest is None or k < kbest:
            kbest = k
    return key, kbest, r


def cmd_analyse(outdir, cn):
    od = Path(outdir)
    man = json.loads((od / "manifest.json").read_text())
    per_poly = defaultdict(set)
    label_iso = defaultdict(set)
    rows = []
    for it in man["isomers"]:
        syms, P, comment = _read_xyz(od / it["file"])
        key, fp, r = _frame_fp(syms, P, cn)
        per_poly[key].add(fp)
        lab = it["label"] or ""
        m = re.search(r"(OC-6|SP-4|T-4|TBP-5|SPY-5|TPR-6)(-chelate)?-(\d+)", lab)
        if m:
            label_iso[m.group(1)].add(int(m.group(3)))
        rows.append((lab, key, round(r, 3)))
    prim = defaultdict(set)
    prim_mirror_images = {}
    for it in man["isomers"]:
        lab = it["label"] or ""
        if re.search(r"(-conf\d+|-reembed\d+|_mirror|-pucker|-beta|-lp|_stereo|-oc6)", lab):
            continue
        syms, P, _c = _read_xyz(od / it["file"])
        key, fp, r = _frame_fp(syms, P, cn)
        prim[key].add(fp)
        Pm = P * np.array([1.0, 1.0, -1.0])
        mkey, mfp, _mr = _frame_fp(syms, Pm, cn)
        prim_mirror_images.setdefault(key, set()).add((lab, fp == mfp, mfp in prim.get(mkey, set())))
    summary_prim = {k: len(v) for k, v in prim.items()}
    summary = {"outdir": outdir, "n_frames": len(rows),
               "primary_frames_distinct_fingerprints": summary_prim,
               "primary_achiral_or_mirror_seen_so_far": {k: sorted(v) for k, v in prim_mirror_images.items()},
               "per_frame": [(l, k, r) for l, k, r in rows],
               "distinct_isomer_fingerprints_by_polyhedron": {k: len(v) for k, v in per_poly.items()},
               "distinct_label_indices_by_polyhedron": {k: len(v) for k, v in label_iso.items()},
               "max_fit_rmsd": max(r for _l, _k, r in rows) if rows else None,
               "labels": [l for l, _k, _r in rows]}
    print(json.dumps(summary))
    return summary


def cmd_fffree(smiles, trace_path):
    """FF-free path only (champion env, deterministic), with the shipped decline trace."""
    from delfin import cli_manta
    cli_manta._apply_construction_env("champion")
    os.environ["DELFIN_DETERMINISTIC"] = "1"
    os.environ["DELFIN_FFFREE_DETERMINISTIC_ENUM"] = "1"
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = trace_path
    from delfin.manta import decompose as DEC
    from delfin.manta import converter_backend as CB
    d = DEC.decompose(smiles)
    info = None
    if d is not None:
        info = {"metal": d["metal"], "cn": d["cn"], "geometry": d["geometry"],
                "has_chelate": d["has_chelate"],
                "ligands": [{"denticity": lg["denticity"], "donor_elems": lg.get("donor_elems"),
                             "rigid_planar": lg.get("rigid_planar")} for lg in d["ligands"]]}
    res = CB._fffree_isomers(smiles, max_isomers=100000)
    trace = Path(trace_path).read_text().splitlines() if Path(trace_path).exists() else []
    print(json.dumps({"smiles": smiles, "decompose": info,
                      "n_frames": (len(res) if res else 0),
                      "labels": ([l for _x, l in res] if res else None),
                      "trace": trace}))


def cmd_pucker(smiles):
    """Instrument the shipped ring-pucker generator on the FF-free chelate path:
    record, per call, the rings found, the puckerable ones, the per-ring state counts
    and the combination counts (via generate()'s own _zaehler counters)."""
    from delfin import cli_manta
    cli_manta._apply_construction_env("champion")
    os.environ["DELFIN_DETERMINISTIC"] = "1"
    os.environ["DELFIN_FFFREE_DETERMINISTIC_ENUM"] = "1"
    from delfin.manta import _ring_pucker as RP
    from delfin.manta import converter_backend as CB
    orig = RP.generate
    calls = []

    def wrapped(mol_with_conf, frozen=None, budget=64, tfd_thr=0.05, angle_skip=None, _zaehler=None):
        z = RP._neuer_zaehler()
        ri = mol_with_conf.GetRingInfo()
        rings = [list(r) for r in ri.AtomRings()]
        puck = [len(r) for r in rings if RP._is_puckerable(mol_with_conf, set(r))]
        diag = []
        try:
            from rdkit import Chem as _C
            from rdkit.Chem import AllChem as _AC
            ff0 = _AC.UFFGetMoleculeForceField(mol_with_conf)
            diag.append({"uff_ff_built": ff0 is not None})
            for r in rings:
                if not RP._is_puckerable(mol_with_conf, set(r)):
                    continue
                ring = RP._ring_order(mol_with_conf, set(r))
                n = len(ring)
                relax_ok, tfds = 0, []
                for (qs, th, ph) in RP._pucker_candidates(n):
                    m2 = _C.Mol(mol_with_conf)
                    RP._set_pucker(m2.GetConformer(), ring, qs * RP._amp(n), th, ph, frozen or set())
                    ok = RP._relax_hold_pucker(m2, ring, frozen or set())
                    relax_ok += int(ok)
                    if ok:
                        acc = _C.Mol(mol_with_conf)
                        cid = RP._add_conf(acc, m2)
                        tfds.append(round(RP._tfd(acc, acc.GetConformers()[0].GetId(), cid), 4))
                diag.append({"ring": n, "n_cand": len(RP._pucker_candidates(n)),
                             "relax_ok": relax_ok, "tfd_vs_base": tfds[:12]})
                break
        except Exception as exc:          # noqa: BLE001
            diag.append({"diag_error": repr(exc)})
        out = orig(mol_with_conf, frozen=frozen, budget=budget, tfd_thr=tfd_thr,
                   angle_skip=angle_skip, _zaehler=z)
        calls.append({"ring_sizes": [len(r) for r in rings], "puckerable_sizes": puck,
                      "states_per_ring": z.get("zustaende_je_ring"),
                      "full_product_minus_base": z.get("aufzaehlung"), "built": z.get("gebaut"),
                      "symm_orbits": z.get("symm_bahnen"), "clash": z.get("kollision", 0),
                      "bad_angle": z.get("winkel", 0), "tfd_dup": z.get("tfd_doppelt", 0),
                      "returned": len(out), "budget": budget, "diag": diag})
        return out

    RP.generate = wrapped
    res = CB._fffree_isomers(smiles, max_isomers=100000)
    print(json.dumps({"smiles": smiles, "n_frames": len(res or []),
                      "pucker_labels": [l for _x, l in (res or []) if "pucker" in l],
                      "calls": calls}))


def cmd_dative():
    """Which end of an RDKit DATIVE bond carries the valence?  converter_backend.
    _config_template_mol adds AddBond(metal=0, donor, DATIVE); test that direction and
    the reverse on ammine, water, phosphine and chloride donors, then try UFF setup."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    out = []
    for name, smi in (("NH3", "N"), ("H2O", "O"), ("PMe3", "CP(C)C"), ("Cl-", "[Cl-]"),
                      ("pyridine", "c1ccncc1")):
        lig = Chem.AddHs(Chem.MolFromSmiles(smi))
        d = next(a.GetIdx() for a in lig.GetAtoms() if a.GetSymbol() in ("N", "O", "P", "Cl"))
        for direction in ("metal->donor (shipped)", "donor->metal"):
            m = Chem.RWMol()
            m.AddAtom(Chem.Atom("Co"))
            m.InsertMol(lig)
            if direction.startswith("metal"):
                m.AddBond(0, 1 + d, Chem.BondType.DATIVE)
            else:
                m.AddBond(1 + d, 0, Chem.BondType.DATIVE)
            mm = m.GetMol()
            err = Chem.SanitizeMol(mm, catchErrors=True)
            try:
                AllChem.EmbedMolecule(mm, randomSeed=1)
                AllChem.UFFGetMoleculeForceField(mm)
                uff = "ok"
            except Exception as exc:      # noqa: BLE001
                uff = type(exc).__name__
            out.append({"donor": name, "direction": direction, "sanitize_flag": str(err), "uff": uff})
    for r in out:
        print(json.dumps(r))


def main(argv):
    cmd = argv[1] if len(argv) > 1 else "all"
    if cmd == "dative":
        cmd_dative()
        return 0
    if cmd == "pucker":
        cmd_pucker(argv[2])
        return 0
    if cmd == "fffree":
        cmd_fffree(argv[2], argv[3])
        return 0
    if cmd == "groups":
        cmd_groups()
    elif cmd == "counts":
        cmd_counts()
    elif cmd == "chelate":
        cmd_chelate()
    elif cmd == "cisedges":
        cmd_cisedges()
    elif cmd == "e2e":
        cmd_e2e(argv[2], argv[3])
    elif cmd == "analyse":
        cmd_analyse(argv[2], int(argv[3]))
    else:
        cmd_groups(); cmd_counts(); cmd_chelate(); cmd_cisedges()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
