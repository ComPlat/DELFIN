#!/usr/bin/env python3
"""all_findings_fig3a.py -- every WEDDELL finding (hard AND soft) on the frames of one Fig. 3a candidate folder
(made by extract3_fig3a.py), from a re-run of the battery (full_verdict.run_full), so the figure can mark each
defect completely: the atoms of the finding plus the atoms named in its 'where' / 'detail' text (an angle's
three atoms, a pair's two atoms).

Run under the complete freeze eye environment:
    bash -c 'env $(cat ~/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt) \
        ~/micromamba/bin/python -I all_findings_fig3a.py CAND_DIR'
Writes CAND_DIR/findings_all.json and prints a summary.  The folder holds no identifier.
(The single-frame xyz reader is a local copy under its own name; check_exists_first noted delfin/atom_mapping.py
and weddell/tools/crystal_floor_bonds.py, which this analysis script does not import.)
"""
import itertools
import json
import os
import re
import sys

import numpy as np

DET = os.path.expanduser("~/agent_workspace/MANTA2/weddell/detectors")
TOOLS = ("manta", "rxembed", "molassembler", "mecobi_norelax")
LAB = re.compile(r"\b([A-Z][a-z]?)(\d+)\b")


def _fig3a_one_frame(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    rows = L[2:2 + n]
    return [r.split()[0] for r in rows], np.array([[float(v) for v in r.split()[1:4]] for r in rows])


def named_atoms(el, texts):
    """atom indices named as <Element><index> in the finding's text, checked against the frame's elements"""
    out = set()
    for t in texts:
        for e, i in LAB.findall(str(t or "")):
            i = int(i)
            if i < len(el) and el[i] == e:
                out.add(i)
    return out


COVR = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
        "Cl": 1.02, "Se": 1.20, "Br": 1.20, "I": 1.39}
PYR_SUM = 345.0      # sum of the three bond angles below which a planar (sp2) centre counts as pyramidal


def sp2_heavy(smi, el, X):
    """indices of frame atoms that the SMILES makes sp2 or aromatic (C, N), or None when the frame's organic
    heavy-atom graph (bonds by distance, metal bonds left out) is not isomorphic to the SMILES graph (then the
    extra check is skipped for that frame).  The atoms are matched by graph isomorphism with element labels,
    not by order; sp2 is invariant under the graph's automorphisms, so any match gives the same set."""
    import networkx as nx
    from networkx.algorithms import isomorphism as iso
    from rdkit import Chem
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:                                  # noqa: BLE001
        pass
    org = set(COVR) - {"H"}
    G1 = nx.Graph()
    for a in m.GetAtoms():
        if a.GetSymbol() in org:
            G1.add_node(a.GetIdx(), el=a.GetSymbol())
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in G1 and j in G1:
            G1.add_edge(i, j)
    G2 = nx.Graph()
    heavy = [i for i, e in enumerate(el) if e in org]
    for i in heavy:
        G2.add_node(i, el=el[i])
    for a_, b_ in itertools.combinations(heavy, 2):
        if np.linalg.norm(X[a_] - X[b_]) < 1.25 * (COVR[el[a_]] + COVR[el[b_]]):
            G2.add_edge(a_, b_)
    gm = iso.GraphMatcher(G1, G2, node_match=iso.categorical_node_match("el", None))
    try:
        mp = next(gm.isomorphisms_iter())
    except StopIteration:
        return None
    out = set()
    for a in m.GetAtoms():
        if a.GetIdx() in mp and a.GetSymbol() in ("C", "N") and (a.GetIsAromatic() or any(
                b.GetBondTypeAsDouble() >= 1.5 for b in a.GetBonds()
                if b.GetOtherAtom(a).GetSymbol() in ("C", "N", "O", "S"))):
            out.add(mp[a.GetIdx()])
    return out


def pyramidal_sp2(el, X, sp2):
    """sp2 centres with three neighbours whose bond angles sum to less than PYR_SUM: the centre and its neighbours"""
    hits = []
    for i in sorted(sp2):
        nb = [j for j in range(len(el)) if j != i and
              np.linalg.norm(X[j] - X[i]) < 1.25 * (COVR.get(el[i], 0.8) + COVR.get(el[j], 1.3))]
        if len(nb) != 3:
            continue
        s = 0.0
        for a, b in ((0, 1), (0, 2), (1, 2)):
            u, v = X[nb[a]] - X[i], X[nb[b]] - X[i]
            s += np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
        if s < PYR_SUM:
            hits.append(dict(centre=i, atoms=[i] + nb, angle_sum=round(s, 1)))
    return hits


def main(cdir):
    sys.path.insert(0, DET)
    import full_verdict as FV
    smi = open(os.path.join(cdir, "input.smi")).read().split()[0]
    res = {}
    rd_path = os.path.join(cdir, "readings.json")
    rd = json.load(open(rd_path)) if os.path.exists(rd_path) else {}
    for t in TOOLS:
        el, X = _fig3a_one_frame(os.path.join(cdir, f"{t}.xyz"))
        r = FV.run_full(el, X, smi)
        fs = []
        for f in r.get("findings", []):
            at = {int(x) for x in (f.get("atoms") or [])} | named_atoms(el, [f.get("where"), f.get("detail")])
            fs.append(dict(type=str(f.get("type")), hard=bool(f.get("hard")), atoms=sorted(at),
                           where=f.get("where"), detail=f.get("detail")))
        sp2 = sp2_heavy(smi, el, X)
        pyr = pyramidal_sp2(el, X, sp2) if sp2 is not None else None
        hard_at = sorted({a for f in fs if f["hard"] for a in f["atoms"]})
        # soft findings that name a few atoms; ring-wide soft readings (aromaticity of a whole ring) would cover
        # most of the molecule and are left out of the marking
        extra = {a for f in fs if not f["hard"] and len(f["atoms"]) <= 4 for a in f["atoms"]}
        for p in pyr or []:
            if p["centre"] not in hard_at:
                extra |= set(p["atoms"])
        res[t] = dict(findings=fs, pyramidal_sp2_unflagged=[p for p in (pyr or []) if p["centre"] not in hard_at],
                      sp2_mapped=sp2 is not None)
        if t in rd:
            rd[t]["atoms"] = hard_at
            rd[t]["extra"] = sorted(extra - set(hard_at))
        print(t, "(sp2 map ok)" if sp2 is not None else "(sp2 map SKIPPED: organic graph differs from the SMILES)")
        for f in fs:
            print(f"   {'HARD' if f['hard'] else 'soft'} {f['type']:28s} atoms={f['atoms']} {str(f['where'])[:60]} "
                  f"{str(f['detail'])[:90]}")
        for p in res[t]["pyramidal_sp2_unflagged"]:
            print(f"   extra pyramidal sp2 centre {el[p['centre']]}{p['centre']}: angle sum {p['angle_sum']}")
    json.dump(res, open(os.path.join(cdir, "findings_all.json"), "w"), indent=1)
    if rd:
        json.dump(rd, open(rd_path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
