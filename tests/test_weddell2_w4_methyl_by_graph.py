"""WEDDELL2 W4 (paper 1, weakness: geometric-only methyl membership): methyl groups are recognised
from the molecular GRAPH, behind ONE default-off switch WEDDELL_METHYL_BY_GRAPH.

Root cause (scratch/PR_W4.md): find_methyl_angle_quality decided methyl MEMBERSHIP geometrically --
any carbon with exactly 3 H neighbours within 1.30 A counted as a methyl -- so a displaced hydrogen
next to a CH2 was counted as a methyl (coordinator sample: 43 of 103 hits were no methyl; 17 of 17
for one comparison tool).  With the switch on, membership comes from the molecular graph the SMILES
describes (a carbon bonded to exactly 3 hydrogens AND one heavy atom), mapped onto the frame atoms
the way the other graph-based detectors map them (find_ml_bond_length._structure_mapping).  The
geometric membership stays the fallback whenever no graph is usable, and a violation records
membership=graph/geometry accordingly.

What this file verifies:
  * a real methyl at a good angle: silent WITH the graph switch on (defect absent);
  * a real methyl with a distorted angle: found with membership="graph";
  * a CH2 whose one H was displaced next to it: NOT a methyl by graph (no violation, no membership),
    while the geometric membership counts it (the paper-1 false positive);
  * a methyl next to a metal: recognised by graph membership (the metal's C is a methyl);
  * a frame without a graph (no SMILES): geometric fallback, violation labelled
    membership="geometry" (the finding says so);
  * determinism: two identical runs give byte-identical results;
  * switch OFF == weddell2/dev on the detector AND on the verdict (the byte-pin suite).

Runs without crystal data or a CSD licence: structures are RDKit-embedded or hand-built.
"""
from __future__ import annotations

import importlib
import importlib.util
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell.detectors import find_methyl_angle_quality as M  # noqa: E402
from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping  # noqa: E402

SWITCH = M.METHYL_BY_GRAPH_SWITCH          # "WEDDELL_METHYL_BY_GRAPH"
# the weddell2/dev commit (the pre-W4 base).  A SHA, not the local branch name: CI may not have
# the branch, but the commit is an ancestor of every branch that carries W4.
WEDDELL2_DEV_SHA = "8087d3a2b8eb990cabdfb27a28762f5871087109"
REPO = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _on(monkeypatch):
    monkeypatch.setenv(SWITCH, "1")
    return importlib.reload(M)


def _embed(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def _graph_methyl_frame_indices(syms, P, smiles):
    """The frame indices the graph says are methyl carbons (the same membership the detector uses,
    computed here from the public map helper)."""
    mol = Chem.MolFromSmiles(smiles)
    mp = _structure_mapping(list(syms), np.asarray(P, float), smiles, mol)
    out = []
    for a in mol.GetAtoms():
        if a.GetSymbol() == "C" and a.GetTotalNumHs() == 3:
            out.append(mp[a.GetIdx()])
    return out


def _hch_angles(c, hs):
    angles = []
    for k in range(3):
        for l in range(k + 1, 3):
            v1 = hs[k] - c
            v2 = hs[l] - c
            cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            angles.append(float(np.degrees(np.arccos(max(-1.0, min(1.0, cos_a))))))
    return angles


def _collapse_methyl_h(syms, P, ci):
    """Collapse the methyl's H-C-H angle: move the first H toward the third H by 0.85 A so one
    H-C-H angle is far from 109.47 deg (the paper-1 methyl collapse)."""
    hs = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(P[ci] - P[j]) < 1.30]
    assert len(hs) == 3
    u = (P[hs[2]] - P[hs[1]])
    u = u / np.linalg.norm(u)
    P2 = P.copy()
    P2[hs[1]] = P[hs[1]] + u * 0.85
    angles = _hch_angles(P2[ci], [P2[j] for j in hs])
    assert max(abs(a - 109.47) for a in angles) > 25.0   # the distortion exceeds the tolerance
    return P2


def _hand_built_splayed_methyl():
    """Hand-built frame: one C, three H, tetrahedral directions, one H-C-H collapsed to ~35 deg.
    Used as the 'a frame without a graph' case (no SMILES -> geometric fallback)."""
    c = np.array([0.0, 0.0, 0.0])
    d = np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0]])
    d = d / np.linalg.norm(d, axis=1, keepdims=True)
    hs = c + 1.09 * d
    u = hs[2] - hs[1]
    u = u / np.linalg.norm(u)
    hs[2] = hs[1] + u * (2 * 1.09 * np.sin(np.radians(35.0) / 2))
    syms = ["C", "H", "H", "H"]
    P = np.array([c, hs[0], hs[1], hs[2]], float)
    angles = _hch_angles(c, [hs[0], hs[1], hs[2]])
    return syms, P, angles


def _ch2_with_displaced_h(smi="CCO", seed=11):
    """THE PAPER-1 FALSE POSITIVE on a COMPLETE frame (the real use case): embed ethanol, then
    displace one methyl H to sit next to the CH2 carbon (1.1 A along the bisector of its two
    C-H bonds).  The CH2 carbon then has 3 H within 1.30 A -- geometrically a 'methyl' -- while
    the molecular graph says CH2.  Returns (syms, P_displaced, displaced_H_idx, ch2_C_idx,
    methyl_C_idx)."""
    syms, P = _embed(smi, seed=seed)
    mol = Chem.MolFromSmiles(smi)
    mp = _structure_mapping(list(syms), np.asarray(P, float), smi, mol)
    c0 = c1 = None
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C":
            continue
        n_h = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() == "H")
        n_heavy = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() != "H")
        if a.GetTotalNumHs() == 3 and n_h + n_heavy == 1:
            c0 = mp[a.GetIdx()]          # the graph methyl carbon
        elif a.GetTotalNumHs() == 2 and n_h + n_heavy == 2:
            c1 = mp[a.GetIdx()]          # the graph CH2 carbon
    assert c0 is not None and c1 is not None
    h_of_c0 = [j for j, s in enumerate(syms)
               if s == "H" and np.linalg.norm(P[c0] - P[j]) < 1.30]
    h_of_c1 = [j for j, s in enumerate(syms)
               if s == "H" and np.linalg.norm(P[c1] - P[j]) < 1.30]
    assert len(h_of_c0) == 3 and len(h_of_c1) == 2
    v1 = P[h_of_c1[0]] - P[c1]
    v2 = P[h_of_c1[1]] - P[c1]
    bis = v1 / np.linalg.norm(v1) + v2 / np.linalg.norm(v2)
    bis /= np.linalg.norm(bis)
    h_displaced = h_of_c0[0]
    P2 = P.copy()
    P2[h_displaced] = P[c1] + 1.1 * bis
    # the displaced H now sits with the CH2 carbon, clear of the methyl carbon and the O
    assert np.linalg.norm(P2[h_displaced] - P[c1]) < 1.30
    assert np.linalg.norm(P2[h_displaced] - P[c0]) > 1.30
    return syms, P2, h_displaced, c1, c0


def _run(mod, syms, P, smiles):
    return mod.detect_broken_methyls(list(syms), np.asarray(P, float), smiles=smiles)


def _load_base_detector():
    src = subprocess.run(
        ["git", "show", f"{WEDDELL2_DEV_SHA}:delfin/weddell/detectors/find_methyl_angle_quality.py"],
        cwd=REPO, check=True, capture_output=True, text=True).stdout
    p = REPO / "tests" / "_w4_base_detector_tmp.py"
    p.write_text(src)
    try:
        spec = importlib.util.spec_from_file_location("w4_base_detector_test", p)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        p.unlink(missing_ok=True)


# ---------------------------------------------------------------------------
# real methyl: good angle silent, distorted angle found (membership graph)
# ---------------------------------------------------------------------------
def test_good_methyl_is_silent_by_graph(monkeypatch):
    """a methyl at a good angle: no violation with the graph switch on (defect absent)."""
    mod = _on(monkeypatch)
    syms, P = _embed("CCO")
    ci = _graph_methyl_frame_indices(syms, P, "CCO")[0]
    r = _run(mod, syms, P, "CCO")
    assert r["n_methyl_groups"] >= 1 and r["n_broken_methyls"] == 0, r
    assert all(v["membership"] == "graph" for v in r["violations"])


def test_distorted_methyl_is_found_by_graph(monkeypatch):
    """a real methyl whose H-C-H angle is collapsed: found, membership="graph" (defect present)."""
    mod = _on(monkeypatch)
    syms, P = _embed("CCO")
    ci = _graph_methyl_frame_indices(syms, P, "CCO")[0]
    P2 = _collapse_methyl_h(syms, P, ci)
    r = _run(mod, syms, P2, "CCO")
    assert r["n_broken_methyls"] >= 1, r
    assert all(v["membership"] == "graph" for v in r["violations"]), r


def test_ch2_with_displaced_h_is_not_a_methyl_by_graph(monkeypatch):
    """THE PAPER-1 FALSE POSITIVE on a complete frame: a displaced H parked next to a CH2 carbon
    gives that carbon 3 H within 1.30 A -- geometrically a 'methyl' -- while the molecular graph
    says CH2.  The geometric membership counts it (the paper-1 false positive); the graph
    membership does not."""
    syms, P2, h_disp, c1, c0 = _ch2_with_displaced_h()
    # geometric membership (switch off): the CH2 carbon with the displaced H is counted as a
    # 'methyl' -- exactly the paper-1 false positive
    mod_off = importlib.reload(M)
    r_off = _run(mod_off, syms, P2, "CCO")
    assert r_off["n_methyl_groups"] >= 1, r_off
    assert any(v["C_idx"] == c1 for v in r_off["violations"]), r_off
    # graph membership on: the CH2 carbon is NOT a methyl, and the methyl carbon lost an H (only
    # 2 within ch_max) -> no methyl group at all, no violation
    mod = _on(monkeypatch)
    r = _run(mod, syms, P2, "CCO")
    assert r["n_methyl_groups"] == 0, r
    assert r["n_broken_methyls"] == 0, r


def test_methyl_next_to_metal_is_a_graph_methyl(monkeypatch):
    """a methyl bonded to a metal: the graph recognises it (C with 3 H + 1 heavy neighbour, the
    heavy neighbour being the metal)."""
    mod = _on(monkeypatch)
    smi = "C[Ni](N)(N)(N)"
    syms, P = _embed(smi)
    ci = _graph_methyl_frame_indices(syms, P, smi)[0]
    assert syms[ci] == "C"
    r = _run(mod, syms, P, smi)
    assert r["n_methyl_groups"] >= 1, r
    assert r["n_broken_methyls"] == 0, r              # the methyl is at a good angle: silent
    assert all(v["membership"] == "graph" for v in r["violations"])
    # a collapsed methyl next to the metal IS found, with graph membership
    P2 = _collapse_methyl_h(syms, P, ci)
    r2 = _run(mod, syms, P2, smi)
    assert r2["n_broken_methyls"] >= 1, r2
    assert all(v["membership"] == "graph" for v in r2["violations"]), r2


def test_frame_without_graph_uses_geometric_fallback(monkeypatch):
    """a frame with no graph available (no SMILES): the geometric membership is the fallback and
    the violation records membership="geometry" (the finding says so)."""
    mod = _on(monkeypatch)
    syms, P, angles = _hand_built_splayed_methyl()
    assert max(abs(a - 109.47) for a in angles) > 25.0     # the hand-built defect is real
    r = _run(mod, syms, P, None)
    assert r["n_methyl_groups"] == 1, r
    assert r["n_broken_methyls"] == 1, r
    assert r["violations"][0]["membership"] == "geometry", r
    # an unparsable SMILES is also 'no graph available'
    r2 = _run(mod, syms, P, "not_a_smiles(((")
    assert r2["violations"][0]["membership"] == "geometry", r2


def test_determinism_two_runs_byte_identical(monkeypatch):
    """WEDDELL2 principle 2: deterministic -- two runs over the same input give identical results."""
    mod = _on(monkeypatch)
    syms, P = _embed("CCO")
    ci = _graph_methyl_frame_indices(syms, P, "CCO")[0]
    P2 = _collapse_methyl_h(syms, P, ci)
    r1 = _run(mod, syms, P2, "CCO")
    r2 = _run(mod, syms, P2, "CCO")
    assert json.dumps(r1, sort_keys=True) == json.dumps(r2, sort_keys=True)
    assert r1["n_broken_methyls"] >= 1                    # the collapsed methyl is found
    # and with the switch off too
    mod_off = importlib.reload(M)
    r3 = _run(mod_off, syms, P2, "CCO")
    r4 = _run(mod_off, syms, P2, "CCO")
    assert json.dumps(r3, sort_keys=True) == json.dumps(r4, sort_keys=True)


def test_switch_off_matches_weddell2_dev():
    """switch OFF == weddell2/dev: with the switch off (and even with a smiles given) the result
    equals the base detector's result on the same frame."""
    base = _load_base_detector()
    mod_off = importlib.reload(M)
    for smi in ("CCO", "C[Ni](N)(N)(N)"):
        syms, P = _embed(smi)
        rb = base.detect_broken_methyls(list(syms), np.asarray(P, float))
        rn = _run(mod_off, syms, P, smi)          # switch off ignores smiles
        assert json.dumps(rb, sort_keys=True) == json.dumps(rn, sort_keys=True), smi
