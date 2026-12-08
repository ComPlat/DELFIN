"""WEDDELL2 W1b (follow-up to the approved W1 too-short-bond detector): the per-class tests of
the root-cause fix.

Root cause (scratch/PR_W1b.md): every flagged class types CORRECTLY in RDKit; the six small-n
organic classes flagged because the band generator's lo = v[int(0.001*n)] is the pool SAMPLE
MINIMUM for n < 1000, and C-Car / Fe-Osigma are resolved-band p0.1 tails.  The fix: small-n
bond types take the per-element-pair absolute floor the always-on too_short_bonds ships, and
FLOOR_PAD is the calibrated 0.10 A.

What this file verifies (behind WEDDELL2_SHORT_BOND, default off):
  * a nitrile C#N at NORMAL length is silent, shortened by 0.35 A it is found (the class the
    coordinator suspected to be a typing error -- it is the small-n floor, and the pair floor
    1.103 A below it keeps the normal nitrile clear);
  * an AROMATIC C-C ring at normal length is silent, one ring bond shortened by 0.35 A is found
    (the resolved C-Car band: the p0.1 tail is what FLOOR_PAD absorbs, a crush still fires);
  * a PHOSPHORYL P=O and a phosphate P-O ester at normal length are silent, the P=O shortened by
    0.35 A is found (both P-O classes are small-n -> pair floor 1.409 A);
  * a METAL-LIGAND bond at a normal in-band length is silent, shortened by 0.35 A it is found
    (the wide-sigma median case is the documented exception, owned by the systematic flag --
    covered by the W1 suite);
  * the switch OFF stays byte-identical to weddell2/dev: W1b changed no verdict wiring
    (full_verdict.py source == the W1-tip bytes) and the switch-off verdict equals what the
    pre-W1 base full_verdict (git show of the weddell2/dev commit) produces.

A crushed bond is asserted on the W1 DETECTOR'S output (per_detector / sources), not on the
merged finding's type: a 0.35 A organic crush also lands below the always-on pair floor, and
full_verdict's _dedup merges both into one finding whose surviving type depends on severity.

Runs without crystal data or a CSD licence: the detector's reference is the SHIPPED COD-derived
band tables (delfin/weddell/calibration), which are part of the repository, and the structures
are RDKit-embedded or hand-built.
"""
from __future__ import annotations

import importlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors import too_short_bond_w1 as W1  # noqa: E402
import delfin.weddell.detectors.full_verdict as FV  # noqa: E402

# the weddell2/dev commit (the pre-W1 base).  A SHA, not the local branch name: CI may not have
# the branch, but the commit is an ancestor of every branch that carries W1/W1b.
WEDDELL2_DEV_SHA = "8087d3a2b8eb990cabdfb27a28762f5871087109"
# the last commit whose full_verdict.py bytes the wiring pin checks.  W1b pinned the W1 tip
# (W1b touched no wiring); WEDDELL2 W4 then landed ONE announced wiring change (adapt_methyl_quality
# hands the SMILES through to find_methyl_angle_quality, behind the default-off
# WEDDELL_METHYL_BY_GRAPH), so the pin moved to that W4 wiring tip.  A later change to
# full_verdict.py fails this pin until its SHA is recorded here.
FV_WIRING_TIP_SHA = "1fe349f17"

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def _w1b_env(monkeypatch):
    """No crystal data, no CSD licence, the shipped band tables loadable, the W1 switch off.
    The registry is reset to the switch-off base state after every test."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", _config.shipped_calibration_dir())
    for k in ("EYE_CCDC_DIR", "WEDDELL_CRYSTAL_DIR", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.delenv("WEDDELL2_SHORT_BOND", raising=False)
    importlib.reload(FV)
    yield
    os.environ.pop("WEDDELL2_SHORT_BOND", None)
    importlib.reload(FV)


def _w1_on():
    os.environ["WEDDELL2_SHORT_BOND"] = "1"
    return importlib.reload(FV)


def _w1b_embed(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def _w1b_shorten(syms, P, i, j, shift):
    Q = P.copy()
    d = float(np.linalg.norm(P[i] - P[j]))
    u = (P[j] - P[i]) / d
    Q[j] = P[i] + u * (d - shift)
    return Q


def _w1_silent(v):
    """True when the W1 detector contributed nothing (no w1 finding and no w1 per_detector key)."""
    return (not [f for f in v["findings"] if str(f["type"]).startswith("w1_")]
            and v["per_detector"].get("too_short_bond_w1", 0) == 0)


def _w1_finds(v, atoms):
    """The merged finding the W1 detector produced for this atom pair (its source is listed
    whether or not its type survived the merge with another detector's finding on the same pair)."""
    need = set(atoms)
    return [f for f in v["findings"]
            if "too_short_bond_w1" in f.get("sources", []) and need <= set(f.get("atoms", []))]


# ---------------------------------------------------------------------------
# the four classes the brief names: normal length silent, -0.35 A found
# ---------------------------------------------------------------------------
def test_nitrile_at_normal_length_is_silent_and_shortened_is_found():
    """the class the coordinator suspected to be a typing error: a C#N at 1.10 A against a band
    whose low edge is 1.112 A.  The typing is correct (RDKit order 3 -> the C#N band); the band is
    small-n (n=166) so its edge is the pool sample minimum -- the pair floor (C,N) = 1.103 A is
    the fix: a normal nitrile (~1.16 A) is clear of it, and -0.35 A is found."""
    FV2 = _w1_on()
    syms, P = _w1b_embed("CC#N")
    clean = FV2.run_full(syms, P, "CC#N")
    assert _w1_silent(clean), clean["findings"]
    # the C-N bond: rdkit heavy order of CC#N is C0,C1,N2 (the identity map the detector uses)
    n_i = [i for i, s in enumerate(syms) if s == "N"][0]
    broken = _w1b_shorten(syms, P, n_i - 1, n_i, 0.35)
    v = FV2.run_full(syms, broken, "CC#N")
    hit = _w1_finds(v, (n_i - 1, n_i))
    assert hit, v["findings"]
    assert hit[0]["hard"] is True
    r = W1.analyze_too_short_bond_w1(syms, broken, "CC#N")
    rec = [b for b in r["too_short"] if {b["ea"], b["eb"]} == {"C", "N"}]
    assert rec and rec[0]["order"] == "3" and rec[0]["source"] == "org"
    # and the normal nitrile length is ABOVE the (pair) floor -- the false alarm is gone
    assert W1.organic_floor("C", "N", "3") < 1.14
    b = W1._org_bands().get("C|N|3")
    assert b is not None and int(b[3]) < W1.SMALL_N_BANDS      # the small-n rule is what applied


def test_aromatic_ring_at_normal_length_is_silent_and_shortened_is_found():
    """the resolved C-Car band (n=35516): its lo IS a genuine p0.1, so the small-n rule does not
    touch it -- the p0.1 tail is what FLOOR_PAD = 0.10 absorbs.  A normal aromatic C-C (~1.39 A)
    is clear of lo - pad, and -0.35 A is found."""
    FV2 = _w1_on()
    syms, P = _w1b_embed("c1ccccc1")
    clean = FV2.run_full(syms, P, "c1ccccc1")
    assert _w1_silent(clean), clean["findings"]
    c = [i for i, s in enumerate(syms) if s == "C"]
    broken = _w1b_shorten(syms, P, c[0], c[1], 0.35)
    v = FV2.run_full(syms, broken, "c1ccccc1")
    hit = _w1_finds(v, (c[0], c[1]))
    assert hit, v["findings"]
    assert hit[0]["hard"] is True
    r = W1.analyze_too_short_bond_w1(syms, broken, "c1ccccc1")
    rec = [b for b in r["too_short"] if {b["ea"], b["eb"]} == {"C", "C"}]
    assert rec and rec[0]["order"] == "ar"
    # the aromatic band is RESOLVED (n >= SMALL_N_BANDS): its own edge stays the floor
    lo = W1._org_bands().get("C|C|ar")
    assert lo is not None and int(lo[3]) >= W1.SMALL_N_BANDS
    assert abs(W1.organic_floor("C", "C", "ar") - (lo[1] - W1.FLOOR_PAD)) < 1e-9


def test_phosphoryl_at_normal_length_is_silent_and_shortened_is_found():
    """P-O1 (the P-O single) and P-O2 (the P=O) are BOTH small-n (n=32 / n=50) -> both take the
    pair floor (O,P) = 1.409 A.  A phosphate triester's P=O (~1.44 A) and P-O ester (~1.61 A) are
    clear of it; the P=O shortened by 0.35 A is found."""
    smi = "O=[P](OC)(OC)OC"          # a phosphate triester: one P=O + three P-O ester bonds
    FV2 = _w1_on()
    syms, P = _w1b_embed(smi)
    clean = FV2.run_full(syms, P, smi)
    assert _w1_silent(clean), clean["findings"]
    # the P=O bond's rdkit indices (the identity map: k-th heavy atom of the embedded structure)
    m = Chem.MolFromSmiles(smi)
    p_i = po_i = None
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE:
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if {a1.GetSymbol(), a2.GetSymbol()} == {"O", "P"}:
                p_i = a1.GetIdx() if a1.GetSymbol() == "P" else a2.GetIdx()
                po_i = a2.GetIdx() if a1.GetSymbol() == "P" else a1.GetIdx()
    assert p_i is not None and po_i is not None
    heavy = [i for i, s in enumerate(syms) if s != "H"]
    px, ox = heavy[p_i], heavy[po_i]
    d_po = float(np.linalg.norm(P[px] - P[ox]))
    broken = _w1b_shorten(syms, P, px, ox, 0.35)
    v = FV2.run_full(syms, broken, smi)
    hit = _w1_finds(v, (px, ox))
    assert hit, v["findings"]
    r = W1.analyze_too_short_bond_w1(syms, broken, smi)
    rec = [b for b in r["too_short"] if {b["ea"], b["eb"]} == {"O", "P"}]
    assert rec and rec[0]["order"] == "2" and rec[0]["source"] == "org"
    # both P-O bond types are small-n -> the pair floor, not the band edge
    for order in ("1", "2"):
        b = W1._org_bands().get(f"O|P|{order}")
        assert b is not None and int(b[3]) < W1.SMALL_N_BANDS
        assert abs(W1.organic_floor("O", "P", order) - (1.409 - W1.FLOOR_PAD)) < 1e-9
    # and the NORMAL P=O length (this very structure) is above that floor
    assert d_po > W1.organic_floor("O", "P", "2")


def test_metal_ligand_at_normal_inband_length_is_silent_and_shortened_is_found():
    """a Ni-N sigma bond at a NORMAL in-band length (1.81 A, inside the shipped band [1.639,
    2.495]) is silent; the SAME bond shortened by 0.35 A (-> 1.46 A) is below the (padded) floor
    and found.  (The wide-sigma MEDIAN case 2.045 -> 1.695 A is the documented exception -- a real
    crystal bond there, owned by the systematic flag; the W1 suite covers it.)"""
    lo = W1.ml_floor("Ni", "N", "sigma")
    d0 = 1.81
    assert lo < 2.495 and d0 > lo                # the start is a normal in-band M-N
    assert d0 - 0.35 < lo                        # the -0.35 case lands below the (padded) floor
    assert d0 - 0.35 > 1.45                      # at/above the TMC M-N collision floor (no merge)
    FV2 = _w1_on()
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"] * 4
    P = np.zeros((5, 3))
    for k in range(4):
        P[1 + k] = dirs[k] * d0
    clean = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    assert _w1_silent(clean), clean["findings"]
    broken = _w1b_shorten(syms, P, 0, 1, 0.35)
    v = FV2.run_full(syms, broken, "[Ni](N)(N)(N)(N)")
    hit = _w1_finds(v, (0, 1))
    assert hit, v["findings"]
    assert hit[0]["hard"] is True
    r = W1.analyze_too_short_bond_w1(syms, broken, "[Ni](N)(N)(N)(N)")
    assert r["too_short"] and all(b["source"] == "ml" for b in r["too_short"])


# ---------------------------------------------------------------------------
# the switch off stays byte-identical to weddell2/dev
# ---------------------------------------------------------------------------
def _git_show(ref, path):
    return subprocess.run(["git", "show", f"{ref}:{path}"], cwd=REPO_ROOT,
                          check=True, capture_output=True, text=True).stdout


def test_w1b_touched_no_verdict_wiring():
    """full_verdict.py (the registry / adapter wiring the switch lives in) is byte-identical to
    the recorded wiring tip: W1b's floor/pad changes are all inside the gated detector module,
    which the switch-off path never imports.  The tip moved once, for WEDDELL2 W4's ONE announced
    wiring change (the methyl adapter hands the SMILES through, default-off switch); see
    FV_WIRING_TIP_SHA above."""
    cur = (REPO_ROOT / "delfin/weddell/detectors/full_verdict.py").read_text()
    assert cur == _git_show(FV_WIRING_TIP_SHA, "delfin/weddell/detectors/full_verdict.py")
    assert "too_short_bond_w1" not in [e[0] for e in FV._REGISTRY]      # the switch is off here


def _load_base_full_verdict(tmp_path):
    """The PRE-W1 full_verdict (the weddell2/dev commit) loaded from git under a distinct module
    name, so its switch-off verdicts are the reference W1b must not move."""
    src = _git_show(WEDDELL2_DEV_SHA, "delfin/weddell/detectors/full_verdict.py")
    p = tmp_path / "full_verdict_weddell2_dev.py"
    p.write_text(src)
    spec = importlib.util.spec_from_file_location("fv_weddell2_dev_w1b", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _norm_verdict(v):
    """The verdict as canonical JSON (findings ordered, numpy-typed values stringified)."""
    v = dict(v)
    v["findings"] = sorted(v["findings"],
                           key=lambda f: (f["type"], str(f.get("where", "")), str(f.get("atoms", ""))))
    return json.dumps(v, sort_keys=True, default=str)


def test_switch_off_verdicts_are_byte_identical_to_weddell2_dev(tmp_path):
    """with the switch off, the verdict equals what the pre-W1 base (weddell2/dev) produces, for
    a battery spanning the W1b changes: a clean organic, a crushed C-C (the W1 defect), a nitrile
    (the small-n pair floor), a phosphate, a clean M(N)4, and a M(N)4 with one crushed M-N.  A pad
    or floor that leaked into the switch-off path would move one of these."""
    base = _load_base_full_verdict(tmp_path)
    syms1, P1 = _w1b_embed("CCO")
    c = [i for i, s in enumerate(syms1) if s == "C"]
    P1b = _w1b_shorten(syms1, P1, c[0], c[1], 0.35)                   # the W1 crushed-bond defect
    syms2, P2 = _w1b_embed("CC#N")                                     # the nitrile class
    syms3, P3 = _w1b_embed("O=[P](OC)(OC)OC")                          # the phosphate class
    mu = W1.ml_median("Ni", "N", "sigma")
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms4 = ["Ni"] + ["N"] * 4
    P4 = np.zeros((5, 3))
    for k in range(4):
        P4[1 + k] = dirs[k] * mu
    P4b = _w1b_shorten(syms4, P4, 0, 1, 0.45)                          # a crushed M-N
    battery = [
        (syms1, P1, "CCO"),
        (syms1, P1b, "CCO"),
        (syms2, P2, "CC#N"),
        (syms3, P3, "O=[P](OC)(OC)OC"),
        (syms4, P4, "[Ni](N)(N)(N)(N)"),
        (syms4, P4b, "[Ni](N)(N)(N)(N)"),
    ]
    for syms, P, smi in battery:
        vb = _norm_verdict(base.run_full(syms, P, smi))
        vc = _norm_verdict(FV.run_full(syms, P, smi))                  # the switch is off (fixture)
        assert vb == vc, smi
