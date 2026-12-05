"""WEDDELL2 W1 (paper 1, weakness W1): the too-short-bond detector for the SMILES graph
against the shipped band floors, plus the frame-level systematic metal-ligand deviation flag.

Runs without crystal data or a CSD licence: the detector's reference is the SHIPPED COD-derived
band tables (delfin/weddell/calibration), which are part of the repository, and the structures
are RDKit-embedded or hand-built.  The W1 axis is GATED behind WEDDELL2_SHORT_BOND (default off):
with the switch off the verdict registry is unchanged (byte-identical verdicts) and only with
the switch on does the detector contribute.

Covers defect present AND absent for both parts, plus the on/off discrimination:
  * a relaxed structure -> silent (defect absent);
  * a typical C-C bond shortened by 0.35 A -> found (defect present, part a organic);
  * a 1 A stretch -> NOT a too-short finding (part a negative control);
  * a hand-built M(N-donor)4: clean / all-too-short / systematic-short (part a silent, part b
    fires) / single-too-short (part b silent) / all-too-long (part b fires, long);
  * switch off -> no w1 finding and an unchanged per_detector set; switch on -> a w1 finding.
"""
from __future__ import annotations

import importlib
import os
import sys

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors import too_short_bond_w1 as W1  # noqa: E402
import delfin.weddell.detectors.full_verdict as FV  # noqa: E402


@pytest.fixture(autouse=True)
def _w1_env(monkeypatch):
    """No crystal data, no CSD licence, the shipped band tables loadable, the W1 switch off.
    The registry is reset to the switch-off base state after every test."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", _config.shipped_calibration_dir())
    for k in ("EYE_CCDC_DIR", "WEDDELL_CRYSTAL_DIR", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.delenv("WEDDELL2_SHORT_BOND", raising=False)
    _reload_FV()                       # base state: the W1 entry is not registered
    yield
    os.environ.pop("WEDDELL2_SHORT_BOND", None)
    _reload_FV()                       # leave the registry in the switch-off base state


def _reload_FV():
    """Re-import full_verdict so its import-time registry re-evaluates the W1 switch."""
    importlib.reload(FV)
    return FV


def _w1_on(monkeypatch):
    monkeypatch.setenv("WEDDELL2_SHORT_BOND", "1")
    return _reload_FV()


def _embedded(smiles, seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    P = np.array(mol.GetConformer().GetPositions(), float)
    return syms, P


def _ml4(dist):
    """A hand-built Ni(N-donor)4 at M-N distance `dist`, heavy order Ni,N,N,N,N (the RDKit
    heavy order -> the identity map).  H are implicit in the SMILES only."""
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"] * 4
    P = np.zeros((5, 3))
    for k in range(4):
        P[1 + k] = dirs[k] * dist
    return syms, P


def _w1_findings(verdict):
    return [f for f in verdict["findings"] if str(f["type"]).startswith("w1_")]


def _shorten(syms, P, i, j, shift):
    Q = P.copy()
    d = float(np.linalg.norm(P[i] - P[j]))
    u = (P[j] - P[i]) / d
    Q[j] = P[i] + u * (d - shift)
    return Q


# ---------------------------------------------------------------------------
# switch / byte-identity
# ---------------------------------------------------------------------------
def test_w1_is_off_by_default_and_the_registry_is_unchanged():
    assert "WEDDELL2_SHORT_BOND" not in os.environ
    assert "too_short_bond_w1" not in [e[0] for e in FV._REGISTRY]
    syms, P = _embedded("CCO")
    v = FV.run_full(syms, P, "CCO")
    assert _w1_findings(v) == []
    assert "too_short_bond_w1" not in v["per_detector"]


def test_switch_on_and_off_give_different_verdicts(monkeypatch):
    """the explicit on/off discrimination: a 0.35 A C-C shortening is a hard finding only when
    the switch is on; off, the verdict is the baseline (no w1 finding, no w1 per_detector key)."""
    syms, P = _embedded("CCO")
    c = [i for i, s in enumerate(syms) if s == "C"]
    broken = _shorten(syms, P, c[0], c[1], 0.35)

    off = FV.run_full(syms, broken, "CCO")
    assert _w1_findings(off) == []
    assert "too_short_bond_w1" not in off["per_detector"]

    FV2 = _w1_on(monkeypatch)
    on = FV2.run_full(syms, broken, "CCO")
    assert "too_short_bond_w1" in on["per_detector"]
    hit = [f for f in on["findings"] if f["type"] == "w1_bond_too_short"]
    assert hit, on["findings"]
    assert hit[0]["hard"] is True
    assert set(c) <= set(hit[0]["atoms"])


# ---------------------------------------------------------------------------
# part (a) organic: defect absent / present
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("smi", ["c1ccncc1", "CCO", "c1ccccc1C(=O)N", "CC(=O)O"])
def test_a_relaxed_organic_molecule_is_silent_when_the_switch_is_on(smi, monkeypatch):
    FV2 = _w1_on(monkeypatch)
    syms, P = _embedded(smi)
    v = FV2.run_full(syms, P, smi)
    assert _w1_findings(v) == [], v["findings"]


def test_a_shortened_typical_cc_bond_is_found_when_the_switch_is_on(monkeypatch):
    FV2 = _w1_on(monkeypatch)
    syms, P = _embedded("CCO")
    c = [i for i, s in enumerate(syms) if s == "C"]
    clean = FV2.run_full(syms, P, "CCO")
    assert _w1_findings(clean) == []
    broken = _shorten(syms, P, c[0], c[1], 0.35)
    v = FV2.run_full(syms, broken, "CCO")
    hit = [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    assert hit, v["findings"]
    assert hit[0]["hard"] is True and set(c) <= set(hit[0]["atoms"])
    r = W1.analyze_too_short_bond_w1(syms, broken, "CCO")
    assert r["too_short"] and r["too_short"][0]["source"] == "org"


def test_a_stretched_bond_is_not_a_w1_too_short_finding(monkeypatch):
    """a 1 A stretch is a too-LONG defect (the existing axes own it); the W1 too-short detector
    must stay silent on it."""
    FV2 = _w1_on(monkeypatch)
    syms, P = _embedded("CCO")
    c = [i for i, s in enumerate(syms) if s == "C"]
    stretched = _shorten(syms, P, c[0], c[1], -1.0)      # negative shift = lengthen
    v = FV2.run_full(syms, stretched, "CCO")
    assert not [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    assert W1.analyze_too_short_bond_w1(syms, stretched, "CCO")["too_short"] == []


# ---------------------------------------------------------------------------
# part (a)+(b) metal-ligand: defect absent / present
# ---------------------------------------------------------------------------
def test_ml_clean_is_silent_when_the_switch_is_on(monkeypatch):
    FV2 = _w1_on(monkeypatch)
    mu = W1.ml_median("Ni", "N", "sigma")
    assert mu is not None                          # the shipped band must be loadable
    syms, P = _ml4(mu)
    v = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    assert _w1_findings(v) == [], v["findings"]


def test_ml_all_too_short_is_found_by_both_parts(monkeypatch):
    FV2 = _w1_on(monkeypatch)
    fl = W1.ml_floor("Ni", "N", "sigma")
    assert fl is not None and fl - 1.45 > 0.08      # a W1-only window left between the M-N collision floor (find_tmc_bond_sanity._MN_COLLISION) and the (padded) W1 floor
    d = (fl + 1.45) / 2.0                           # below the (padded) W1 floor, at/above the collision floor
    syms, P = _ml4(d)
    v = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    per = [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    sysm = [f for f in v["findings"] if f["type"] == "w1_ml_systematic"]
    assert per and per[0]["hard"] is True
    assert len(sysm) == 1 and "short" in sysm[0]["detail"]
    r = W1.analyze_too_short_bond_w1(syms, P, "[Ni](N)(N)(N)(N)")
    assert r["too_short"] and all(b["source"] == "ml" for b in r["too_short"])
    assert len(r["ml_systematic"]) == 1 and r["ml_systematic"][0]["direction"] == "short"


def test_ml_systematic_shortening_is_found_even_when_no_bond_is_below_its_floor(monkeypatch):
    """part (b) catches the whole-sphere shift that part (a) is deliberately silent on: every M-N
    moved -0.295 A is still ABOVE the Ni-N low edge (a real crystal bond) yet below the median by
    more than the margin -> only the systematic flag fires.  This is the wide-M-L-sigma case."""
    FV2 = _w1_on(monkeypatch)
    mu = W1.ml_median("Ni", "N", "sigma")
    lo = W1.ml_floor("Ni", "N", "sigma")
    assert lo < mu - 0.295, "the probe assumption (a silent, b fires) no longer holds"
    syms, P = _ml4(mu - 0.295)
    v = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    assert not [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    sysm = [f for f in v["findings"] if f["type"] == "w1_ml_systematic"]
    assert len(sysm) == 1 and "short" in sysm[0]["detail"]


def test_a_single_too_short_ml_bond_is_not_systematic(monkeypatch):
    FV2 = _w1_on(monkeypatch)
    fl = W1.ml_floor("Ni", "N", "sigma")
    mu = W1.ml_median("Ni", "N", "sigma")
    assert fl is not None and fl - 1.45 > 0.08      # a W1-only window left between the M-N collision floor (find_tmc_bond_sanity._MN_COLLISION) and the (padded) W1 floor
    d = (fl + 1.45) / 2.0                           # below the (padded) W1 floor, at/above the collision floor
    syms, P = _ml4(mu)
    P = _shorten(syms, P, 0, 1, mu - d)             # one M-N crushed below the (padded) floor, the rest at the median
    v = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    per = [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    assert len(per) == 1 and per[0]["hard"] is True
    assert not [f for f in v["findings"] if f["type"] == "w1_ml_systematic"]


def test_ml_all_too_long_is_found_as_systematic(monkeypatch):
    FV2 = _w1_on(monkeypatch)
    mu = W1.ml_median("Ni", "N", "sigma")
    syms, P = _ml4(mu + 0.45)
    v = FV2.run_full(syms, P, "[Ni](N)(N)(N)(N)")
    assert not [f for f in v["findings"] if f["type"] == "w1_bond_too_short"]
    sysm = [f for f in v["findings"] if f["type"] == "w1_ml_systematic"]
    assert len(sysm) == 1 and "long" in sysm[0]["detail"]
