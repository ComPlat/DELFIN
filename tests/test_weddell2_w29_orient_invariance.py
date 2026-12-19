"""WEDDELL2 W29 (frame-invariance, ported from W28): a geometric fit must not depend on
the orientation of the frame.

Root cause: three hand-rolled plane/eigenvector fits in the detector tree are anchored to
the frame's coordinate axes (a fixed seed-vector set, an absolute-axis fallback, an
axis-dependent candidate set re-tied by orientation).  A regular, slightly puckered ring
therefore reports a different out-of-plane value -- and can flip across the calibrated
ceiling -- depending only on how the WHOLE frame is rotated in space.

All fits are wired behind WEDDELL2_ORIENT_INVARIANT (default off): switch off the verdict
is byte-identical to weddell2/main-1812; switch on the fit is the centred-SVD plane /
eigh smallest eigenvector.

The property judged here is achiral: a rigid rotation, a translation or a reflection of the
frame cannot change whether the ring is planar.  Hand-built frames, graph rules only, no
structure identifiers, no crystal data.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors import find_ligand_specific as LS  # noqa: E402
import delfin.weddell.detectors.full_verdict as FV  # noqa: E402

OOP_TOLERANCE = 1e-9
N_ROTATIONS = 200
TRANSLATION = np.array([1000.0, -2000.0, 3000.0])


@pytest.fixture(autouse=True)
def _w29_env(monkeypatch):
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", _config.shipped_calibration_dir())
    monkeypatch.delenv("WEDDELL2_ORIENT_INVARIANT", raising=False)
    yield
    os.environ.pop("WEDDELL2_ORIENT_INVARIANT", None)


RING_R = 1.40 / (2 * math.sin(math.radians(36)))
PUCKER = 0.06


def _ring_vertex(angle_deg):
    a = math.radians(angle_deg)
    return np.array([RING_R * math.cos(a), RING_R * math.sin(a), 0.0])


def _build_nhc_frame(puckered=True):
    carbene = _ring_vertex(90.0)
    n1 = _ring_vertex(162.0)
    n3 = _ring_vertex(18.0)
    c4 = _ring_vertex(234.0)
    c5 = _ring_vertex(306.0)
    m1 = n1 + (n1 / np.linalg.norm(n1)) * 1.45
    m3 = n3 + (n3 / np.linalg.norm(n3)) * 1.45
    syms = ["Ni", "C", "N", "N", "C", "C", "C", "C"]
    z = PUCKER if puckered else 0.0
    pts = [
        np.array([0.0, RING_R, -2.2]),
        carbene,
        np.array([n1[0], n1[1], -z]),
        np.array([n3[0], n3[1], z]),
        np.array([c4[0], c4[1], -z]),
        np.array([c5[0], c5[1], z]),
        m1,
        m3,
    ]
    return syms, np.array(pts, float)


def _rotations(n, seed=29):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        axis = rng.normal(size=3)
        norm = np.linalg.norm(axis)
        if norm < 1e-12:
            out.append(np.eye(3))
            continue
        axis = axis / norm
        angle = rng.uniform(0, 2 * math.pi)
        K = np.array([[0, -axis[2], axis[1]],
                      [axis[2], 0, -axis[0]],
                      [-axis[1], axis[0], 0]])
        out.append(np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * (K @ K))
    return out


def _reflection():
    n = np.array([1.0, 2.0, 3.0])
    n = n / np.linalg.norm(n)
    return np.eye(3) - 2.0 * np.outer(n, n)


def _detect_nhc_records(syms, P):
    atoms = [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(syms, P)]
    adj, coords = LS.build_bond_graph(atoms)
    rings = LS.find_rings(adj, max_size=6)
    return LS.detect_nhc(atoms, adj, coords, rings)


def _one_nhc_found(records):
    assert len(records) == 1, records
    return records[0]


def test_frame_is_detected_as_one_clean_nhc():
    syms, P = _build_nhc_frame(puckered=True)
    rec = _one_nhc_found(_detect_nhc_records(syms, P))
    assert rec["flag"] == "ok", rec
    assert rec["ring_oop_max"] < 0.18, rec
    assert rec["carbene_idx"] == 1, rec


def test_nhc_finding_identical_under_rotation_translation_reflection():
    """Switch OFF, on weddell2/main-1812 the fit depends on orientation -> red there; green
    behind the switch (WEDDELL2_ORIENT_INVARIANT=1)."""
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    syms, P = _build_nhc_frame(puckered=True)
    base = _one_nhc_found(_detect_nhc_records(syms, P))

    transforms = [(R, "rot") for R in _rotations(N_ROTATIONS)]
    transforms.append((_reflection(), "reflection"))
    for R in _rotations(20, seed=99):
        transforms.append((R, "rot+translation"))

    for R, label in transforms:
        moved = P @ R.T + TRANSLATION if label == "rot+translation" else P @ R.T
        rec = _one_nhc_found(_detect_nhc_records(syms, moved))
        assert rec["flag"] == base["flag"], (
            f"{label}: carbene-ring finding flipped (base {base['flag']} oop "
            f"{base['ring_oop_max']} -> {rec['flag']} oop {rec['ring_oop_max']})"
        )
        assert abs(rec["ring_oop_max"] - base["ring_oop_max"]) <= OOP_TOLERANCE, (
            f"{label}: oop moved {base['ring_oop_max']} -> {rec['ring_oop_max']}"
        )


def test_verdict_layer_identical_under_rotation_with_switch_on():
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    syms, P = _build_nhc_frame(puckered=True)
    base = FV.run_full(syms, P, None)
    for R in _rotations(40, seed=77):
        v = FV.run_full(syms, P @ R.T, None)
        assert v["n_hard"] == base["n_hard"]
        lig = [f for f in v["findings"] if f["type"] == "ligspec_nhc"]
        base_lig = [f for f in base["findings"] if f["type"] == "ligspec_nhc"]
        assert lig == base_lig
        assert v["n_findings"] == base["n_findings"]


def test_two_runs_are_byte_identical():
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    syms, P = _build_nhc_frame(puckered=True)
    first = [repr(_detect_nhc_records(syms, P @ R.T)) for R in _rotations(N_ROTATIONS)]
    second = [repr(_detect_nhc_records(syms, P @ R.T)) for R in _rotations(N_ROTATIONS)]
    assert first == second


# ---------------------------------------------------------------------------
# switch-off byte identity against the pre-WEDDELL2 base (tests/fixtures/weddell2_base)
# ---------------------------------------------------------------------------

def _ring6_geom(alt=0.12, pucker=0.0, n=6):
    """6-ring: walk a chain with alternating bond lengths at 120 deg interior angles
    (a FLAT aromatic ring whose bond-length pattern is destroyed -> HOMA/BLA finding)."""
    pts = [np.array([0.0, 0.0, 0.0])]
    heading = 0.0
    for k in range(n - 1):
        r = 1.40 + (alt if k % 2 == 0 else -alt)
        pts.append(pts[-1] + np.array([r * math.cos(heading), r * math.sin(heading), 0.0]))
        heading += math.radians(60.0)
    P = np.array(pts, float)
    if pucker:
        P[1::2, 2] += pucker
    return ["C"] * n, P


def _arm(syms, P):
    c = P.mean(0)
    out = []
    for p in P:
        v = p - c
        v[2] = 0.0
        m = np.linalg.norm(v) or 1.0
        out.append(p + v / m * 1.09)
    return list(syms) + ["H"] * len(syms), np.vstack([P, np.array(out)])


def test_switch_off_verdicts_are_byte_identical_to_main_1812(tmp_path):
    """With WEDDELL2_ORIENT_INVARIANT off, the verdict on a battery of frames -- including
    FLAT aromatic rings carrying aromatic_homa_loss -- equals the pre-WEDDELL2 base
    (tests/fixtures/weddell2_base/full_verdict.py.txt), byte-for-byte.  A fit change that
    leaked into the switch-off path (or a missing os import that drops a finding) moves
    one of these."""
    import importlib.util
    import json

    base_src = Path(__file__).resolve().parents[1] / "tests/fixtures/weddell2_base/full_verdict.py.txt"
    p = tmp_path / "full_verdict_base_w29.py"
    p.write_text(base_src.read_text())
    spec = importlib.util.spec_from_file_location("fv_base_w29", p)
    base = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(base)

    def norm(v):
        v = dict(v)
        v["findings"] = sorted(v["findings"],
                               key=lambda f: (f["type"], str(f.get("where", "")), str(f.get("atoms", ""))))
        return json.dumps(v, sort_keys=True, default=str)

    s, P = _ring6_geom(0.12, 0.0)
    sa, Pa = _arm(s, P)                       # flat aromatic ring -> aromatic_homa_loss
    s2, P2 = _ring6_geom(0.0, 0.15)
    s2a, P2a = _arm(s2, P2)                   # puckered ring -> arom-nonplanar
    syms_nhc, P_nhc = _build_nhc_frame(puckered=True)

    battery = [
        (sa, Pa, None),
        (s2a, P2a, None),
        (syms_nhc, P_nhc, None),
    ]
    saw_aromatic = False
    for syms, P0, smi in battery:
        vb = base.run_full(syms, P0, smi)
        vc = FV.run_full(syms, P0, smi)
        if any(f["type"] == "aromatic_homa_loss" for f in vb["findings"]):
            saw_aromatic = True
        assert norm(vb) == norm(vc)
    assert saw_aromatic, "the aromatic-HOMA-loss off-proof frame must carry that finding"


def _embed(smiles, seed=7):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(m)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    P = np.array(m.GetConformer().GetPositions(), float)
    return syms, P


def test_hyb_angle_findings_identical_under_rotation_switch_on():
    """The SMILES hybridisation-angle check sorts findings by raw severity; acos of a
    rotated dot product drifts by ~1e-15, which re-orders near-tied records under a pure
    rotation.  Switch on: the record sequence is identical (canonical tie-break)."""
    from delfin.weddell.detectors import smiles_geometry_check as SGC
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    for smi in ("C1CC1", "C1CO1", "C1CN1"):
        syms, P = _embed(smi)
        base = SGC.check_vs_smiles(syms, P, smi)
        assert any(a["type"] == "hyb-angle" for a in base), (smi, base)
        for R in _rotations(30, seed=4111):
            r = SGC.check_vs_smiles(syms, P @ R.T, smi)
            assert [a["where"] for a in r] == [a["where"] for a in base], (smi, base, r)
            assert [a["type"] for a in r] == [a["type"] for a in base], (smi, base, r)


def test_hyb_angle_record_is_byte_identical_under_rotation_switch_on():
    """The hybridisation-angle severity is acos(dot(v1,v2)/|v1||v2|)/30: a pure rotation
    drifts that dot product by ~1e-15, so the record's float differs under an otherwise
    identical frame.  Switch on: the record is identical (severity quantised above the
    roundoff, canonical tie-break on the sort)."""
    import json
    from delfin.weddell.detectors import smiles_geometry_check as SGC
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    syms, P = _embed("C1CC1")
    base = json.dumps(SGC.check_vs_smiles(syms, P, "C1CC1"), sort_keys=True)
    for R in _rotations(30, seed=4111):
        r = json.dumps(SGC.check_vs_smiles(syms, P @ R.T, "C1CC1"), sort_keys=True)
        assert r == base, (base[:200], r[:200])


def test_sp3_flattened_finding_identical_under_rotation_switch_on():
    """The sp3_flattened finding (find_sp3_geometry.analyze_frame) must not gain or lose a
    finding under a pure rotation: its max-angle and tetra-volume gates are dot-product and
    determinant scalars (polar-vector invariants).  Defect present (flat centre) and absent
    (tetrahedral centre)."""
    from delfin.weddell.detectors import find_sp3_geometry as SG
    os.environ["WEDDELL2_ORIENT_INVARIANT"] = "1"
    flat_syms = ["C", "H", "H", "H", "H"]
    flat_P = np.array([[0, 0, 0], [1.09, 0, 0], [-0.545, 0.944, 0],
                       [-0.545, -0.944, 0], [0, 0, 0.0]], float)
    tet_syms = ["C", "H", "H", "H", "H"]
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    tet_P = np.vstack([np.zeros(3), dirs * 1.09])

    def _rec(syms, P):
        at = [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(syms, P)]
        return SG.analyze_frame(at)

    base_flat = _rec(flat_syms, flat_P)
    assert base_flat["n_sp3_bad"] == 1, base_flat
    base_tet = _rec(tet_syms, tet_P)
    assert base_tet["n_sp3_bad"] == 0, base_tet
    for R in _rotations(60, seed=4231):
        assert _rec(flat_syms, flat_P @ R.T) == base_flat
        assert _rec(tet_syms, tet_P @ R.T) == base_tet
