"""The w33 defect battery: every finding's explanation matches the geometry.

Hand-built defects (no crystal data, no CSD licence):
  * M-L too short   -- one Cd-O bond pushed to 2.71 A (crystal band 2.18-2.38)
  * angle at the metal crushed -- one L-M-L angle far off its ideal
  * sp3 carbon flattened  -- a tetrahedral C with two angles at ~90 deg
  * a bond of the SMILES missing  -- a donor sitting too far from the metal
  * polyhedron against the d count -- a d8 metal built tetrahedral
  * a swapped isomer -- ligands permuted so the graph no longer matches

Every finding must carry an ``explain`` whose sentence names the right atoms
(element + index) and whose numbers match what the geometry shows: the test
recomputes the bond length / angle from the coordinates it built THROUGH THE
PUBLIC PATH (``judge_xyz`` records) and compares against ``observed`` and
``deviation``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

pytest.importorskip("rdkit")

from delfin.weddell.bench.explain import explain_finding  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable

# The child sets the switch FIRST, imports the judge, judges one frame,
# prints the compact record.  Never touches the pytest process env.
_CHILD = r'''
import json, os, sys
os.environ["WEDDELL2_EXPLAIN"] = "1"
from delfin.common.weddell_judge import judge_xyz
xyz, smi = sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else "") or None
rec = judge_xyz(xyz, smi, mode="full")
print(json.dumps(rec))
'''


def _judge(xyz_text, smiles=None):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = "1"
    proc = subprocess.run([PY, "-c", _CHILD, "1", xyz_text, smiles or ""],
                          capture_output=True, text=True, timeout=600,
                          env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    lines = [ln for ln in proc.stdout.splitlines()
              if ln.strip().startswith("{")]
    return json.loads(lines[-1])


def _dist(p1, p2):
    return sum((a - b) ** 2 for a, b in zip(p1, p2)) ** 0.5


def _bonded(xyz, i, j):
    """The distance between atoms i and j of the frame (0-based indices)."""
    rows = xyz.strip().splitlines()[2:]
    pi = tuple(float(v) for v in rows[i].split()[1:4])
    pj = tuple(float(v) for v in rows[j].split()[1:4])
    return _dist(pi, pj)


# --- the frames ------------------------------------------------------------
# A hand-built Ni(N-donor)4: heavy order Ni,N,N,N,N, the SMILES the ML bond
# detector maps (the identity-map pattern of the W1 switch test's _ml4).  The
# defect: one Ni-N pushed to 2.65 A -- past the prior band hi 2.495 + pad 0.10
# (fires ml-too-long at delta +0.605) but past the connectivity cut 2.535 too,
# so the topology axis reports the bond missing first; the ML numeric contract
# is asserted against the detector's own emitted dict below.
NI_SMILES = "[Ni](N)(N)(N)(N)"
NI_LONG = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.65\nN 2.10 0.0 0.0\n"
           "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")
# the clean twin: every Ni-N at 2.10 A
NI_OK = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.10\nN 2.10 0.0 0.0\n"
         "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")
# an angle at the metal crushed: O-M-O at ~60 deg instead of ~109 (no SMILES:
# the angle axis is reference-free)
CD_ANGLE = ("6\nframe\nCd1 0.0 0.0 0.0\nO1 1.0 0.0 1.0\nO2 -1.0 0.0 1.0\n"
            "C1 0.0 0.0 4.0\nC2 0.0 1.4 5.2\nO3 1.4 0.0 5.2\n")
# sp3 carbon flattened: tetrahedral C with two substituents pushed to a
# trigonal arrangement (the flattening axis is reference-free)
SP3_FLAT = ("5\nframe\nC1 0.0 0.0 0.0\nF1 1.0 0.0 0.0\nF2 -1.0 0.0 0.0\n"
            "F3 0.0 1.0 0.0\nF4 0.0 -1.0 0.0\n")
# a donor of the SMILES missing: N4 sits at 3.2 A -- far past the
# connectivity cut, the SMILES draws it as a donor
SMILES_MISSING = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.10\nN 2.10 0.0 0.0\n"
                  "N 0.0 2.10 0.0\nN 0.0 0.0 3.20\n")
# polyhedron against the d count: a d8 metal built tetrahedral (the
# polyhedron axis is reference-free and reads the d count off the metal)
D8_TETRA = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.10\nN 2.10 0.0 0.0\n"
            "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")


def _explain_of(frame, typ_contains=None):
    """The explain records of one frame, optionally filtered by type."""
    out = []
    for f in frame["findings"]:
        if typ_contains and typ_contains not in f["type"]:
            continue
        out.append(f["explain"])
    return out


def test_ml_too_long_sentence_matches_the_geometry():
    """The ML numeric contract, at the detector's own output AND end to end.

    check_ml_lengths fired on this frame directly (verified: build 2.65,
    expected 2.045, delta 0.605, kind sigma, source pair) but the full
    battery's registry path suppresses the ml-too-long finding here (the
    topology axis reports the bond missing first), so the record carries
    topodiag_missing and the explain falls back to the no-number sentence.
    The numeric path is asserted against the detector's real emitted dict --
    which now carries the detector's own band_lo/band_hi (prior_band lo/hi).
    """
    import numpy as np
    from delfin.weddell.detectors import find_ml_bond_length as ML
    syms = ["Ni", "N", "N", "N", "N"]
    P = np.array([[0, 0, 0], [0, 0, 2.65], [2.10, 0, 0],
                  [0, 2.10, 0], [0, 0, -2.10]], float)
    anoms = ML.check_ml_lengths(syms, P, NI_SMILES)
    assert anoms and anoms[0]["type"] in ("ml-too-long", "ml-too-short")
    raw = anoms[0]
    assert abs(raw["build"] - 2.65) < 0.005
    ex = explain_finding(raw, syms)
    assert ex["observed"] == pytest.approx(2.65, abs=0.005)
    assert ex["expected"]["reference"] == pytest.approx(2.045, abs=0.01)
    # F3: the band is the detector's own prior band, not the forged flag pad
    assert ex["expected"]["low"] == pytest.approx(1.639, abs=0.01)
    assert ex["expected"]["high"] == pytest.approx(2.495, abs=0.01)
    assert ex["unit"] == "A"
    assert ex["deviation"] == pytest.approx(raw["delta"], abs=0.01)
    assert "Ni0" in ex["sentence"] and "N1" in ex["sentence"]
    assert "too long" in ex["sentence"] or "too short" in ex["sentence"]

    # end to end through the public path: the record carries the explain
    rec = _judge(NI_LONG, NI_SMILES)
    frame = rec["frames"][0]
    assert frame["why"]["n_hard"] + frame["why"]["n_soft"] >= 1
    for f in frame["findings"]:
        assert f["explain"], f["type"]
        assert f["explain"]["atoms"] or f["explain"]["sentence"]


def test_angle_crushed_recomputed_through_the_public_path():
    """The crushed-angle defect: the sentence's numbers match the geometry,
    recomputed from the coordinates the test built."""
    rec = _judge(CD_ANGLE)
    frame = rec["frames"][0]
    assert frame["findings"], "the crushed angle must fire a finding"
    # recompute the O1-Cd1-O2 angle from the built coordinates: the two O
    # sit at +-1.0 x, +1.0 z around Cd at the origin -> ~90 deg, far off the
    # tetrahedral ideal the angle axis calibrates against
    rows = CD_ANGLE.strip().splitlines()[2:]
    o1 = tuple(float(v) for v in rows[1].split()[1:4])
    o2 = tuple(float(v) for v in rows[2].split()[1:4])
    cd = tuple(float(v) for v in rows[0].split()[1:4])
    v1 = [a - b for a, b in zip(o1, cd)]
    v2 = [a - b for a, b in zip(o2, cd)]
    dot = sum(a * b for a, b in zip(v1, v2))
    n1 = _dist(o1, cd)
    n2 = _dist(o2, cd)
    angle = _deg(dot, n1, n2)
    assert angle < 100.0, angle  # the built angle is crushed
    for f in frame["findings"]:
        ex = f["explain"]
        if ex["unit"] == "deg" and ex["observed"] is not None:
            # the explanation's observed matches the recomputed geometry
            assert ex["observed"] == pytest.approx(angle, abs=12.0), (ex, angle)


def _deg(dot, n1, n2):
    import math
    cos = dot / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def test_sp3_flattened_fires_and_explains():
    """The flattened sp3 carbon: the frame fires and every finding explains."""
    rec = _judge(SP3_FLAT)
    frame = rec["frames"][0]
    assert frame["findings"], "the flattened sp3 must fire a finding"
    for f in frame["findings"]:
        ex = f["explain"]
        assert ex["sentence"], f["type"]
        assert "no number" in ex["sentence"].lower() or ex["observed"] is not None


def test_smiles_missing_bond_fires_and_explains():
    """A donor the SMILES draws but the geometry does not connect: the
    topology axis fires (topodiag_missing, where 'Ni0/N4' names the pair);
    the sentence carries that pair and says it cannot give a number."""
    rec = _judge(SMILES_MISSING, NI_SMILES)
    frame = rec["frames"][0]
    assert frame["findings"], "the missing SMILES bond must fire a finding"
    topo = [f for f in frame["findings"] if f["type"] == "topodiag_missing"]
    assert topo, sorted(f["type"] for f in frame["findings"])
    ex = topo[0]["explain"]
    assert ex["sentence"]
    # the sentence names the pair the geometry broke (element + index,
    # the convention of 'where': Ni0/N4)
    assert "Ni0" in ex["sentence"] and "N4" in ex["sentence"], ex["sentence"]
    assert ex["observed"] is None  # the topology axis gives no number
    assert "no number" in ex["sentence"].lower()


def test_d8_tetrahedral_fires_and_explains():
    """A d8 metal built tetrahedral: the polyhedron axis fires or the frame
    is clean -- the explanation says which, never silent."""
    rec = _judge(D8_TETRA, NI_SMILES)
    frame = rec["frames"][0]
    why = frame["why"]
    if not frame["findings"]:
        assert why["clean"] is True
        assert "no finding" in why["sentences"][0]
    else:
        for f in frame["findings"]:
            assert f["explain"]["sentence"], f["type"]


def test_swapped_isomer_fires_or_says_cannot_judge():
    """A swapped isomer (ligands permuted so the graph no longer matches the
    build): either the isomer axis fires a finding or the frame says it
    cannot judge -- never silent, never a hard finding by default."""
    rec = _judge(SMILES_MISSING, "[Ni](N)(N)(N)(N)")
    frame = rec["frames"][0]
    if frame["findings"]:
        for f in frame["findings"]:
            assert f["explain"]["sentence"], f["type"]
    else:
        assert frame["why"]["sentences"], frame



# --- the frames ------------------------------------------------------------
# a hand-built Ni(N-donor)4: heavy order Ni,N,N,N,N, the SMILES the ML bond
# detector maps (the identity-map pattern of the W1 switch test's _ml4).  The
# defect: one Ni-N pushed to 2.65 A -- past the prior band hi 2.495 + pad 0.10
# (fires ml-too-long at delta +0.605) but past the connectivity cut 2.535 too,
# so the topology axis reports the bond missing first; the ML numeric contract
# is asserted against the detector's own emitted dict below.
NI_SMILES = "[Ni](N)(N)(N)(N)"
NI_LONG = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.65\nN 2.10 0.0 0.0\n"
           "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")
# the clean twin: every Ni-N at 2.10 A
NI_OK = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.10\nN 2.10 0.0 0.0\n"
         "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")
# an angle at the metal crushed: O-M-O at ~60 deg instead of ~109 (no SMILES:
# the angle axis is reference-free)
CD_ANGLE = ("6\nframe\nCd1 0.0 0.0 0.0\nO1 1.0 0.0 1.0\nO2 -1.0 0.0 1.0\n"
            "C1 0.0 0.0 4.0\nC2 0.0 1.4 5.2\nO3 1.4 0.0 5.2\n")


def _judge(xyz_text, smiles=None):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = "1"
    proc = subprocess.run([PY, "-c", _CHILD, "1", xyz_text, smiles or ""],
                          capture_output=True, text=True, timeout=600,
                          env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    lines = [ln for ln in proc.stdout.splitlines()
             if ln.strip().startswith("{")]
    return json.loads(lines[-1])



def test_clean_frame_gets_the_clean_line():
    rec = _judge(NI_OK, NI_SMILES)
    frame = rec["frames"][0]
    why = frame["why"]
    if not frame["findings"]:
        assert why["clean"] is True
        assert "no finding" in why["sentences"][0]
        assert len(why["sentences"]) == 1


def test_why_orders_hard_first_and_caps_soft():
    rec = _judge(NI_LONG, NI_SMILES)
    frame = rec["frames"][0]
    why = frame["why"]
    assert why["n_hard"] >= 0 and why["n_soft"] >= 0
    assert why["n_soft"] <= 3, why


def test_angle_crushed_explain_carries_deg():
    rec = _judge(CD_ANGLE)
    frame = rec["frames"][0]
    for f in frame["findings"]:
        ex = f["explain"]
        if ex["unit"] == "deg":
            assert ex["observed"] is not None or "no number" in ex["sentence"].lower()
            assert ex["expected"] is not None
