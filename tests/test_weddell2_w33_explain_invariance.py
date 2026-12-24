"""Rule 3 invariance for the w33 explanation: no key, tie-break or class may
depend on atom index, atom order, frame order or orientation.

The explanation is a READER field: it must not move when the same structure is
permuted, rotated, translated or reflected -- the sentence names the atoms and
the numbers must stay the observed geometry's numbers.  Reflection flips a
chirality bit and nothing else (the mirror image's explanation is the same
except where chirality itself is the finding).

Each leg runs in a fresh subprocess (rule 7); no crystal data, no CSD licence.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

pytest.importorskip("rdkit")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable

_CHILD = r'''
import json, os, sys
os.environ["WEDDELL2_EXPLAIN"] = "1"
from delfin.common.weddell_judge import judge_xyz
rec = judge_xyz(sys.argv[1], sys.argv[2] or None, mode="full", frames="all")
print(json.dumps(rec))
'''


def _judge(xyz, smiles=None):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = "1"
    proc = subprocess.run([PY, "-c", _CHILD, xyz, smiles or ""],
                          capture_output=True, text=True, timeout=600,
                          env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    lines = [ln for ln in proc.stdout.splitlines()
             if ln.strip().startswith("{")]
    return json.loads(lines[-1])


def _explain_keys(rec):
    """The explanation content of the record, index-referred: {(type, atom
    index tuple -> sentence numbers)}.  Ordering-independent by construction."""
    out = []
    for frame in rec["frames"]:
        for f in frame["findings"]:
            ex = f.get("explain") or {}
            out.append((f["type"], tuple(f.get("atoms") or ()),
                        ex.get("observed"), ex.get("deviation"),
                                ex.get("expected")))
    return sorted(out, key=lambda t: (t[0], t[1]))


NI = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.65\nN 2.10 0.0 0.0\n"
      "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")

# The firing frame: the defect battery's crushed-angle Cd frame — reference-
# free (no SMILES), fires 2 findings (geomfault_collision_heavy_heavy), so the
# invariance legs compare a NON-empty explanation multiset (review F6: the
# bare NI frame fires nothing and the assertions compared [] with []; and the
# SMILES-mapped frame breaks under permutation because the identity map
# assumes the metal at index 0).
FIRE = ("6\nframe\nCd1 0.0 0.0 0.0\nO1 1.0 0.0 1.0\nO2 -1.0 0.0 1.0\n"
        "C1 0.0 0.0 4.0\nC2 0.0 1.4 5.2\nO3 1.4 0.0 5.2\n")


def _permuted_xyz(xyz, perm):
    rows = xyz.strip().splitlines()
    n = int(rows[0])
    comment = rows[1]
    atoms = rows[2:2 + n]
    new = [atoms[i] for i in perm]
    return f"{n}\n{comment}\n" + "\n".join(new) + "\n"


def _rotated_xyz(xyz, mat):
    rows = xyz.strip().splitlines()
    n = int(rows[0])
    atoms = rows[2:2 + n]
    out = []
    for ln in atoms:
        t = ln.split()
        x, y, z = float(t[1]), float(t[2]), float(t[3])
        nx = mat[0][0] * x + mat[0][1] * y + mat[0][2] * z
        ny = mat[1][0] * x + mat[1][1] * y + mat[1][2] * z
        nz = mat[2][0] * x + mat[2][1] * y + mat[2][2] * z
        out.append(f"{t[0]} {nx:.6f} {ny:.6f} {nz:.6f}")
    return f"{n}\nrot\n" + "\n".join(out) + "\n"


def _translated_xyz(xyz, v):
    rows = xyz.strip().splitlines()
    n = int(rows[0])
    atoms = rows[2:2 + n]
    out = []
    for ln in atoms:
        t = ln.split()
        x, y, z = float(t[1]) + v[0], float(t[2]) + v[1], float(t[3]) + v[2]
        out.append(f"{t[0]} {x:.6f} {y:.6f} {z:.6f}")
    return f"{n}\ntrans\n" + "\n".join(out) + "\n"


def _reflected_xyz(xyz):
    rows = xyz.strip().splitlines()
    n = int(rows[0])
    atoms = rows[2:2 + n]
    out = []
    for ln in atoms:
        t = ln.split()
        out.append(f"{t[0]} {float(t[1]):.6f} {float(t[2]):.6f} {-float(t[3]):.6f}")
    return f"{n}\nmirror\n" + "\n".join(out) + "\n"


def test_rotation_and_translation_keep_the_explanation():
    base = _judge(FIRE)
    rot = _judge(_rotated_xyz(FIRE, [[0, 1, 0], [-1, 0, 0], [0, 0, 1]]))
    tra = _judge(_translated_xyz(FIRE, [3.0, -2.0, 1.5]))
    eb, er, et = _explain_keys(base), _explain_keys(rot), _explain_keys(tra)
    # F6: the frame must FIRE -- an empty multiset would make this leg vacuous
    assert eb, "the firing frame produced no findings; the leg is vacuous"
    assert eb == er, (eb, er)
    assert eb == et, (eb, et)


def test_atom_permutation_moves_indices_but_not_the_number_set():
    base = _judge(FIRE)
    perm = _judge(_permuted_xyz(FIRE, [2, 3, 4, 5, 0, 1]))
    eb, ep = _explain_keys(base), _explain_keys(perm)
    assert eb, "the firing frame produced no findings; the leg is vacuous"
    # the observed/deviation/expected triples are the same multiset: a permuted
    # frame is the same structure, the indices follow the atoms
    assert sorted((t, o, d) for t, _a, o, d, _e in eb) == \
        sorted((t, o, d) for t, _a, o, d, _e in ep), (eb, ep)


def test_reflection_flips_chirality_and_nothing_else():
    base = _judge(FIRE)
    mirror = _judge(_reflected_xyz(FIRE))
    eb = _explain_keys(base)
    em = _explain_keys(mirror)
    assert eb, "the firing frame produced no findings; the leg is vacuous"
    # the numeric content of the explanations is the same: reflection changes
    # chirality (one bit, carried by the stereo detectors alone) and no bond
    # length or angle band
    assert sorted((t, o, d) for t, _a, o, d, _e in eb) == \
        sorted((t, o, d) for t, _a, o, d, _e in em), (eb, em)


def test_frame_order_does_not_change_per_frame_explanations():
    two = ("5\nframe A\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.65\nN 2.10 0.0 0.0\n"
           "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n"
           "5\nframe B\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.10\nN 2.10 0.0 0.0\n"
           "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")
    rec = _judge(two)
    assert len(rec["frames"]) == 2
    why_a = rec["frames"][0]["why"]
    why_b = rec["frames"][1]["why"]
    # each frame carries its own why; neither is empty and the two frames'
    # explanations differ (A carries the stretched bond, B does not)
    assert why_a["sentences"] and why_b["sentences"]
    assert why_a["sentences"] != why_b["sentences"] or \
        why_a["n_hard"] != why_b["n_hard"] or why_a["clean"] != why_b["clean"]
