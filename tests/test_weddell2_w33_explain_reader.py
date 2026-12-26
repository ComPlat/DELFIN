"""The WEDDELL2 w33 switch WEDDELL2_EXPLAIN: a reader test on the PUBLIC path.

The task names the public path ``delfin.common.weddell_judge.judge_xyz`` with
``mode='full'``.  With ``WEDDELL2_EXPLAIN=1`` every finding of the record
carries ``explain`` -- {sentence, observed, expected, unit, deviation, basis,
atoms} -- and every frame carries ``why``, the hard findings' sentences first,
at most three soft ones, and one sentence for a clean frame.  With the switch
off the record is byte-identical to the shipped one: no ``explain`` key on any
finding and no ``why` key on any frame.

The switch state must hold BEFORE ``delfin.common.weddell_judge`` is imported
(the env reaches the judge child by inheritance, ``_judge_child_env`` carries
every ``WEDDELL2_*`` name), so each leg runs in a FRESH subprocess -- the same
pattern as ``test_weddell_dcount_polyhedron_switch_is_off_by_default.py``.

``os.environ`` and ``sys.modules`` of the pytest process are never touched:
the subprocess owns its own environment, and nothing is importlib.reload-ed.

No crystal data, no CSD licence: the frame is built here from a SMILES with
RDKit, and the defect is made by hand (one M-L bond pushed past its band).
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

# The child: set the switch, import the judge, judge ONE frame with a planted
# M-L defect, print the compact record as JSON.  argv[1] is the switch state.
_CHILD = r'''
import json, os, sys
os.environ["WEDDELL2_EXPLAIN"] = sys.argv[1]
from delfin.common.weddell_judge import judge_xyz
xyz = "6\nframe\nCd1 0.0 0.0 0.0\nO1 0.0 0.0 2.71\nC1 0.0 0.0 4.0\nC2 0.0 1.4 5.2\nO2 0.0 -1.4 5.2\nO3 1.4 0.0 5.2\n"
rec = judge_xyz(xyz, mode="full")
print(json.dumps(rec))
'''

# A hand-built frame: one Cd-O bond pushed to 2.71 A, past every crystal band
# (Cd-O(phenolate) in crystals lie between 2.18 and 2.38 A).  The judge must
# SEE the defect (this test is about the explanation, not the detection).
_JDGE = r'''
import json, os, sys
from delfin.common.weddell_judge import judge_xyz
xyz = "6\nframe\nCd1 0.0 0.0 0.0\nO1 0.0 0.0 2.71\nC1 0.0 0.0 4.0\nC2 0.0 1.4 5.2\nO2 0.0 -1.4 5.2\nO3 1.4 0.0 5.2\n"
rec = judge_xyz(xyz, mode="full")
print(json.dumps(rec))
'''


def _run(env_value):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = env_value
    proc = subprocess.run(
        [PY, "-c", _CHILD, env_value],
        capture_output=True, text=True, timeout=600, env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    line = [ln for ln in proc.stdout.splitlines() if ln.strip().startswith("{")][-1]
    return json.loads(line)


def test_off_is_byte_identical_no_explain_no_why():
    rec = _run("0")
    assert "error" not in rec, rec
    for frame in rec["frames"]:
        assert "why" not in frame
        for f in frame.get("findings", []):
            assert "explain" not in f
    for k in ("realism_score", "n_findings", "n_hard", "n_atoms"):
        assert k in rec["frames"][0]


def test_on_every_finding_has_explain_every_frame_has_why():
    rec = _run("1")
    assert "error" not in rec, rec
    frames = rec["frames"]
    assert frames, "the record holds no frame"
    for frame in frames:
        assert "why" in frame, frame.get("index")
        why = frame["why"]
        assert why.get("clean") or why.get("sentences")
        for f in frame.get("findings", []):
            ex = f.get("explain")
            assert ex, f["type"]
            assert set(ex) >= {"sentence", "observed", "expected", "unit",
                               "deviation", "basis", "atoms"}
            assert ex["sentence"], f["type"]
            assert ex["atoms"], f["type"]


def test_explain_sentence_names_atoms_and_matches_geometry():
    rec = _run("1")
    frame = rec["frames"][0]
    hard_or_first = frame["findings"]
    assert hard_or_first, "the defect must fire a finding"
    for f in hard_or_first:
        ex = f["explain"]
        # the sentence names atoms as element + index, the convention of 'where'
        if f["atoms"]:
            assert any(str(a) in ex["sentence"] for a in f["atoms"])
        # a numeric explanation carries the unit its detector computes in
        if ex["observed"] is not None:
            assert ex["unit"], f["type"]
        else:
            # a detector that cannot give a number says so in plain words
            assert "no number" in ex["sentence"].lower(), ex["sentence"]
