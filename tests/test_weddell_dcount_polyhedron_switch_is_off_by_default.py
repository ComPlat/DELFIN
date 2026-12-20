"""The WEDDELL2 W2 switch WEDDELL2_DCOUNT_POLY: on flags, off is byte-identical.

The detector is registered in ``full_verdict._REGISTRY`` only when
``WEDDELL2_DCOUNT_POLY=1`` (the conditional-append pattern, read once at import).
So the switch state must be fixed BEFORE ``full_verdict`` is imported; each state
is therefore run in a FRESH subprocess (a temp script, not an inline ``-c``).

The verdict is defined by its finding set.  With the flag off the detector is not
in ``_REGISTRY``, so ``run_full`` runs the EXACT same adapter set as before the
change -- the verdict is byte-identical by construction (the child reports
``registry_has_dcount`` to make that fact explicit).  With the flag on the verdict
gains exactly ONE finding, the hard ``dcount_polyhedron`` one, and nothing else
moves (purely additive: n_hard on == n_hard off + 1, every other finding
unchanged).

Note: a tetrahedral [PtCl4]2- is ALSO flagged by the PRE-EXISTING element-level
d8->SP-4 term in whole_system_anomaly (core_geom, d8 of Pd/Pt at CN4).  This test
does not depend on that: it compares on vs off, and the d10 Zn square-planar case
has no pre-existing term at all.
No crystal data, no CSD licence; fixtures are ideal CN4 frames.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap

import pytest

pytest.importorskip("rdkit")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable

# A self-contained child: imports full_verdict with the switch already set in its
# own env, builds one frame (argv[1]: "d8td" = tetrahedral Pt(II), "d10sp" =
# square-planar Zn(II)), and prints the verdict (findings + per_detector + the
# registry fact) as JSON.
_CHILD = r'''
import json, os, sys
import numpy as np
from delfin.weddell.detectors import full_verdict as FV
which = sys.argv[1]
if which == "d8td":
    smi, metal, donor = "[Pt-2](Cl)(Cl)(Cl)Cl", "Pt", "Cl"
    pts = [(1.327,1.327,1.327),(1.327,-1.327,-1.327),(-1.327,1.327,-1.327),(-1.327,-1.327,1.327)]
else:
    smi, metal, donor = "[Zn-2](Cl)(Cl)(Cl)Cl", "Zn", "Cl"
    pts = [(2.3,0,0),(-2.3,0,0),(0,2.3,0),(0,-2.3,0)]
syms = [metal] + [donor]*4
P = np.array([[0,0,0]] + pts, float)
v = FV.run_full(syms, P, smi)
out = {
    "n_hard": v["n_hard"],
    "per_detector": v["per_detector"],
    "registry_has_dcount": any(k == "dcount_polyhedron" for k, *_ in FV._REGISTRY),
    "findings": [
        {"type": f["type"], "where": f["where"], "detail": f["detail"],
         "severity": f["severity"], "hard": f.get("hard"),
         "atoms": sorted(f.get("atoms", []))}
        for f in v["findings"]
    ],
}
print("DCOUNT_CHILD_JSON " + json.dumps(out, sort_keys=True))
'''


def _run_full_in_fresh_process(switch_on: bool, which: str, tmp_path):
    script = tmp_path / "w2_child.py"
    script.write_text(textwrap.dedent(_CHILD), encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = ROOT
    env["WEDDELL_CALIBRATION_DIR"] = str(tmp_path / "no_tables")
    env["WEDDELL_CRYSTAL_DIR"] = str(tmp_path / "no_crystals")
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        env.pop(k, None)
    env["WEDDELL2_DCOUNT_POLY"] = "1" if switch_on else "0"
    res = subprocess.run([PY, str(script), which], env=env, cwd=ROOT,
                         capture_output=True, text=True, timeout=180)
    assert res.returncode == 0, res.stderr
    line = next(l for l in res.stdout.splitlines() if l.startswith("DCOUNT_CHILD_JSON "))
    return json.loads(line[len("DCOUNT_CHILD_JSON "):])


def _without_dcount(v):
    """The verdict with the dcount detector's contribution removed: its finding(s)
    and its per_detector entry.  n_hard is the run_full value minus the dcount
    finding's own contribution (1 when present and hard, 0 otherwise).  The
    process-level ``registry_has_dcount`` flag is dropped -- it is not part of the
    verdict (it is the *reason* the off verdict is the historical one)."""
    dcount_hard = sum(1 for f in v["findings"]
                      if f["type"] == "dcount_polyhedron" and f.get("hard"))
    return {
        "n_hard": v["n_hard"] - dcount_hard,
        "per_detector": {k: n for k, n in v["per_detector"].items()
                         if k != "dcount_polyhedron"},
        "findings": [f for f in v["findings"] if f["type"] != "dcount_polyhedron"],
    }


def _verdict_content(v):
    """The verdict fields that are compared (the process flag is excluded)."""
    return {"n_hard": v["n_hard"], "per_detector": v["per_detector"],
            "findings": v["findings"]}


@pytest.mark.parametrize("which", ["d8td", "d10sp"])
def test_switch_on_adds_exactly_the_dcount_finding(tmp_path, which):
    off = _run_full_in_fresh_process(False, which, tmp_path)
    on = _run_full_in_fresh_process(True, which, tmp_path)

    # OFF: the detector is not even registered -> the registry is unchanged, so the
    # verdict is the historical one (byte-identical by construction).
    assert off["registry_has_dcount"] is False
    assert "dcount_polyhedron" not in off["per_detector"]
    assert all(f["type"] != "dcount_polyhedron" for f in off["findings"])

    # ON: registered, and it contributes exactly one hard dcount_polyhedron finding
    # that names the metal + all four donors.
    assert on["registry_has_dcount"] is True
    dcount = [f for f in on["findings"] if f["type"] == "dcount_polyhedron"]
    assert len(dcount) == 1
    assert dcount[0]["hard"] is True
    assert len(dcount[0]["atoms"]) == 5
    assert on["per_detector"].get("dcount_polyhedron") == 1

    # Purely additive: with the dcount contribution removed, the ON verdict is the
    # OFF verdict -- the switch touches nothing else.
    assert _without_dcount(on) == _verdict_content(off)


@pytest.mark.parametrize("which,expected_state", [
    ("d8td", "d8 Pt(2) CN4 center built TETRAHEDRAL"),
    ("d10sp", "d10 Zn(2) CN4 center built SQUARE PLANAR"),
])
def test_switch_on_finding_wording(tmp_path, which, expected_state):
    on = _run_full_in_fresh_process(True, which, tmp_path)
    dcount = [f for f in on["findings"] if f["type"] == "dcount_polyhedron"]
    assert len(dcount) == 1
    assert expected_state in dcount[0]["detail"]
    assert ("square planar" in dcount[0]["detail"]
            or "tetrahedral" in dcount[0]["detail"])


def test_switch_on_is_silent_on_correct_geometries():
    # a CORRECT geometry (d8 built square planar, or d10 built tetrahedral) gives no
    # dcount finding even when the switch is on -- the detector only sees the wrong class
    from delfin.weddell.detectors import dcount_polyhedron as DCP
    import numpy as _np
    for smi, metal, pts in [
        ("[Pt-2](Cl)(Cl)(Cl)Cl", "Pt",
         [(2.3, 0, 0), (-2.3, 0, 0), (0, 2.3, 0), (0, -2.3, 0)]),       # d8 built SP (correct)
        ("[Zn-2](Cl)(Cl)(Cl)Cl", "Zn",
         [(1.327, 1.327, 1.327), (1.327, -1.327, -1.327),
          (-1.327, 1.327, -1.327), (-1.327, -1.327, 1.327)]),           # d10 built Td (correct)
    ]:
        syms = [metal] + ["Cl"] * 4
        P = _np.array([[0, 0, 0]] + pts, float)
        assert DCP.analyze_dcount_poly(syms, P, smi)["n_flagged"] == 0, (smi, metal)


def test_switch_off_verdict_equals_the_paper_judge(tmp_path, monkeypatch):
    """Off, the verdict on the two defect frames equals what full_verdict as shipped with
    the MANTA/WEDDELL paper produces (tests/fixtures/weddell2_base): the switch-off path
    does not even import the detector."""
    import importlib
    import importlib.util

    import numpy as _np

    monkeypatch.delenv("WEDDELL2_DCOUNT_POLY", raising=False)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)
    from delfin.weddell.detectors import full_verdict as FV
    FV = importlib.reload(FV)
    base_src = os.path.join(ROOT, "tests", "fixtures", "weddell2_base", "full_verdict.py.txt")
    p = tmp_path / "full_verdict_paper_base.py"
    p.write_text(open(base_src, encoding="utf-8").read(), encoding="utf-8")
    spec = importlib.util.spec_from_file_location("fv_paper_base_dcount", p)
    base = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(base)

    def norm(v):
        v = dict(v)
        v["findings"] = sorted(v["findings"], key=lambda f: (f["type"], str(f.get("where", "")),
                                                             str(f.get("atoms", ""))))
        return json.dumps(v, sort_keys=True, default=str)

    t = 1.327
    for smi, metal, pts in [
        ("[Pt-2](Cl)(Cl)(Cl)Cl", "Pt", [(t, t, t), (t, -t, -t), (-t, t, -t), (-t, -t, t)]),
        ("[Zn-2](Cl)(Cl)(Cl)Cl", "Zn", [(2.3, 0, 0), (-2.3, 0, 0), (0, 2.3, 0), (0, -2.3, 0)]),
    ]:
        syms = [metal] + ["Cl"] * 4
        P = _np.array([[0, 0, 0]] + pts, float)
        assert norm(FV.run_full(syms, P, smi)) == norm(base.run_full(syms, P, smi)), smi
    assert "dcount_polyhedron" not in [e[0] for e in FV._REGISTRY]
