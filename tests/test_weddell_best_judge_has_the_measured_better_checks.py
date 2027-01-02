"""The best WEDDELL judge is the paper's judge plus the checks measured better since.

``best_2026_12`` (delfin/weddell/configs/best_2026_12.env) is ``paper_2026`` and
exactly ten switches more: the d-electron count against the CN4 polyhedron
(``WEDDELL2_DCOUNT_POLY``), methyl groups from the SMILES graph
(``WEDDELL_METHYL_BY_GRAPH``), one bond graph per frame shared by the checks
(``WEDDELL2_FAST_PREFILTER``, same verdicts, faster), plane fits that do not
depend on the frame's orientation (``WEDDELL2_ORIENT_INVARIANT``), the readings a chemist
makes before calling a real structure broken (``WEDDELL2_FALSEALARM2``), the stereo check
reading the frame through its bond graph (``WEDDELL_STEREO_GRAPHMAP``), the
metal-ligand, rest, torsion, angle and hydrogen statistics of the detectors read from the
shipped COD table (``WEDDELL_COD_RECAL=ml,rest,torsion,angle,h``), the nitrogen
pyramidality ceiling of the N's chemical class (``WEDDELL2_SP2N``), the per-coordinate
COD crystal likelihood that orders frames after the hard verdict (``WEDDELL2_COD_LIKELIHOOD``,
with the shipped COD table; it adds no hard finding), and hydrides counted as donors in the
decoordination check (``WEDDELL2_HYDRIDE_DONOR``, the user's decision of 27.12.2026), and the
terminal-hydride axis (``WEDDELL2_TERMINAL_HYDRIDE``): on in the package by the user's decision of
02.01.2027, opted out of in ``paper_2026``, so named here to turn it back on.
``best_config()`` names it, so the dashboard and the agent's ``weddell_judge``
tool run it.  The two checks measured NOT better stay out of it.  The package
defaults stay off (the terminal-hydride axis aside): an unconfigured run is the paper's judge.
"""
from __future__ import annotations

import importlib
import os

from delfin.common import weddell_judge as wj

_ADDED = {"WEDDELL2_DCOUNT_POLY": "1", "WEDDELL_METHYL_BY_GRAPH": "1",
          "WEDDELL2_FAST_PREFILTER": "1", "WEDDELL2_ORIENT_INVARIANT": "1",
          "WEDDELL2_FALSEALARM2": "1", "WEDDELL_STEREO_GRAPHMAP": "1",
          "WEDDELL_COD_RECAL": "ml,rest,torsion,angle,h",
          "WEDDELL2_SP2N": "1", "WEDDELL2_COD_LIKELIHOOD": "1",
          "WEDDELL2_HYDRIDE_DONOR": "1"}
# on in the package, opted out of in paper_2026, turned back on in the best judge
_TURNED_BACK_ON = {"WEDDELL2_TERMINAL_HYDRIDE": "1"}


def test_best_config_names_best_2026_12():
    assert wj.best_config() == "best_2026_12"
    assert wj.resolve_config("best") == "best_2026_12"
    assert "best_2026_12" in wj.CONFIGS


def test_best_2026_12_is_paper_2026_plus_exactly_the_measured_switches():
    paper = wj.config_env("paper_2026")
    best = wj.config_env("best_2026_12")
    assert paper["WEDDELL2_TERMINAL_HYDRIDE"] == "0"
    assert best == {**paper, **_ADDED, **_TURNED_BACK_ON}
    assert set(best) - set(paper) == set(_ADDED)
    assert wj.config_env("best") == best


def test_the_checks_measured_not_better_are_not_in_the_best_judge():
    best = wj.config_env("best")
    for name in ("WEDDELL2_LIGAND_IDENTITY", "WEDDELL_ML_RA"):
        assert name not in best, name


def test_the_package_defaults_keep_every_added_switch_off(monkeypatch):
    for name in _ADDED:
        monkeypatch.delenv(name, raising=False)
    from delfin.weddell.detectors import full_verdict as FV
    FV = importlib.reload(FV)
    try:
        assert "dcount_polyhedron" not in [e[0] for e in FV._REGISTRY]
        from delfin.weddell.detectors import find_methyl_angle_quality as MQ
        assert os.environ.get(MQ.METHYL_BY_GRAPH_SWITCH, "0") != "1"
        import delfin.manta._bond_decollapse as bd
        assert not bd._bond_graph_memo_on()
        assert os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") != "1"
        from delfin.weddell.detectors import falsealarm2 as FA2
        assert not FA2.fa2_on()
        from delfin.weddell.detectors import n_environment as NENV
        assert not NENV.sp2n_on()
        from delfin.weddell.detectors import cod_coord_likelihood as CL
        assert not CL.switch_on()
        assert "cod_coord_likelihood" not in [e[0] for e in FV._REGISTRY]
        from delfin.weddell.detectors import stereo_consistency as SC
        assert not SC.stereo_graphmap_enabled()
        from delfin.weddell.detectors import _cod_recal as CR
        assert CR.recal_families() == frozenset()
        # read at call time: off, a homoleptic hydride centre is still
        # called decoordinated (the paper's reading)
        import numpy as np
        from delfin.weddell.detectors import whole_system_anomaly as WSA
        P = np.array([[0.0, 0.0, 0.0], [1.55, 0, 0], [-1.55, 0, 0], [0, 1.55, 0],
                      [0, -1.55, 0], [0, 0, 1.55], [0, 0, -1.55]])
        rec = WSA.whole_system_realism(["Fe"] + ["H"] * 6, P, top=20)
        assert any(a["type"] == "decoord" for a in rec["worst_anomalies"])
    finally:
        importlib.reload(FV)


def test_the_best_judge_reaches_the_child_with_every_added_switch(monkeypatch):
    seen = {}

    def fake_child(request, env, timeout, **_kw):
        seen["env"] = env
        return [{"findings": []}], None

    monkeypatch.setattr(wj, "_run_judge_child", fake_child)
    for name in _ADDED:
        monkeypatch.delenv(name, raising=False)
    wj.judge_xyz("3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n", "O", config="best")
    for name, value in _ADDED.items():
        assert seen["env"][name] == value
        assert name not in os.environ       # the configuration reaches the child only
