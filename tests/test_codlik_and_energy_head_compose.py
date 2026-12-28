"""The COD coordinate likelihood and the energy head (SELECTION_ENERGY) compose.

When the judge scored the frames with ``WEDDELL2_COD_LIKELIHOOD=1`` and the
energy head is on, the selection orders by WEDDELL with the likelihood, keeps
the likelihood's floor, and then puts the first K clean frames in energy order:
the energy head still sees only clean frames, the hard and unjudged frames stay
behind, and both report notes are written.  The case is
``tests/selection_energy_case.py`` with a likelihood score on frame 0.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
import selection_energy_case as case  # noqa: E402

from delfin.workflows import selection as sel  # noqa: E402
from delfin.workflows import selection_energy as se  # noqa: E402

#: frame 0 (first in WEDDELL's plain order) is the most surprising to the COD table
_CODLIK = {0: 5.0, 1: 0.0, 2: 0.0, 3: 0.0, 5: 0.0}


def _codlik_judge(cands, _smiles):
    for cand in cands:
        cand.judge = dict(case.JUDGE[cand.index])
        if cand.index in _CODLIK:
            cand.judge["cod_coord_score"] = _CODLIK[cand.index]


def _run(tmp_path, monkeypatch, calls, **energy):
    monkeypatch.setattr(se, "selection_frame_energy", case.energy_case_stub(calls))
    ctx = se.EnergyContext(charge=0, multiplicities=(1,), first=1, source="test",
                           assumed=False)
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(**energy),
                               workdir=tmp_path / "SELECT", judge=_codlik_judge,
                               notes=["constructed case"], energy_context=ctx)
    report = json.loads(result.report_path.read_text(encoding="utf-8"))
    return [row["index"] for row in report["frames"]], report


def test_the_likelihood_alone_moves_the_surprising_frame_back(tmp_path, monkeypatch):
    order, report = _run(tmp_path, monkeypatch, None)
    assert order.index(0) > order.index(1), "the likelihood orders frame 0 behind frame 1"
    assert order[-2:] == [3, 4], "the judged hard frame, then the unjudged frame, stay last (PR 1584)"
    assert any(n.startswith("COD coordinate likelihood") for n in report["notes"])
    assert "selection_energy" not in report


def test_with_the_energy_head_the_clean_frames_go_in_energy_order(tmp_path, monkeypatch):
    calls = []
    order, report = _run(tmp_path, monkeypatch, calls, energy_method="gfn2")
    assert order == case.ENERGY_ORDER_M1
    assert {c["index"] for c in calls} == {0, 1, 2, 5}, "only clean frames get an energy"
    notes = report["notes"]
    assert any(n.startswith("COD coordinate likelihood") for n in notes)
    assert any(n.startswith("SELECTION_ENERGY=gfn2") for n in notes)
    assert report["selection_energy"]["applied"]


def test_the_energy_head_takes_its_k_frames_from_the_likelihood_order(tmp_path, monkeypatch):
    calls = []
    order, _ = _run(tmp_path, monkeypatch, calls, energy_method="gfn2", energy_k=2)
    moved = {c["index"] for c in calls}
    assert len(moved) == 2 and moved <= {0, 1, 2, 5}
    assert 0 not in moved, "the likelihood put frame 0 behind two clean frames"
    assert order[:2] == sorted(moved, key=lambda i: case.ENERGY_M1[i])
    assert order[-2:] == [3, 4]
