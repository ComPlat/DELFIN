"""SORT FRAMES' energy choice: WEDDELL only by default, the funnel's energy head when chosen.

The panel passes its choice (method, mode) and the submit form's q and M to
``run_check``; the energies of the first clean frames come from
:mod:`delfin.workflows.selection_energy` and ``order_by_realism`` puts those
frames in energy order, every other frame keeping its realism place.  Without a
choice nothing changes: no ``energy`` key, the realism order as before.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
import selection_energy_case as case  # noqa: E402

from delfin.dashboard import weddell_check as wc  # noqa: E402
from delfin.dashboard import weddell_run  # noqa: E402
from delfin.workflows import selection_energy as se  # noqa: E402


def _sort_case_xyz():
    blocks = []
    for i in sorted(case.FRAMES):
        rows = case.energy_case_coords(i)
        blocks.append(f"{len(rows)}\nframe {i}\n" + "\n".join(rows))
    return "\n".join(blocks) + "\n"


def _sort_case_frames():
    """The judge's frame records of the case, in the order they were built."""
    out = []
    for i in sorted(case.FRAMES):
        reading = dict(case.JUDGE[i])
        out.append({"index": i, "label": f"frame {i}", **reading})
    return out


def _fake_judge_xyz(text, smiles, *, mode="full", **_kw):
    return {"frames": _sort_case_frames(), "notes": []} if mode == "full" else None


def test_without_a_choice_the_order_and_the_answer_are_unchanged(monkeypatch):
    monkeypatch.setattr(wc._wj, "judge_xyz", _fake_judge_xyz)

    def _no_energy(*_a, **_k):
        raise AssertionError("an energy was computed without a choice")
    monkeypatch.setattr(se, "selection_frame_energy", _no_energy)
    frames = _sort_case_frames()
    assert wc.order_by_realism(frames) == wc.order_by_realism(frames, None) \
        == wc.order_by_realism(frames, {})
    for energy in (None, {"method": "none", "mode": "sp"}):
        out = wc.run_check(_sort_case_xyz(), scope="all", energy=energy)
        assert "energy" not in out
    assert weddell_run.sort_energy_request("all", ("none", "sp"), 0, 1) is None
    assert weddell_run.sort_energy_request("shown", ("gfn2", "sp"), 0, 1) is None


def test_the_panels_choice_and_the_forms_q_and_m_reach_the_energy(monkeypatch):
    monkeypatch.setattr(wc._wj, "judge_xyz", _fake_judge_xyz)
    calls = []
    monkeypatch.setattr(se, "selection_frame_energy",
                        case.energy_case_stub(calls, by_mult={3: case.ENERGY_M1}))
    request = weddell_run.sort_energy_request("all", ("gfn2", "opt"), 2, 3)
    assert request == {"method": "gfn2", "mode": "opt", "charge": 2, "multiplicity": 3}
    out = wc.run_check(_sort_case_xyz(), scope="all", energy=request)
    assert {(c["method"], c["mode"], c["charge"], c["multiplicity"]) for c in calls} \
        == {("gfn2", "opt", 2, 3)}
    record = out["energy"]
    assert record["multiplicity_assumed"] is False
    assert record["multiplicity_source"] == "the submit form's q and M"
    realism = wc.order_by_realism(out["full"]["frames"])
    ordered = wc.order_by_realism(out["full"]["frames"], record)
    clean = [k for k in realism if k not in (3, 4)]
    assert ordered[:len(clean)] == sorted(clean, key=lambda k: case.ENERGY_M1[k])
    assert ordered[len(clean):] == [k for k in realism if k in (3, 4)], \
        "hard and unjudged frames keep their realism place behind the clean ones"
    may_sort, said = weddell_run.sort_verdict(out)
    assert may_sort and "GFN2 energy after a held-shell relaxation" in said and "M 3" in said


def test_the_editor_wires_the_choice_to_sort_frames():
    """The SORT FRAMES press passes the dropdown and the GFN q / M boxes to the
    judge run, and orders by what came back (structure_editor.build)."""
    from editor_source import EDITOR_SOURCE
    assert "weddell_sort_energy = _weddell_run.sort_energy_widget()" in EDITOR_SOURCE
    assert ("energy=_weddell_run.sort_energy_request(\n                        scope, "
            "weddell_sort_energy, submit_gfn_charge.value, submit_gfn_mult.value)") \
        in EDITOR_SOURCE
    assert "_weddell_check.order_by_realism(frames, result.get('energy'))" in EDITOR_SOURCE
