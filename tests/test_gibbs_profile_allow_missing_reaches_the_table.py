"""``allow_missing`` gives a profile that the analysis and the export accept.

``build_profile(..., allow_missing=True)`` leaves a state without an energy
out of ``points`` and names it in ``missing``. ``analysis.analyse`` then
looked every pathway state up with ``profile.point`` and raised "profile has
no state", so ``delfin gibbs-profile export --allow-missing`` refused exactly
the case the flag exists for: a run that was cut off (measured on a real
OptTS output with its ``ORCA TERMINATED NORMALLY`` line removed).
"""
from __future__ import annotations

from delfin.gibbs_profile.analysis import analyse
from delfin.gibbs_profile.energies import build_profile
from delfin.gibbs_profile.export import table
from delfin.gibbs_profile.types import (
    Kind, Pathway, Route, SpeciesRecord, State)


def _record(key, g):
    return SpeciesRecord(key=key, path=f"{key}/{key}.out", calc="opt",
                         method="wB97X-D4", basis="def2-SVP", g_eh=g,
                         temperature_k=298.15, formula="C1 H4", charge=0,
                         multiplicity=1, entropy_model="qRRHO",
                         kind=Kind.TS if key == "ts" else Kind.MINIMUM,
                         imag_cm=(-300.0,) if key == "ts" else ())


def _profile():
    records = [_record("a", -40.0), _record("ts", None), _record("b", -40.01)]
    route = Route(title="t", root=".", reference="A",
                  states=(State("A", ("a",), Kind.MINIMUM),
                          State("TS", ("ts",), Kind.TS),
                          State("B", ("b",), Kind.MINIMUM)),
                  pathways=(Pathway("main", ("A", "TS", "B")),),
                  standard_state="1atm")
    return build_profile(route, records, allow_missing=True)


def test_a_missing_state_is_named_and_the_analysis_still_runs():
    profile = analyse(_profile())
    assert profile.missing == ("TS",)
    assert [p.state for p in profile.points] == ["A", "B"]
    assert any("TS" in w and "missing" in w for w in profile.warnings)
    # no span is claimed through a state that has no number
    assert profile.spans == ()


def test_the_table_of_a_profile_with_a_missing_state_is_written():
    rows = table(analyse(_profile()))["rows"]
    assert [r["state"] for r in rows] == ["A", "B"]
