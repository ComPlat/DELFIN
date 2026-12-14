"""One standard-state policy: 1 M by default, never on electronic energies.

* ``propose`` writes ``standard_state: 1M``, the default of ``Route`` and of
  the YAML reader (it wrote ``1atm``, so a proposed route and a hand-written
  one priced the same states differently).
* ``energy: electronic`` with ``1M`` is refused: the 1 atm -> 1 M term is
  ``RT ln 24.46``, a free-energy correction; on electronic energies it shifted
  dE by -1.894 kcal/mol per molecule lost. An electronic route read from YAML
  without a standard state gets ``1atm`` (no correction), not the refusal.
* The export's provenance names the correction it applied: direction and
  unit in the column header, the value per state, the temperature.

Records are synthetic (invented energies, no ORCA output).
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile.energies import build_profile
from delfin.gibbs_profile.export import provenance
from delfin.gibbs_profile.route import propose_route
from delfin.gibbs_profile.types import (
    SCHEMA, GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State,
    standard_state_shift_kcal,
)


def _record(key, g, kind=Kind.MINIMUM, e=None, formula="C1 H4"):
    # keys carry the SM / PROD folder hints propose orders by
    return SpeciesRecord(key=key, path=f"{key}.out", program="ORCA",
                         calc="opt", g_eh=g, e_eh=e, formula=formula,
                         charge=0, multiplicity=1, kind=kind,
                         method="wB97X-D4", temperature_k=298.15)


def _route(**kw):
    return Route(title="t", root=".", reference="A",
                 states=(State("A", ("a",), Kind.MINIMUM),
                         State("B", ("b",), Kind.MINIMUM)),
                 pathways=(Pathway("m", ("A", "B")),), **kw)


def test_propose_writes_the_default_standard_state():
    records = [_record("SM/a", -40.5), _record("PROD/b", -40.49)]
    route = propose_route(records)
    assert route.standard_state == "1M"
    assert Route.from_dict({**route.to_dict()}).standard_state == "1M"


def test_an_electronic_route_with_a_1m_correction_is_refused():
    records = [_record("a", -40.5, e=-40.6), _record("b", -40.49, e=-40.58)]
    with pytest.raises(GibbsProfileError, match="electronic.*1M"):
        build_profile(_route(energy="electronic", standard_state="1M"),
                      records)


def test_an_electronic_route_without_a_standard_state_applies_none():
    d = _route(energy="electronic").to_dict()
    del d["standard_state"]
    route = Route.from_dict(d)
    assert route.schema == SCHEMA
    assert route.standard_state == "1atm"
    records = [_record("a", -40.5, e=-40.6), _record("b", -40.49, e=-40.58)]
    profile = build_profile(route, records)
    assert profile.point("B").dg_kcal == pytest.approx(
        0.02 * 627.5094740630558)


def test_the_provenance_names_value_temperature_and_direction():
    # B has two fragments, the reference one: B carries one shift
    records = [_record("a", -81.0, formula="C2 H8"), _record("b1", -40.5),
               _record("b2", -40.49)]
    route = Route(title="t", root=".", reference="A",
                  states=(State("A", ("a",), Kind.MINIMUM),
                          State("B", ("b1", "b2"), Kind.MINIMUM)),
                  pathways=(Pathway("m", ("A", "B")),), standard_state="1M")
    table = provenance(build_profile(route, records))
    labels = {c["id"]: c["label"] for c in table["columns"]}
    assert labels["shift"] == "1 atm -> 1 M shift (kcal/mol)"
    row = {r["state"]: r["values"] for r in table["rows"]}["B"]
    assert row["standard_state"] == "1 M"
    assert row["shift"] == pytest.approx(standard_state_shift_kcal(298.15),
                                         abs=1e-6)
    assert row["temperature"] == pytest.approx(298.15)
