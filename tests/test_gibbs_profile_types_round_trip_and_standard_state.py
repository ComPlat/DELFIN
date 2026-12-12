"""The Gibbs-profile contract: what is written can be read back unchanged,
and the 1 atm -> 1 M shift is the textbook value.

A profile is handed between four modules and stored as JSON next to a
route file; a field that does not survive the round trip is a number that
changes between the person's check and the figure.
"""
from __future__ import annotations

import json

import pytest

from delfin.gibbs_profile.types import (
    SCHEMA, GibbsProfileError, Kind, Pathway, Profile, ProfilePoint, Route,
    SpeciesRecord, State, standard_state_shift_kcal,
)


def _route() -> Route:
    return Route(
        title="A + B -> C", root=".", reference="SM",
        states=(State("SM", ("a", "b")),
                State("TS1", (), Kind.TS),
                State("P", ("c",))),
        pathways=(Pathway("main", ("SM", "TS1", "P")),),
        standard_state="1M")


def test_a_route_survives_json():
    route = _route()
    assert Route.from_dict(json.loads(json.dumps(route.to_dict()))) == route


def test_a_profile_survives_json():
    profile = Profile(
        route=_route(),
        points=(ProfilePoint("SM", Kind.MINIMUM, 0.0, -2.0, ("a", "b")),
                ProfilePoint("TS1", Kind.TS, None, None, ()),
                ProfilePoint("P", Kind.MINIMUM, -5.25, -2.008, ("c",),
                             ("small imaginary mode -22.4 cm^-1",))),
        records=(SpeciesRecord("a", "a/a.out", g_eh=-1.0,
                               imag_cm=(-22.4,), kind=Kind.MINIMUM,
                               imag_mode=(0.1, 0.0, -0.2)),),
        missing=(), warnings=("mixed methods",))
    assert Profile.from_dict(json.loads(json.dumps(profile.to_dict()))) == profile


def test_an_uncomputed_transition_state_has_no_fragments():
    assert not _route().state("TS1").computed
    assert _route().state("SM").computed


def test_a_foreign_schema_is_refused():
    raw = _route().to_dict()
    raw["schema"] = "something-else/9"
    with pytest.raises(GibbsProfileError):
        Route.from_dict(raw)
    assert SCHEMA in str(_route().to_dict())


def test_an_unknown_standard_state_is_refused():
    raw = _route().to_dict()
    raw["standard_state"] = "1bar"
    with pytest.raises(GibbsProfileError):
        Route.from_dict(raw)


def test_the_one_molar_shift_is_1_894_kcal_at_room_temperature():
    # RT ln(24.46) at 298.15 K, the value every textbook quotes as 1.89.
    assert standard_state_shift_kcal(298.15) == pytest.approx(1.8943, abs=1e-3)
    assert standard_state_shift_kcal(373.15) > standard_state_shift_kcal(298.15)


def test_composite_concentrations_cycle_and_analysis_survive_json():
    from delfin.gibbs_profile.types import Selectivity, Span
    route = Route(
        title="cycle", root=".", reference="SM",
        states=(State("SM", ("a", "w")), State("P", ("c",))),
        pathways=(Pathway("main", ("SM", "P")),),
        energy="composite", units="kJ/mol", close_cycle=True,
        single_points={"a": "a_sp", "w": "w_sp", "c": "c_sp"},
        concentrations={"w": 55.5})
    profile = Profile(
        route=route, points=(),
        records=(SpeciesRecord("a", "a.out", calc="opt",
                               xyz="1\n\nH 0 0 0\n", sha256="00ff"),),
        spans=(Span("main", "TS1", "SM", 12.3, -4.0),),
        selectivities=(Selectivity("Int1", ("TS2a", "TS2b"),
                                   (0.0, 2.0), (0.97, 0.03)),),
        delfin_version="0.0")
    assert Profile.from_dict(json.loads(json.dumps(profile.to_dict()))) == profile


def test_water_as_reactant_costs_rt_ln_55_5():
    from delfin.gibbs_profile.types import concentration_shift_kcal
    assert concentration_shift_kcal(298.15, 55.5) == pytest.approx(2.38, abs=5e-3)
    assert concentration_shift_kcal(298.15, 1.0) == 0.0


def test_an_unknown_unit_is_refused():
    raw = _route().to_dict()
    raw["units"] = "eV"
    with pytest.raises(GibbsProfileError):
        Route.from_dict(raw)
