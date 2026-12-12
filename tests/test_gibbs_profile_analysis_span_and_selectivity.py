"""``analysis``: the energetic span and the branch ratios, on known profiles.

Every case here has a span that can be worked out on paper before the code
runs, which is the only way to tell a span from a number that happens to be
positive. The reference case is the published one: Kozuch & Shaik's model
cycle, where a low barrier from a high intermediate is the rate-determining
step and the tallest single barrier is not.

Contract objects are built directly. The analysis is a function of a
:class:`~.types.Profile` and nothing else -- no record, no file -- so a test
that needs a folder to be there is measuring the folder.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Profile, ProfilePoint, Route,
    Selectivity, Span, State,
)


def _profile(energies: dict, pathways, *, units="kcal/mol",
             close_cycle=False, temperature=298.15) -> Profile:
    """A profile from ``{state: dG}``; a value of ``None`` is a hump.

    A state named ``TS...`` is a saddle, everything else a minimum, and a state
    without fragments is one nobody computed -- the same reading
    ``energies.build_profile`` gives them.
    """
    states = []
    points = []
    for name, value in energies.items():
        kind = Kind.TS if name.upper().startswith("TS") else Kind.MINIMUM
        fragments = () if value is None else ("frag-" + name,)
        states.append(State(name, fragments, kind))
        points.append(ProfilePoint(name, kind, value, None, fragments))
    route = Route(title="test", root=".", reference=next(iter(energies)),
                  states=tuple(states),
                  pathways=tuple(Pathway(label, tuple(line))
                                 for label, line in pathways),
                  units=units, close_cycle=close_cycle,
                  temperature_k=temperature)
    return Profile(route=route, points=tuple(points), records=())


# --------------------------------------------------------------------------
# the span

def test_the_span_of_a_known_profile_is_its_largest_rise():
    """Kozuch & Shaik's case: the tallest barrier is not the governing one.

    SM 0, TS1 22, Int1 10, TS2 18: the taller barrier is TS1 (+22 from SM),
    but the slower step is TS2 measured from Int1 is only +8 -- so the span is
    the rise to TS1, 22 kcal/mol, and TDTS/TDI are TS1 and SM.
    """
    profile = _profile({"SM": 0.0, "TS1": 22.0, "Int1": 10.0, "TS2": 18.0,
                        "P": -5.0},
                       [("main", ("SM", "TS1", "Int1", "TS2", "P"))])
    span = gp_analysis.energetic_span(profile, "main")
    assert isinstance(span, Span)
    assert span.delta_e == pytest.approx(22.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "SM")
    assert span.dg_r == pytest.approx(-5.0, abs=1e-9)


def test_a_high_intermediate_makes_the_later_saddle_the_determining_one():
    """The case the span exists for: Int1 far uphill, TS2 the smaller barrier.

    Int1 at +20 and TS2 at +26: the taller *barrier* is still TS1 (22 from
    SM), but from Int1 the rise to TS2 is 26 - 20 = 6 while the route has to
    pay 20 to get to Int1 at all -- the span is TS2 minus SM, 26.
    """
    profile = _profile({"SM": 0.0, "TS1": 22.0, "Int1": 20.0, "TS2": 26.0},
                       [("main", ("SM", "TS1", "Int1", "TS2"))])
    span = gp_analysis.energetic_span(profile, "main")
    assert span.delta_e == pytest.approx(26.0, abs=0.01)
    assert span.tdts == "TS2"
    assert span.tdi == "SM"


def test_a_linear_profile_spans_from_its_intermediate_to_the_later_ts():
    """Int1 is below SM but TS2 is the highest point: the rise is from Int1."""
    profile = _profile({"SM": 0.0, "TS1": 5.0, "Int1": -10.0, "TS2": 12.0},
                       [("main", ("SM", "TS1", "Int1", "TS2"))])
    span = gp_analysis.energetic_span(profile, "main")
    assert span.delta_e == pytest.approx(22.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS2", "Int1")


def test_a_cycle_uses_the_wrap_around_and_the_reaction_free_energy():
    """Closing the cycle: a saddle before the intermediate is reached via dg_r.

    Cycle SM 0 -> TS1 15 -> Int1 10 -> TS2 12 -> SM. dg_r = 0. The step at
    the end of the cycle is reached the long way round, so a barrier of a
    saddle placed early is measured from an intermediate placed late as
    ``G(TS) - G(Int) + dg_r`` -- here 15 - 10 + 0 = 5, which is below the
    plain 15 - 0 = 15, so the span does not change. Give the cycle an uphill
    reaction instead (dg_r > 0) and the wrap-around becomes the largest rise.
    """
    profile = _profile({"SM": 0.0, "TS1": 15.0, "Int1": 10.0, "TS2": 12.0,
                        "P": 8.0},
                       [("cycle", ("SM", "TS1", "Int1", "TS2", "P"))],
                       close_cycle=True)
    span = gp_analysis.energetic_span(profile, "cycle")
    assert span.dg_r == pytest.approx(8.0, abs=1e-9)
    # TS1 from Int1 the long way: 15 - 10 + 8 = 13; TS1 from SM: 15.
    assert span.delta_e == pytest.approx(15.0, abs=0.01)


def test_an_uncomputed_ts_never_enters_the_span():
    """A hump has no energy, so the span is taken over the saddles that have one."""
    profile = _profile({"SM": 0.0, "TS1": None, "Int1": 10.0, "TS2": 18.0},
                       [("main", ("SM", "TS1", "Int1", "TS2"))])
    span = gp_analysis.energetic_span(profile, "main")
    assert span.tdts == "TS2"
    assert span.delta_e == pytest.approx(8.0, abs=0.01)


def test_a_pathway_whose_only_saddle_is_a_hump_gets_a_warning_not_a_number():
    profile = _profile({"SM": 0.0, "TS1": None, "P": -5.0},
                       [("main", ("SM", "TS1", "P"))])
    with pytest.raises(GibbsProfileError) as caught:
        gp_analysis.energetic_span(profile, "main")
    assert "main" in str(caught.value)

    analysed = gp_analysis.analyse(profile)
    assert analysed.spans == ()
    assert any("TS1" in warning and "never computed" in warning
               for warning in analysed.warnings)


def test_the_span_is_reported_in_the_profiles_unit():
    """A kJ/mol profile gives a kJ/mol span: never one figure, two units."""
    kcal = _profile({"SM": 0.0, "TS1": 22.0, "P": -5.0},
                    [("main", ("SM", "TS1", "P"))])
    kj = _profile({"SM": 0.0, "TS1": 22.0 * 4.184, "P": -5.0 * 4.184},
                  [("main", ("SM", "TS1", "P"))], units="kJ/mol")
    assert gp_analysis.energetic_span(kj, "main").delta_e == pytest.approx(
        22.0 * 4.184, abs=1e-6)
    assert gp_analysis.energetic_span(kcal, "main").delta_e == pytest.approx(
        22.0, abs=1e-6)


def test_a_pathway_without_saddles_has_no_span():
    profile = _profile({"SM": 0.0, "P": -5.0}, [("main", ("SM", "P"))])
    with pytest.raises(GibbsProfileError) as caught:
        gp_analysis.energetic_span(profile, "main")
    assert "saddle" in str(caught.value)


def test_an_unknown_pathway_is_named():
    profile = _profile({"SM": 0.0, "TS1": 22.0},
                       [("main", ("SM", "TS1"))])
    with pytest.raises(GibbsProfileError) as caught:
        gp_analysis.energetic_span(profile, "nope")
    assert "nope" in str(caught.value)


def test_analyse_fills_in_spans_and_selectivities_on_a_real_branching_profile():
    """The whole analysis on one profile, in the unit of that profile."""
    profile = _profile(
        {"SM": 0.0, "TS-1": 5.0, "Int-1": -10.0,
         "TS-2-E": 4.0, "TS-2-Z": 6.0, "PROD": -20.0},
        [("E", ("SM", "TS-1", "Int-1", "TS-2-E", "PROD")),
         ("Z", ("SM", "TS-1", "Int-1", "TS-2-Z", "PROD"))])
    analysed = gp_analysis.analyse(profile)
    spans = {span.pathway: span for span in analysed.spans}
    assert set(spans) == {"E", "Z"}
    # Both lines rise from Int-1 (-10) to their own TS-2; the higher saddle
    # governs its own line, and the span is measured from the intermediate.
    assert spans["E"].delta_e == pytest.approx(14.0, abs=0.01)
    assert spans["Z"].delta_e == pytest.approx(16.0, abs=0.01)
    assert spans["Z"].tdts == "TS-2-Z"
    assert spans["Z"].tdi == "Int-1"
    [row] = analysed.selectivities
    assert row.branch_point == "Int-1"
    assert row.share[0] == pytest.approx(0.967, abs=1e-3)
    # The original profile is not modified: analyse returns a new one.
    assert profile.spans == () and profile.selectivities == ()


def test_analyse_keeps_the_profiles_own_warnings():
    """A warning discovery raised is not dropped by the analysis."""
    from dataclasses import replace
    profile = _profile({"SM": 0.0, "TS-1": 22.0, "P": -5.0},
                       [("main", ("SM", "TS-1", "P"))])
    profile = replace(profile, warnings=("mixed methods",))
    assert "mixed methods" in gp_analysis.analyse(profile).warnings
