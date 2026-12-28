"""The hump guard inspects the states the span actually travels.

An uncomputed saddle (a hump) splits a pathway: no span may run across it.
For a closed cycle a saddle placed *before* the intermediate is reached the
long way round -- intermediate -> end of the line -> start -> saddle -- and
the span is ``G(TDTS) - G(TDI) + dG_r`` (Kozuch & Shaik, Acc. Chem. Res.
2011, 44, 101). That wrap-around arc is the complement of the direct arc
between the two positions, so the guard must check the wrap-around arc.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, State,
)


def _profile(energies: dict, line, *, close_cycle: bool,
             closed_like_build_profile: bool = False) -> Profile:
    """A one-pathway profile from ``{state: dG}``; ``None`` marks a hump."""
    states, points = [], []
    for name, value in energies.items():
        kind = Kind.TS if name.upper().startswith("TS") else Kind.MINIMUM
        fragments = () if value is None else ("frag-" + name,)
        states.append(State(name, fragments, kind))
        points.append(ProfilePoint(name, kind, value, None, fragments))
    route = Route(title="test", root=".", reference=next(iter(energies)),
                  states=tuple(states), pathways=(Pathway("L", tuple(line)),),
                  units="kcal/mol", close_cycle=close_cycle,
                  temperature_k=298.15)
    if closed_like_build_profile:
        # the shape build_profile hands on: the reference appended to close
        route = gp_energies._close_cycles(route)
    return Profile(route=route, points=tuple(points), records=())


# A 0 -> TS1 30 -> B 5 -> C 10 -> TS3 (hump). dG_r = C - A = 10.
_HUMP_AT_END = {"A": 0.0, "TS1": 30.0, "B": 5.0, "C": 10.0, "TS3": None}
_HUMP_AT_END_LINE = ("A", "TS1", "B", "C", "TS3")


def test_exergonic_cycle_in_build_profile_shape_skips_the_hump():
    """A 0, TS1 20, B -15, TS2 hump, C -8; dG_r = C - A = -8.

    The line is closed the way build_profile closes it: one turnover, ending
    on catalyst + product C (decided 27.12.2026), with the cycle closed by
    the span through dG_r. B -> TS1 round the cycle crosses TS2, so it is no
    span; the old guard checked the direct arc B..TS1 (empty) and reported
    20 - (-15) - 8 = 27 (35 while dG_r still read 0). C -> A -> TS1 misses
    the hump: 20 - (-8) - 8 = 20, the same as A -> TS1 -- C is A of the next
    turnover -- so the span is 20 with TS1 and A (Kozuch & Shaik).
    """
    profile = _profile({"A": 0.0, "TS1": 20.0, "B": -15.0, "TS2": None,
                        "C": -8.0},
                       ("A", "TS1", "B", "TS2", "C"), close_cycle=True,
                       closed_like_build_profile=True)
    assert profile.route.pathways[0].states == ("A", "TS1", "B", "TS2", "C")
    span = gp_analysis.energetic_span(profile, "L")
    assert span.dg_r == pytest.approx(-8.0, abs=1e-9)
    assert span.delta_e == pytest.approx(20.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "A")


def test_closed_cycle_never_spans_round_the_cycle_through_a_hump():
    """B -> TS1 round the cycle crosses TS3, which nobody computed.

    The old guard checked the direct arc B..TS1 (empty) and reported
    30 - 5 + 10 = 35 through the hump. The only rise over computed states
    is A -> TS1, 30.
    """
    profile = _profile(_HUMP_AT_END, _HUMP_AT_END_LINE, close_cycle=True)
    span = gp_analysis.energetic_span(profile, "L")
    assert span.delta_e == pytest.approx(30.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "A")
    analysed = gp_analysis.analyse(profile)
    assert [round(s.delta_e, 2) for s in analysed.spans] == [30.0]


def test_closed_cycle_keeps_a_wrap_around_span_that_misses_the_hump():
    """C -> TS1 round the cycle (C -> D -> A -> TS1) never meets TS2.

    A 0, TS1 10, Int 2, TS2 hump, C 1, D 6; dG_r = D - A = 6. The span from
    C to the next turnover's TS1 is 10 - 1 + 6 = 15. The old guard checked
    the direct arc TS1..C, met TS2 and dropped the pair, and instead took
    Int -> TS1 round the cycle through TS2 (10 - 2 + 6 = 14).
    """
    profile = _profile({"A": 0.0, "TS1": 10.0, "Int": 2.0, "TS2": None,
                        "C": 1.0, "D": 6.0},
                       ("A", "TS1", "Int", "TS2", "C", "D"), close_cycle=True)
    span = gp_analysis.energetic_span(profile, "L")
    assert span.dg_r == pytest.approx(6.0, abs=1e-9)
    assert span.delta_e == pytest.approx(15.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "C")


def test_closed_cycle_checks_the_start_of_the_line_too():
    """The wrap-around arc includes the states from the start to the saddle.

    A 0, TS0 hump, B 2, TS1 12, C 1, D 4; dG_r = 4. C -> TS1 and D -> TS1
    round the cycle both cross TS0, so the only span is B -> TS1, 10 --
    not C -> TS1 at 12 - 1 + 4 = 15.
    """
    profile = _profile({"A": 0.0, "TS0": None, "B": 2.0, "TS1": 12.0,
                        "C": 1.0, "D": 4.0},
                       ("A", "TS0", "B", "TS1", "C", "D"), close_cycle=True)
    span = gp_analysis.energetic_span(profile, "L")
    assert span.delta_e == pytest.approx(10.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "B")


def test_open_pathway_is_unchanged_by_the_cycle_arc():
    """Without closing the cycle only forward pairs count: A -> TS1, 30.

    The open branch never takes the wrap-around arc, so this case reads the
    same before and after the change; it pins that the fix stays on the
    cycle branch.
    """
    profile = _profile(_HUMP_AT_END, _HUMP_AT_END_LINE, close_cycle=False)
    span = gp_analysis.energetic_span(profile, "L")
    assert span.delta_e == pytest.approx(30.0, abs=0.01)
    assert (span.tdts, span.tdi) == ("TS1", "A")
    # and a forward pair across a hump is still dropped
    gap = _profile({"A": 0.0, "TS1": None, "B": 5.0, "TS2": 20.0},
                   ("A", "TS1", "B", "TS2"), close_cycle=False)
    span = gp_analysis.energetic_span(gap, "L")
    assert (span.tdts, span.tdi, round(span.delta_e, 2)) == ("TS2", "B", 15.0)
