"""``analysis.selectivities``: branch ratios only where branches really compete.

A selectivity is a ratio of rates that start from the same state. Everything
here is a case where that condition is violated in a way a figure would hide:
two saddles reached from different intermediates look like a branch once they
are drawn in one column, and one saddle with no energy has no share at all.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile.types import (
    R_KCAL, Kind, Pathway, Profile, ProfilePoint, Route, State)


def _profile(energies: dict, pathways, *, temperature=298.15) -> Profile:
    states, points = [], []
    for name, value in energies.items():
        kind = Kind.TS if name.upper().startswith("TS") else Kind.MINIMUM
        fragments = () if value is None else ("frag-" + name,)
        states.append(State(name, fragments, kind))
        points.append(ProfilePoint(name, kind, value, None, fragments))
    route = Route(title="test", root=".", reference=next(iter(energies)),
                  states=tuple(states),
                  pathways=tuple(Pathway(label, tuple(line))
                                 for label, line in pathways),
                  temperature_k=temperature)
    return Profile(route=route, points=tuple(points), records=())


def _branching(temperature=298.15, ddg=2.0) -> Profile:
    """Int1 branches to TS-2-E and TS-2-Z, the second *ddg* above the first."""
    return _profile(
        {"SM": 0.0, "TS-1": 5.0, "Int-1": -10.0,
         "TS-2-E": 4.0, "TS-2-Z": 4.0 + ddg, "PROD": -20.0},
        [("E", ("SM", "TS-1", "Int-1", "TS-2-E", "PROD")),
         ("Z", ("SM", "TS-1", "Int-1", "TS-2-Z", "PROD"))],
        temperature=temperature)


def test_two_saddles_two_kcal_apart_give_the_published_97_to_3_split():
    """The number the package promises: 0.967 / 0.033 at 298.15 K.

    exp(-2/(R*298.15)) with R = 1.987 cal/(mol K) is 0.0342, so the shares are
    1/1.0342 = 0.9669 and 0.0331 -- a 29:1 ratio, which is what a chemist reads
    off a 2 kcal/mol difference.
    """
    rows = gp_analysis.selectivities(_branching(ddg=2.0))
    assert len(rows) == 1
    row = rows[0]
    assert row.branch_point == "Int-1"
    assert row.states == ("TS-2-E", "TS-2-Z")
    assert row.ddg == pytest.approx((0.0, 2.0), abs=1e-9)
    assert row.share[0] == pytest.approx(0.967, abs=1e-3)
    assert row.share[1] == pytest.approx(0.033, abs=1e-3)
    assert sum(row.share) == pytest.approx(1.0, abs=1e-12)


def test_the_ratio_moves_with_the_temperature():
    """At 400 K the same 2 kcal/mol is a smaller ratio: RT is bigger."""
    cold = gp_analysis.selectivities(_branching(temperature=298.15))[0]
    warm = gp_analysis.selectivities(_branching(temperature=400.0))[0]
    assert warm.ddg == cold.ddg
    assert warm.share[1] > cold.share[1]


def test_three_competing_saddles_are_ranked_and_normalised():
    profile = _profile(
        {"SM": 0.0, "Int-1": -10.0, "TS-A": 0.0, "TS-B": 1.0, "TS-C": 2.0,
         "P-A": -20.0, "P-B": -20.0, "P-C": -20.0},
        [("A", ("SM", "Int-1", "TS-A", "P-A")),
         ("B", ("SM", "Int-1", "TS-B", "P-B")),
         ("C", ("SM", "Int-1", "TS-C", "P-C"))])
    rows = gp_analysis.selectivities(profile)
    assert len(rows) == 1
    row = rows[0]
    assert row.states == ("TS-A", "TS-B", "TS-C")
    assert row.ddg == pytest.approx((0.0, 1.0, 2.0), abs=1e-9)
    assert sum(row.share) == pytest.approx(1.0, abs=1e-12)
    assert row.share[0] > row.share[1] > row.share[2]


def test_saddles_that_do_not_share_a_state_give_no_ratio():
    """Two routes from different educts are two reactions, not two branches."""
    profile = _profile(
        {"SM-A": 0.0, "TS-2-E": 4.0, "P-A": -20.0,
         "SM-B": 0.0, "TS-2-Z": 6.0, "P-B": -20.0},
        [("E", ("SM-A", "TS-2-E", "P-A")),
         ("Z", ("SM-B", "TS-2-Z", "P-B"))])
    assert gp_analysis.selectivities(profile) == []


def test_one_saddle_alone_is_not_a_selectivity():
    profile = _profile({"SM": 0.0, "TS-1": 5.0, "P": -10.0},
                       [("main", ("SM", "TS-1", "P"))])
    assert gp_analysis.selectivities(profile) == []


def test_an_uncomputed_saddle_cannot_compete():
    """A hump has no energy, so the ratio is over the saddles that have one.

    With only one priced saddle left there is no ratio at all -- reporting
    "0.5 / 0.5" for a saddle nobody computed would be a prediction about a
    calculation that was never run.
    """
    profile = _profile(
        {"SM": 0.0, "Int-1": -10.0, "TS-2-E": 4.0, "TS-2-Z": None,
         "PROD": -20.0},
        [("E", ("SM", "Int-1", "TS-2-E", "PROD")),
         ("Z", ("SM", "Int-1", "TS-2-Z", "PROD"))])
    assert gp_analysis.selectivities(profile) == []


def test_the_branch_point_is_the_state_the_branches_leave():
    """Not the educt: the shared state just before the first competing saddle."""
    rows = gp_analysis.selectivities(_branching())
    assert rows[0].branch_point == "Int-1"
    profile = _profile({"SM": 0.0, "Int-1": -10.0, "Int-2": -12.0,
                        "TS-2-E": 4.0, "TS-2-Z": 5.0, "PROD": -20.0},
                       [("E", ("SM", "Int-1", "Int-2", "TS-2-E", "PROD")),
                        ("Z", ("SM", "Int-1", "Int-2", "TS-2-Z", "PROD"))])
    assert gp_analysis.selectivities(profile)[0].branch_point == "Int-2"


def test_boltzmann_shares_are_the_textbook_numbers():
    """Checked against the closed form, not against the code's own output."""
    import math
    shares = gp_analysis.boltzmann_shares([0.0, 2.0], 298.15)
    # The project's own constant, from the shared contract: 8.314462618/4184
    # carries nine digits, and a hand-typed CODATA value with more disagrees in
    # the tenth decimal (2e-12 in the share), which is not a defect in either.
    r = R_KCAL
    ratio = math.exp(-2.0 / (r * 298.15))
    assert shares[0] == pytest.approx(1.0 / (1.0 + ratio), abs=1e-12)
    assert shares[1] == pytest.approx(ratio / (1.0 + ratio), abs=1e-12)
    # The number a chemist quotes, independent of the constant's last digits.
    assert round(shares[0], 3) == 0.967
    assert round(shares[1], 3) == 0.033


def test_a_zero_temperature_is_refused():
    with pytest.raises(Exception) as caught:
        gp_analysis.boltzmann_shares([0.0, 2.0], 0.0)
    assert "temperature" in str(caught.value)
