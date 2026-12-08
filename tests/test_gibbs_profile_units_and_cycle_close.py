"""The profile's unit is one unit, and a cycle really closes.

Two defects a reader of a figure cannot see, kept together because both are
about a number that *looks* right:

* a kJ/mol route reported its branch ratios as if the stored numbers were
  kcal/mol -- ``R_KCAL`` divided by kJ, so a 2 kcal/mol gap (8.368 kJ/mol)
  came out 0.999999 / 1e-6 instead of 0.967 / 0.033. A ratio of a million to
  one is a confident answer to a question nobody asked.
* ``dg_r`` was the last state minus the first, so a pathway that ends on a
  saddle measured to the barrier and reported it as the reaction energy.

Every profile here is synthetic: the numbers are invented so the arithmetic
is exact, and no output file is read.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile.types import (
    KCAL_TO_KJ, Kind, Pathway, Profile, ProfilePoint, Route, State)


def _profile(energies: dict, pathways, *, units="kcal/mol",
             close_cycle=False, temperature=298.15) -> Profile:
    """A profile from ``{state: dG}`` in *units*; ``None`` is a hump."""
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
                  units=units, close_cycle=close_cycle,
                  temperature_k=temperature)
    return Profile(route=route, points=tuple(points), records=())


def _branching(units="kcal/mol", ddg_kcal=2.0) -> Profile:
    """Int-1 branches to TS-2-E and TS-2-Z, *ddg_kcal* apart."""
    factor = KCAL_TO_KJ if units == "kJ/mol" else 1.0
    return _profile(
        {"SM": 0.0, "TS-1": 5.0 * factor, "Int-1": -10.0 * factor,
         "TS-2-E": 4.0 * factor, "TS-2-Z": (4.0 + ddg_kcal) * factor,
         "PROD": -20.0 * factor},
        [("E", ("SM", "TS-1", "Int-1", "TS-2-E", "PROD")),
         ("Z", ("SM", "TS-1", "Int-1", "TS-2-Z", "PROD"))],
        units=units)


# --------------------------------------------------------------------------
# A: a kJ/mol profile gives the same ratio as the kcal/mol profile it is
# --------------------------------------------------------------------------

def test_a_kj_profile_gives_the_same_branch_ratio_as_the_kcal_profile():
    """The headline defect: 2 kcal/mol is 0.967/0.033 in either unit.

    The stored numbers differ by the 4.184 factor and the physics must not
    notice. Before the fix the kJ profile returned (0.999999, 7.3e-07):
    ``boltzmann_shares`` divided a kJ number by ``R_KCAL``.
    """
    kcal = gp_analysis.selectivities(_branching("kcal/mol"))
    kj = gp_analysis.selectivities(_branching("kJ/mol"))
    assert len(kcal) == 1 and len(kj) == 1
    assert kcal[0].share[0] == pytest.approx(0.967, abs=1e-3)
    assert kj[0].share[0] == pytest.approx(kcal[0].share[0], abs=1e-9)
    assert kj[0].share[1] == pytest.approx(kcal[0].share[1], abs=1e-9)


def test_the_kj_profile_reports_its_ddg_in_kj_not_in_kcal():
    """The ratio is unit-free; the ddG column is not, and stays as stored."""
    kj = gp_analysis.selectivities(_branching("kJ/mol", ddg_kcal=2.0))
    assert kj[0].ddg[1] == pytest.approx(2.0 * KCAL_TO_KJ, abs=1e-9)
    assert kj[0].ddg[1] != pytest.approx(2.0, abs=1e-9)


def test_a_kj_ratio_does_not_collapse_to_certainty():
    """The failure mode stated as its own assertion, with its real numbers.

    A surviving regression makes the second share so small that the first
    rounds to 1.0 -- "this product only", from a 30:1 branch.
    """
    kj = gp_analysis.selectivities(_branching("kJ/mol", ddg_kcal=2.0))
    assert kj[0].share[0] < 0.99, (
        "a %.3f kJ/mol gap gave %r; the ratio collapsed, which is the "
        "kcal-vs-kJ bug" % (2.0 * KCAL_TO_KJ, kj[0].share))
    assert kj[0].share[1] > 0.01


def test_boltzmann_shares_still_needs_kcal_and_is_documented_so():
    """The primitive takes kcal/mol; its docstring says so.

    Pinned because the conversion belongs to the caller: passing kJ here is
    the caller's error, and the function cannot detect it.
    """
    kcal = gp_analysis.boltzmann_shares((0.0, 2.0), 298.15)
    assert kcal == pytest.approx((0.9669, 0.0331), abs=1e-4)
    assert "kcal" in (gp_analysis.boltzmann_shares.__doc__ or "")


# --------------------------------------------------------------------------
# B: dg_r is measured to the last minimum
# --------------------------------------------------------------------------

def test_a_pathway_that_ends_on_a_saddle_measures_to_its_last_minimum():
    """dg_r must ignore a trailing saddle: no product sits at a barrier.

    ``SM -> TS-1 -> P -> TS-2`` reads as a reaction to TS-2 if the last
    state is taken, and reports the barrier (+15) as the reaction's dG. The
    answer a chemist wants is P - SM = -5.
    """
    profile = _profile(
        {"SM": 0.0, "TS-1": 10.0, "P": -5.0, "TS-2": 15.0},
        [("main", ("SM", "TS-1", "P", "TS-2"))])
    computed = [(name, dg, kind) for name, dg, kind
                in gp_analysis._pathway_states(profile,
                                               profile.route.pathways[0])]
    dg_r = gp_analysis._reaction_free_energy(
        computed, profile, profile.route.pathways[0])
    assert dg_r == pytest.approx(-5.0, abs=1e-9), (
        "dg_r measured to the trailing saddle instead of the last minimum")


def test_dg_r_is_unchanged_for_a_pathway_that_ends_on_a_minimum():
    """The ordinary case keeps its meaning: first state to last product."""
    profile = _profile({"SM": 0.0, "TS-1": 10.0, "P": -5.0},
                       [("main", ("SM", "TS-1", "P"))])
    computed = gp_analysis._pathway_states(profile, profile.route.pathways[0])
    assert gp_analysis._reaction_free_energy(
        computed, profile, profile.route.pathways[0]) == pytest.approx(-5.0)


# --------------------------------------------------------------------------
# F: the cycle sign mutant -- '+dg_r' must stay '+'
# --------------------------------------------------------------------------

def _cycle() -> Profile:
    """An uphill cycle: A -> TS-1 -> B -> TS-2 -> C, closing back to A.

    Every state but the last sits at 0 and C at +2 kcal/mol, so the cycle's
    own dG (``dg_r``) is +2. The saddle TS-1 comes *before* the intermediate
    B, so the only way to reach B from A through TS-1 is the long way round
    -- through ``dg_r``. That makes this profile one of the cases where the
    sign of the wrap-around term changes the answer.
    """
    return _profile(
        {"A": 0.0, "TS-1": 0.0, "B": 0.0, "TS-2": 0.0, "C": 2.0},
        [("cycle", ("A", "TS-1", "B", "TS-2", "C"))],
        close_cycle=True)


def test_a_closed_cycle_adds_the_wrap_around_to_a_span_reached_the_long_way():
    """Kills the ``rise += dg_r`` -> ``rise -= dg_r`` mutant.

    Measured both ways on exactly this profile: ``+=`` reports the span of
    the uphill cycle as 2.0 kcal/mol (the cycle is uphill by ``dg_r`` = +2,
    and that is the barrier a turnover must clear); ``-=`` reports 0.0 and
    names the reference as the TDTS. A barrier of exactly zero on an uphill
    cycle is the wrong answer, and it is silent.
    """
    profile = _cycle()
    pathway = profile.route.pathways[0]
    span = gp_analysis.energetic_span(profile, pathway)
    assert span.dg_r == pytest.approx(2.0, abs=1e-9)
    assert span.delta_e == pytest.approx(2.0, abs=1e-9), (
        "the wrap-around was subtracted instead of added: an uphill cycle "
        "reported %r as its span" % (span.delta_e,))
    assert span.delta_e > 0.0, "an uphill cycle cannot have a zero barrier"


def test_a_flat_cycle_has_no_barrier_to_report():
    """The negative case: a cycle with no rise anywhere is refused."""
    profile = _profile(
        {"A": 0.0, "TS-1": 0.0, "B": 0.0, "TS-2": 0.0},
        [("cycle", ("A", "TS-1", "B", "TS-2", "A"))],
        close_cycle=True)
    with pytest.raises(gp_analysis.GibbsProfileError):
        gp_analysis.energetic_span(profile, profile.route.pathways[0])


# --------------------------------------------------------------------------
# E: the two constants agree with the agent package's own
# --------------------------------------------------------------------------

def test_the_profile_factors_are_delfins_common_units():
    """One Hartree and one calorie for all of DELFIN, not a second copy.

    The profile reads its factors from ``delfin.common.units``; a local
    literal drifts from it in the last digits and two exports of the same
    state then disagree.
    """
    from delfin.common import units
    from delfin.gibbs_profile.types import HARTREE_TO_KCAL, KCAL_TO_KJ
    assert HARTREE_TO_KCAL == units.HARTREE_TO_KCAL_MOL
    assert KCAL_TO_KJ == units.KCAL_TO_KJ


def test_r_kcal_is_the_codata_gas_constant_in_kcal():
    """8.314462618 J/(mol K) / 4184 J/kcal = 1.987204259e-3 kcal/(mol K)."""
    from delfin.gibbs_profile.types import R_KCAL
    assert R_KCAL == pytest.approx(1.987204259e-3, abs=1e-12)
