"""The indolizine-shaped acceptance case, end to end on a synthetic fixture.

The fixture under ``fixtures/gibbs_profile/synthetic/indolizine/`` has the
SHAPE of the real case: 14 records, a bimolecular educt (SM = cat + sub),
four branches leaving SM, a second branch point, an Rh-carbene-like minimum
whose only imaginary mode is a soft -22 cm^-1 rotation, and saddles with one
large imaginary mode. Every geometry and every energy is INVENTED; no number
is copied from a real calculation and no path, user name or host appears.

The arithmetic, done by hand and independently of this package
(``HARTREE_TO_KCAL = 627.5094740631``, reference dG(SM) = 0):

    dG = (G - G_SM) * 627.5094740631,  G_SM = -100.600000 Eh

    SM       -100.600000 - -100.600000 =  0.000000 ->   0.0000
    TS-1-aa  -100.580000 -> +0.020000 ->  +12.5502
    TS-1-ab  -100.570000 -> +0.030000 ->  +18.8253
    TS-1-ac  -100.565000 -> +0.035000 ->  +21.9628
    TS-1-ad  -100.560000 -> +0.040000 ->  +25.1004
    aa       -100.700000 -> -0.100000 ->  -62.7509
    ab       -100.690000 -> -0.090000 ->  -56.4759
    ac       -100.680000 -> -0.080000 ->  -50.2008
    ad       -100.675000 -> -0.075000 ->  -47.0632
    TS-2-ba  -100.630000 -> -0.030000 ->  -18.8253
    TS-2-bb  -100.620000 -> -0.020000 ->  -12.5502
    ba       -100.720000 -> -0.120000 ->  -75.3011
    bb       -100.715000 -> -0.115000 ->  -72.1636

The 1M standard state shifts a state by one ``standard_state_shift_kcal``
per fragment beyond the reference's fragment count. SM has two fragments and
the reference IS SM, so the shift cancels for it exactly; every other state
has one fragment, so it moves by exactly -1 * standard_state_shift_kcal(T),
i.e. -1.8943 kcal/mol at 298.15 K.

No skip, no cluster path: this runs on any machine with the repository.
"""
from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.route import load_route
from delfin.gibbs_profile.types import standard_state_shift_kcal

BASE = Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic" / "indolizine"
EXPECTED = json.loads((BASE / "expected.json").read_text(encoding="utf-8"))
TOL = 0.01


@pytest.fixture(scope="module")
def profile():
    route = load_route(BASE / "route.yaml")
    return gp_energies.build_profile(route, discover(route.root))


def test_the_fixture_has_the_shape_of_the_real_case(profile):
    assert len(profile.records) == 14
    sm = profile.route.state("SM")
    assert len(sm.fragments) == 2, "SM must be bimolecular"
    keys = {r.key for r in profile.records}
    assert {"SM/cat/cat", "SM/sub/sub"} <= keys


def test_every_state_is_within_a_hundredth_of_the_hand_value(profile):
    for state, expected in EXPECTED["dg_1atm_kcal"].items():
        got = profile.point(state).dg_kcal
        assert got == pytest.approx(expected, abs=TOL), (
            f"{state}: package {got:.4f} vs hand {expected:.4f}")


def test_the_soft_minimum_is_a_minimum_with_a_warning(profile):
    point = profile.point("ab")
    from delfin.gibbs_profile.types import Kind
    assert point.kind is Kind.MINIMUM
    joined = " ".join(profile.warnings)
    assert "-22" in joined, profile.warnings


def test_the_saddles_are_saddles(profile):
    from delfin.gibbs_profile.types import Kind
    for state in ("TS-1-aa", "TS-1-ab", "TS-2-ba"):
        assert profile.point(state).kind is Kind.TS


def test_the_summary_states_standard_state_temperature_and_entropy(profile):
    line = profile.summary()
    assert "1 atm" in line
    assert "298.15 K" in line
    assert "entropy qRRHO" in line


def test_at_1M_only_the_unimolecular_states_move(profile):
    route = dataclasses.replace(load_route(BASE / "route.yaml"),
                                standard_state="1M")
    shifted = gp_energies.build_profile(route, profile.records)
    shift = standard_state_shift_kcal(298.15)
    assert profile.point("SM").dg_kcal == pytest.approx(
        shifted.point("SM").dg_kcal, abs=1e-9), "the reference cannot move"
    for state in EXPECTED["dg_1atm_kcal"]:
        if state == "SM":
            continue
        moved = shifted.point(state).dg_kcal - profile.point(state).dg_kcal
        assert moved == pytest.approx(-shift, abs=1e-6), state


def test_the_energetic_span_matches_the_hand_barrier(profile):
    analysed = gp_analysis.analyse(profile)
    by_pathway = {s.pathway: s for s in analysed.spans}
    assert by_pathway["aa"].delta_e == pytest.approx(
        EXPECTED["barriers_kcal"]["TS-1-aa"], abs=TOL)
    assert by_pathway["ba"].delta_e == pytest.approx(
        EXPECTED["barriers_kcal"]["TS-2-ba"], abs=TOL)
    assert by_pathway["ba"].tdi == "aa"
    assert by_pathway["aa"].tdi == "SM"


def test_the_branch_selectivity_is_shared_from_each_branch_point(profile):
    analysed = gp_analysis.analyse(profile)
    by_point = {s.branch_point: s for s in analysed.selectivities}
    assert set(by_point) == {"SM", "aa"}
    at_sm = by_point["SM"]
    assert len(at_sm.states) == 4
    assert at_sm.ddg[0] == pytest.approx(0.0, abs=1e-9)
    assert at_sm.ddg[1] == pytest.approx(
        EXPECTED["dg_1atm_kcal"]["TS-1-ab"]
        - EXPECTED["dg_1atm_kcal"]["TS-1-aa"], abs=TOL)
    assert sum(at_sm.share) == pytest.approx(1.0, abs=1e-9)
    assert by_point["aa"].ddg[1] == pytest.approx(
        EXPECTED["dg_1atm_kcal"]["TS-2-bb"]
        - EXPECTED["dg_1atm_kcal"]["TS-2-ba"], abs=TOL)
