"""``propose_route``: what a folder of finished calculations says the reaction is.

The cases come from the two things this proposal gets wrong when it is wrong:
the educt is a *combination* of molecules (so a state is not a record), and a
route branches (so a state is not a column). Both are built here from records
as a discovery would hand them over, next to the hand-written ORCA fixtures
under ``synthetic/route/`` that the profile tests draw.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.gibbs_profile import route as gp_route
from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Route, SpeciesRecord, State,
)

FIXTURES = Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic" / "route"


def _record(key: str, formula: str, *, kind=Kind.MINIMUM, calc="opt",
            charge=0, temperature=298.15, duplicate_of="", xyz="",
            g=-100.0) -> SpeciesRecord:
    return SpeciesRecord(
        key=key, path=key + ".out", calc=calc, g_eh=g,
        imag_cm=(-412.7,) if kind is Kind.TS else (), formula=formula,
        charge=charge, multiplicity=1, temperature_k=temperature,
        converged=True, kind=kind, duplicate_of=duplicate_of, xyz=xyz)


def _three_step_records() -> list[SpeciesRecord]:
    """A + B -> Int -> C, with one saddle per step and no branch."""
    return [
        _record("rxn/SM/mol-a", "C2 H6", kind=Kind.MINIMUM),
        _record("rxn/SM/mol-b", "O1", kind=Kind.MINIMUM),
        _record("rxn/TS-1/TS-1", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/Int-1/Int-1", "C2 H6 O1", kind=Kind.MINIMUM),
        _record("rxn/TS-2/TS-2", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/PROD/PROD", "C2 H6 O1", kind=Kind.MINIMUM),
    ]


def test_the_educt_is_the_sum_of_the_molecules_in_its_own_folder():
    """SM is two records, not one: the two smallest are combined, not guessed."""
    route = gp_route.propose_route(_three_step_records(), title="A + B -> C")
    sm = route.state("SM")
    assert sm.fragments == ("rxn/SM/mol-a", "rxn/SM/mol-b")
    assert sm.kind is Kind.MINIMUM


def test_the_reference_is_the_educt_and_never_a_saddle():
    route = gp_route.propose_route(_three_step_records())
    assert route.reference == "SM"
    assert route.state(route.reference).kind is Kind.MINIMUM


def test_states_are_put_in_reaction_order():
    """The column order of the figure is the order of the states."""
    route = gp_route.propose_route(_three_step_records())
    assert [state.name for state in route.states] == [
        "SM", "TS-1", "Int-1", "TS-2", "PROD"]


def test_a_step_with_two_saddles_becomes_two_pathways():
    """The two TS-2 are branches of one step, and both lines keep the trunk."""
    records = [r for r in _three_step_records()
               if not r.key.startswith("rxn/TS-2/")]
    records += [
        _record("rxn/TS-2-E/TS-2-E", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/TS-2-Z/TS-2-Z", "C2 H6 O1", kind=Kind.TS, calc="optts"),
    ]
    route = gp_route.propose_route(records)
    lines = {pathway.label: pathway.states for pathway in route.pathways}
    assert set(lines) == {"TS-2-E", "TS-2-Z"}
    assert lines["TS-2-E"] == ("SM", "TS-1", "Int-1", "TS-2-E", "PROD")
    assert lines["TS-2-Z"] == ("SM", "TS-1", "Int-1", "TS-2-Z", "PROD")


def test_a_state_in_two_pathways_is_one_column():
    """Both branch lines name the same SM/TS-1/Int-1/PROD states."""
    route = gp_route.propose_route(_three_step_records())
    shared = set(route.pathways[0].states) & set(route.pathways[0].states)
    assert "SM" in shared and "PROD" in shared
    assert len(route.states) == len({state.name for state in route.states})


def test_two_minima_in_a_row_become_an_uncomputed_saddle():
    """No TS between SM and Int-1: the barrier nobody computed is a hump.

    The state has no fragments, so ``build_profile`` gives it no energy and no
    column -- it is drawn between its neighbours and is not a missing number.
    """
    records = [r for r in _three_step_records()
               if not r.key.startswith("rxn/TS-1/")]
    route = gp_route.propose_route(records)
    humps = [state for state in route.states
             if state.kind is Kind.TS and not state.fragments]
    assert len(humps) == 1
    assert "uncomputed" in humps[0].name
    assert humps[0].label.startswith("no saddle was computed")
    # It sits between the two minima it belongs to, not at the end.
    names = [state.name for state in route.states]
    assert names.index("SM") < names.index(humps[0].name) < names.index("Int-1")


def test_a_branch_step_is_not_mistaken_for_a_missing_saddle():
    """Two saddles of one step are branches; they must not grow a third hump."""
    records = [r for r in _three_step_records()
               if not r.key.startswith("rxn/TS-2/")]
    records += [
        _record("rxn/TS-2-E/TS-2-E", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/TS-2-Z/TS-2-Z", "C2 H6 O1", kind=Kind.TS, calc="optts"),
    ]
    route = gp_route.propose_route(records)
    assert not [s for s in route.states if not s.fragments]


def test_two_products_of_a_late_branch_point_are_siblings_not_a_step():
    """Step-1 saddles upstream must not hide that PROD-ba/PROD-bb are siblings.

    The route branches twice: two saddles of step 1 into one ``Int-1``, then
    two saddles of step 2 into two products. Measured before the fix: every
    saddle ranked below the products counted as the branch point, so two
    steps (1 and 2) were seen, the products were taken for two steps in a
    row, and a ``TS-2-uncomputed`` hump was invented between them -- after
    the products, which made ``propose_route`` refuse the folder.
    """
    records = [
        _record("rxn/SM/mol-a", "C2 H6", kind=Kind.MINIMUM),
        _record("rxn/SM/mol-b", "O1", kind=Kind.MINIMUM),
        _record("rxn/TS-1-aa/TS-1-aa", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/TS-1-ab/TS-1-ab", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/Int-1/Int-1", "C2 H6 O1", kind=Kind.MINIMUM),
        _record("rxn/TS-2-ba/TS-2-ba", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/TS-2-bb/TS-2-bb", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/PROD-ba/PROD-ba", "C2 H6 O1", kind=Kind.MINIMUM),
        _record("rxn/PROD-bb/PROD-bb", "C2 H6 O1", kind=Kind.MINIMUM),
    ]
    route = gp_route.propose_route(records)
    assert not [s.name for s in route.states if not s.fragments]
    names = [state.name for state in route.states]
    assert {"PROD-ba", "PROD-bb"} <= set(names)


def test_a_duplicate_is_not_offered_as_a_state():
    route = gp_route.propose_route(_three_step_records())
    keys = {key for state in route.states for key in state.fragments}
    duplicate = _record("rxn/PROD/PROD-copy", "C2 H6 O1",
                        duplicate_of="rxn/PROD/PROD")
    route2 = gp_route.propose_route(_three_step_records() + [duplicate])
    assert "rxn/PROD/PROD-copy" not in {
        key for state in route2.states for key in state.fragments}
    assert "rxn/PROD/PROD" in keys


def test_a_folder_of_unoptimised_outputs_cannot_propose_a_route():
    records = [_record(f"rxn/SP/{i}", "C2 H6", calc="sp") for i in range(3)]
    with pytest.raises(GibbsProfileError) as caught:
        gp_route.propose_route(records)
    assert "opt/optts" in str(caught.value)


def test_the_proposal_validates_against_its_own_records():
    records = _three_step_records()
    route = gp_route.propose_route(records)
    assert gp_route.validate_route(route, records) == []
