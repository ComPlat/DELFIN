"""A folder named products/reactants/outputs/results is a minimum, not a TS.

``_is_ts`` matched the substring ``ts`` anywhere in the key, so a bimolecular
product state under ``products/`` was typed Kind.TS and propose_route
refused (or the route could not be built).
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import route as gp_route
from delfin.gibbs_profile.types import Kind, SpeciesRecord


def _record(key: str, formula: str, *, kind=Kind.MINIMUM, calc="opt") -> SpeciesRecord:
    return SpeciesRecord(
        key=key, path=key + ".out", calc=calc, g_eh=-100.0,
        imag_cm=(-412.7,) if kind is Kind.TS else (), formula=formula,
        charge=0, multiplicity=1, temperature_k=298.15, converged=True,
        kind=kind)


def test_products_reactants_outputs_results_are_not_saddles():
    for name in ("products", "reactants", "outputs", "results"):
        assert gp_route._is_ts(name) is False, name


def test_a_real_saddle_name_is_still_a_saddle():
    for name in ("TS", "TS-1", "TS-2-E", "TS_1", "final_OptTS_t", "saddle",
                 "transition-1"):
        assert gp_route._is_ts(name) is True, name


def test_a_bimolecular_product_under_products_proposes_as_a_minimum():
    records = [
        _record("rxn/SM/mol-a", "C2 H6"),
        _record("rxn/SM/mol-b", "O1"),
        _record("rxn/TS-1/TS-1", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record("rxn/products/mol-c", "C1 H4"),
        _record("rxn/products/mol-d", "C1 H2 O1"),
    ]
    route = gp_route.propose_route(records, title="A + B -> C + D")
    kinds = {s.name: s.kind for s in route.states}
    assert kinds.get("products") is Kind.MINIMUM, kinds
    assert route.state("TS-1").kind is Kind.TS


@pytest.mark.parametrize("name", [
    "TS1a", "TS-2b", "ts_3c", "rxn/TS12a/opt",
    "TSopt", "tsopt", "TSguess", "TSa", "TS12ab", "ts1b2",
])
def test_a_lettered_or_labelled_saddle_name_is_still_a_saddle(name):
    """TS1a / TS12ab name one of several saddles of a step, TSopt / TSguess
    the stage of one; the substring test on main read all of them as
    saddles, and the token rule must too."""
    assert gp_route._is_ts(name) is True, name


@pytest.mark.parametrize("name", ["parts", "products", "rxn/outputs/opt"])
def test_a_word_that_merely_contains_ts_is_not_a_saddle(name):
    assert gp_route._is_ts(name) is False, name