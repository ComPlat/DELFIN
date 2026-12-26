"""A folder named ``products`` must not turn its minimum into a transition state.

``_is_ts`` decides a state's kind from the folder name — and on main it was
``"ts" in key.lower()``. That substring hides at the end of ``produc``**``ts``**,
``reactan``**``ts``**, ``out``**``ts``**, ``resul``**``ts``** and
``path``**``ts``**. A bimolecular product state sitting in a folder called
``products`` (the most natural name there is) was typed ``Kind.TS``, and a
route is refused whose product is a saddle.

Driven through ``propose_route`` over records shaped exactly as the sibling
fixture builds them — only the folder names differ.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile import route as gp_route
from delfin.gibbs_profile.types import Kind, SpeciesRecord


def _record(key: str, formula: str, *, kind=Kind.MINIMUM, calc="opt",
            charge=0, g=-100.0) -> SpeciesRecord:
    return SpeciesRecord(
        key=key, path=key + ".out", calc=calc, g_eh=g,
        imag_cm=(-412.7,) if kind is Kind.TS else (), formula=formula,
        charge=charge, multiplicity=1, temperature_k=298.15,
        converged=True, kind=kind)


def _records(product_folder: str) -> list[SpeciesRecord]:
    """A -> TS-1 -> (X + B), with the bimolecular product folder's name as
    parameter. The product state is a folder of TWO fragment records whose
    composition sums to the target — that grouping path is the one whose
    kind ``_is_ts`` decides from the folder's name."""
    return [
        _record("rxn/SM/SM", "C2 H6 O1"),
        _record("rxn/TS-1/TS-1", "C2 H6 O1", kind=Kind.TS, calc="optts"),
        _record(f"rxn/{product_folder}/frag-x", "C2 H4"),
        _record(f"rxn/{product_folder}/frag-y", "H2 O1"),
    ]


@pytest.mark.parametrize("folder",
                         ["products", "reactants", "outputs", "results"])
def test_a_minima_folder_naturally_named_does_not_become_a_saddle(folder):
    """Red on main: ``_is_ts('products')`` was True, so this two-fragment
    state came out typed Kind.TS. A folder of minima is a MINIMUM whatever
    it is called."""
    route = gp_route.propose_route(_records(folder))
    state = route.state(folder)
    assert state.kind is Kind.MINIMUM, (
        f"folder {folder!r} typed its state as {state.kind}: a substring of "
        "the name ('ts') is not a transition state")


def test_a_real_ts_folder_is_still_a_saddle():
    """Control (green on main and on the branch): the names that DO say TS
    keep their meaning: TS-1 stays a saddle of step 1, and a folder of
    fragments called PROD is a minimum."""
    route = gp_route.propose_route(_records("PROD"))
    assert route.state("TS-1").kind is Kind.TS
    assert route.state("PROD").kind is Kind.MINIMUM


def test_numbered_and_spelled_saddle_names_still_saddle():
    """Control: ``Saddle-2`` as a fragment-folder name is still read as a
    saddle by the whole-token rule; the narrowing did not lose these."""
    records = _records("PROD")
    records += [
        _record("rxn/Saddle-2/frag-x2", "C2 H4"),
        _record("rxn/Saddle-2/frag-y2", "H2 O1"),
    ]
    route = gp_route.propose_route(records)
    assert route.state("Saddle-2").kind is Kind.TS
