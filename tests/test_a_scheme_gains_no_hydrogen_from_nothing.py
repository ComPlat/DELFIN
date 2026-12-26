"""A product that carries hydrogen needs hydrogen on the left side.

The element-presence rule of :mod:`delfin.lab.scheme_check` ("every
product element must already be on the left side") kept only atoms with
Z > 1, so hydrogen was never compared: CO2 -> HCOOH with no hydrogen
source passed, and ``summarize`` told the person that element balance
holds. Hydrogen now counts, drawn or implicit, so both spellings of the
same molecule give the same element set.
"""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from delfin.lab.scheme_check import check_scheme, summarize  # noqa: E402


def test_a_product_that_gains_hydrogen_from_nothing_is_refused():
    v = check_scheme({"reactants": ["O=C=O"], "products": ["OC=O"]})
    assert v["ok"] is False, v
    assert any("carries H" in r for r in v["reasons"]), v["reasons"]
    assert summarize(v).startswith("scheme failed")


@pytest.mark.parametrize("scheme", [
    {"reactants": ["O=C=O"], "reagents": ["[H][H]"], "products": ["OC=O"]},
    {"reactants": ["C"], "products": ["[CH4]"]},
    {"reactants": ["[CH4]"], "products": ["C"]},
    {"reactants": ["O=C=O", "O"], "products": ["OC(=O)O"]},
])
def test_a_hydrogen_source_on_the_left_is_enough(scheme):
    """Control: implicit and drawn hydrogen on the left both count."""
    v = check_scheme(scheme)
    assert v["ok"] is True, v["reasons"]


def test_both_spellings_of_methane_carry_the_same_elements():
    a = check_scheme({"reactants": ["C"], "products": ["C"]})
    b = check_scheme({"reactants": ["[CH4]"], "products": ["[H]C([H])([H])[H]"]})
    els = {tuple(e["elements"]) for v in (a, b)
           for side in ("reactants", "products") for e in v["species"][side]}
    assert els == {("C", "H")}, els
