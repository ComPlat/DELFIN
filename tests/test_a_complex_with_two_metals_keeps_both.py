"""A complex with two metals keeps both, not just the first.

Input: a synthetic two-Zn structure -- each Zn on its own pyridine-like ring,
the pair bridged by two chlorides, built here as an atom list so nothing large
is committed and the geometry is readable in the test.

Output: the derived SMILES names BOTH metals. The assertion counts the metal
symbols in the string, so a derivation that silently returns one metal fails.

Why this file exists: the derivation builds the ligand graph WITHOUT any
metal (it has to -- the dative bonds block the sanitizer that gives ring
atoms their implicit hydrogens) and then added exactly one metal back,
`_metals[0]`. Every other metal was dropped: a two-Zn unit came out as one
metal plus an orphaned ring, i.e. a different molecule under the same label.
Measured on the base: 1 Zn in the SMILES. After the fix: 2.

The expected count is a literal (2), not `len(metals)`: a test that counted
the input's metals would agree with any code that dropped them.
"""

from __future__ import annotations

import re

import pytest

from delfin.analysis.results_overview import _smiles_from_atoms

pytest.importorskip("rdkit")


def _pyridine_ring(origin, flip=1.0):
    """A six-membered N/C5 ring in the xy-plane, centred on ``origin``.

    Coordinates are hand-written rather than embedded so the geometry is
    exact and the test cannot vary with an RDKit version. Bond lengths are
    ~1.39 A and the Zn-N distance ~2.05 A, both inside the covalent-radius
    criterion the derivation uses.
    """
    x0, y0, z0 = origin
    ring = [
        ("N", x0 + 2.05 * flip, y0, z0),
        ("C", x0 + 3.30 * flip, y0 + 1.10, z0),
        ("C", x0 + 4.60 * flip, y0 + 1.10, z0),
        ("C", x0 + 5.25 * flip, y0, z0),
        ("C", x0 + 4.60 * flip, y0 - 1.10, z0),
        ("C", x0 + 3.30 * flip, y0 - 1.10, z0),
    ]
    return ring


def _two_zinc_complex():
    """Two Zn centres, two rings, two bridging chlorides."""
    atoms = [("Zn", 0.0, 0.0, 0.0)]
    atoms += _pyridine_ring((0.0, 0.0, 0.0), flip=1.0)
    atoms += [("Zn", 0.0, 0.0, 6.0)]
    atoms += _pyridine_ring((0.0, 0.0, 6.0), flip=-1.0)
    atoms += [("Cl", 2.3, 0.0, 3.0), ("Cl", -2.3, 0.0, 3.0)]
    return atoms


def test_both_metals_appear_in_the_derived_smiles():
    """The assertion the base fails: two Zn in, two Zn out."""
    smiles = _smiles_from_atoms(_two_zinc_complex())
    assert smiles, "the derivation returned nothing for a two-metal complex"
    assert smiles.count("Zn") == 2, f"expected both Zn, got: {smiles}"


def test_each_metal_keeps_its_own_ring():
    """Two rings and two metals: neither may be left orphaned.

    A derivation that kept both metals but attached both to one ring would
    pass the count above and still be the wrong molecule, so the ring
    nitrogens are asserted too. Counted as bracketed element tokens
    (``[N]``/``[n]``), not by substring: the substructure of the test to catch
    exactly that mistake in an earlier draft was ``smiles.upper().count("N")``,
    which also counted the ``N`` in ``Zn`` and the ``N`` in ``[Cl-]`` -- a
    count that cannot fail for the reason it names.
    """
    smiles = _smiles_from_atoms(_two_zinc_complex())
    ring_n = len(re.findall(r"\[[Nn]", smiles))
    assert ring_n == 2, f"expected two ring N, got: {smiles}"
    # Both chlorides are still there: they bridge, and dropping them would
    # also be a different complex.
    assert smiles.count("Cl") == 2, f"expected two Cl, got: {smiles}"


def test_one_metal_still_derives_exactly_one():
    """The control: the fix must not invent a second metal.

    Green on the base as well as here -- it is what proves the assertion
    above fails for the right reason rather than because the string is empty.
    """
    atoms = [("Zn", 0.0, 0.0, 0.0)] + _pyridine_ring((0.0, 0.0, 0.0)) + [
        ("Cl", 2.3, 0.0, 0.0)]
    smiles = _smiles_from_atoms(atoms)
    assert smiles, "the derivation returned nothing for a single-metal complex"
    assert smiles.count("Zn") == 1, smiles
