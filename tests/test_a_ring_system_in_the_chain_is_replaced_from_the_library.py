"""A whole ring system in the chain, replaced by a ring from the library.

Scaffold hopping -- exchanging a ring system for another -- needed no new
mechanism and no new source: the matched-pair cutter already offers the
DOUBLE cut whose middle is a ring system, the fragment source already grafts
a two-point piece into it, and the shipped bridge library already carries ring
systems. These tests pin that chain so it cannot break silently, and they pin
the two entries that were added on this repository's own measurement.

Measured on the seed with the response chain of this package (2026-12-31,
beta_HRS in 1e-30 esu, single embedded conformer): 1,4-phenylene 230.90,
thiophene-2,5-diyl in the acceptor ring 292.43, furan 253.45, the same
thiophene in the DONOR ring 433.49, naphthalene-2,6-diyl 108.93, the alkyne
bridge 167.41, 2-cyano-1,4-phenylene 344.98, 2,6-difluoro-1,4-phenylene
244.96. The ordering is the one the push-pull literature reports (lower
aromatic stabilisation raises the response, a fused ring and an alkyne lower
it), which is what makes the chain worth pinning.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"


def _shipped(name: str):
    from pathlib import Path

    import delfin.chemdarwin as package

    return Path(package.__file__).parent / "libraries" / name


def _canonical(smiles: str) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _products() -> set[str]:
    from delfin.chemdarwin.space import FragmentSource
    from delfin.chemdarwin.types import Candidate

    source = FragmentSource(_shipped("nlo_ring_systems.txt"))
    outcome = source.propose(
        [Candidate(smiles=SEED, provenance=("seed",))], random.Random(7))
    return {found[0] for found in outcome.found}


def test_the_cutter_offers_a_whole_ring_system_as_the_part_that_goes():
    """Why no new source was needed: the double cut already does it."""
    from delfin.chemdarwin.fragments import cuts_of

    removed = {cut.removed for cut in cuts_of(SEED) if cut.arity == 2}
    rings = {piece for piece in removed if "c1" in piece or "c2" in piece}
    assert rings, f"no cut takes a ring system out: {sorted(removed)}"


def test_a_ring_in_the_chain_is_replaced_by_a_ring_from_the_library():
    """The measured thiophene swap, reached from the shipped library."""
    products = _products()
    thiophene = _canonical("CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])s2)cc1")
    assert thiophene in products, sorted(products)[:8]


def test_the_donor_ring_is_reachable_too():
    """The best of the measured swaps changes the ring on the DONOR side."""
    products = _products()
    donor_side = _canonical("CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)s1")
    assert donor_side in products


def test_the_two_entries_added_on_our_own_measurement_are_reachable():
    products = _products()
    for smiles in (
            "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])c(C#N)c2)cc1",
            "CN(C)c1ccc(/C=C/c2cc(F)c([N+](=O)[O-])c(F)c2)cc1"):
        assert _canonical(smiles) in products, smiles


def test_a_ring_swap_keeps_the_configuration_of_the_bridge_it_did_not_touch():
    """A swap on either ring leaves the (E)-vinylene (E)."""
    from rdkit import Chem

    for smiles in _products():
        mol = Chem.MolFromSmiles(smiles)
        for bond in mol.GetBonds():
            if (bond.GetBondType() != Chem.BondType.DOUBLE
                    or bond.IsInRing()):
                continue
            if bond.GetBeginAtom().GetSymbol() != "C":
                continue
            if bond.GetEndAtom().GetSymbol() != "C":
                continue
            unspecified = [
                element.centeredOn
                for element in Chem.FindPotentialStereo(mol)
                if element.type == Chem.StereoType.Bond_Double
                and element.centeredOn == bond.GetIdx()
                and element.specified != Chem.StereoSpecified.Specified]
            assert not unspecified, (
                f"{smiles} carries a double bond with two sides and no "
                f"configuration")


def test_no_product_keeps_an_open_attachment_point():
    from delfin.chemdarwin.fragments import attachment_labels
    from rdkit import Chem

    for smiles in _products():
        assert not attachment_labels(Chem.MolFromSmiles(smiles)), smiles


def test_every_ring_entry_of_the_library_joins_two_ends():
    from delfin.chemdarwin.fragments import load_fragment_file

    pieces = load_fragment_file(_shipped("nlo_ring_systems.txt"))
    rings = [piece for piece in pieces if "1" in piece.smiles]
    assert rings, "the bridge library carries ring systems"
    assert {piece.arity for piece in rings} == {2}
