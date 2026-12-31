"""Configuration as a mutation: ``stereo:enumerate`` and ``stereo:flip``.

Red before this source existed: ``get_source("stereo:flip")`` raised
``KeyError`` naming the sources that did exist.

What is guaranteed here: a flip changes the configuration and NOTHING else;
an entry that arrives flat is answered as the molecules it actually stands
for; a molecule that has nothing to change is refused with a reason; and the
space holds the two configurations as two entries, which is the whole point --
measured on this seed, the Z isomer answers beta_HRS 113.05 against the E
isomer's 230.90, so one entry for both would be one number for two molecules.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
#: The same molecule as an archive entry that lost its configuration.
FLAT = "CN(C)c1ccc(C=Cc2ccc([N+](=O)[O-])cc2)cc1"
Z_SEED = "CN(C)c1ccc(/C=C\\c2ccc([N+](=O)[O-])cc2)cc1"
#: (1E,3E)-1-phenylpenta-1,3-diene: two configured double bonds.
DIENE = "C/C=C/C=C/c1ccccc1"


def _canonical(smiles: str) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _parent(smiles: str):
    from delfin.chemdarwin.types import Candidate

    return [Candidate(smiles=smiles, provenance=("seed",))]


def _skeleton(smiles: str) -> str:
    """The molecule with every configuration removed."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def test_both_operations_exist_under_their_names():
    from delfin.chemdarwin.space import get_source, source_names

    for kind in ("enumerate", "flip"):
        source = get_source(f"stereo:{kind}")
        assert source.name == f"stereo:{kind}"
        assert source.parents_wanted == 1
        assert source.needs_data is None
        assert f"stereo:{kind}" in source_names()


def test_a_flip_offers_the_other_configuration():
    from delfin.chemdarwin.space import get_source

    outcome = get_source("stereo:flip").propose(_parent(SEED),
                                                random.Random(7))
    products = {found[0] for found in outcome.found}
    assert products == {_canonical(Z_SEED)}, sorted(products)


def test_the_rule_says_what_was_inverted_and_where():
    from delfin.chemdarwin.space import get_source

    outcome = get_source("stereo:flip").propose(_parent(SEED),
                                                random.Random(7))
    rule = outcome.found[0][1]
    assert "E to Z" in rule, rule
    assert "between atoms" in rule, rule


def test_a_flip_changes_nothing_but_the_configuration():
    """The one source whose products have the parent's own connectivity."""
    from delfin.chemdarwin.space import get_source

    outcome = get_source("stereo:flip").propose(_parent(DIENE),
                                                random.Random(7))
    assert len(outcome.found) == 2, outcome.found
    for smiles, _rule in ((found[0], found[1]) for found in outcome.found):
        assert _skeleton(smiles) == _skeleton(DIENE)
        assert smiles != _canonical(DIENE)


def test_an_archive_entry_without_a_configuration_becomes_both_molecules():
    from delfin.chemdarwin.space import get_source

    outcome = get_source("stereo:enumerate").propose(_parent(FLAT),
                                                     random.Random(7))
    products = {found[0] for found in outcome.found}
    assert products == {_canonical(SEED), _canonical(Z_SEED)}, sorted(products)


def test_a_molecule_that_has_nothing_to_change_is_refused_with_a_reason():
    from delfin.chemdarwin.space import get_source

    configured = get_source("stereo:enumerate").propose(_parent(SEED),
                                                        random.Random(7))
    assert not configured.found
    assert "already carries a configuration" in configured.reason
    nothing = get_source("stereo:flip").propose(_parent("c1ccccc1"),
                                                random.Random(7))
    assert not nothing.found
    assert "no configured double bond" in nothing.reason


def test_the_bound_is_reported_when_it_bites():
    from delfin.chemdarwin.space import StereoSource

    outcome = StereoSource("flip", max_products=1).propose(
        _parent(DIENE), random.Random(7))
    assert len(outcome.found) == 1
    assert outcome.bounded
    whole = StereoSource("flip").propose(_parent(DIENE), random.Random(7))
    assert len(whole.found) == 2
    assert not whole.bounded


def test_the_record_names_the_operation_and_its_bound():
    from delfin.chemdarwin.space import get_source

    provenance = get_source("stereo:flip").record_provenance
    assert provenance["kind"] == "flip"
    assert provenance["max_products"] >= 1


def test_the_space_holds_the_two_configurations_as_two_entries():
    """What a flat entry would have folded into one."""
    from delfin.chemdarwin.space import (ExhaustiveStrategy, build_space,
                                         get_source)

    space = build_space([FLAT], [get_source("stereo:enumerate")],
                        ExhaustiveStrategy(), depth=1, max_molecules=20,
                        rng=random.Random(7))
    assert _canonical(SEED) in space.entries
    assert _canonical(Z_SEED) in space.entries


def test_an_unknown_operation_is_refused_by_name():
    import pytest as _pytest

    from delfin.chemdarwin.space import StereoSource

    with _pytest.raises(KeyError) as caught:
        StereoSource("invert-everything")
    assert "invert-everything" in str(caught.value)


def test_the_space_verb_reaches_the_stereo_source(tmp_path):
    import json

    from delfin.chemdarwin.cli import run_cli

    out = tmp_path / "space"
    rc = run_cli(["space", "--seed", SEED, "--source", "stereo:flip",
                  "--out", str(out), "--depth", "1"])
    assert rc == 0, "the stereo source is advertised and cannot be reached"
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    assert "stereo:flip" in json.dumps(record)


def test_a_flip_keeps_the_reference_atoms_the_parse_established():
    """Inverting the label while choosing new reference atoms cancels itself.

    Measured on (Z)-2-fluoro-2-butene (2026-12-31): the first neighbour in
    atom order is the OTHER substituent, so a flip that re-chose its
    references answered the parent again and the source then refused a
    molecule that does have a configured double bond.
    """
    from delfin.chemdarwin.space import get_source

    parent = _canonical("C/C=C(/F)C")
    outcome = get_source("stereo:flip").propose(_parent(parent),
                                                random.Random(7))
    assert outcome.found, outcome.reason
    products = {found[0] for found in outcome.found}
    assert parent not in products
    assert len(products) == 1, sorted(products)
    assert _skeleton(next(iter(products))) == _skeleton(parent)


def test_a_bound_of_one_returns_one_configuration():
    """A stated maximum of one that answers two is a record nobody honoured."""
    from delfin.chemdarwin.space import StereoSource

    source = StereoSource("enumerate", max_products=1)
    outcome = source.propose(_parent("CC=CC"), random.Random(7))
    assert len(outcome.found) == 1, outcome.found
    assert outcome.bounded


def test_the_rule_counts_the_bonds_it_actually_configured():
    """Under a bound only the first bonds are set, and the rule says so."""
    from delfin.chemdarwin.space import get_source

    from rdkit import Chem

    from delfin.chemdarwin.space import unspecified_double_bonds

    parent = _canonical("CC=CCC=CCC=CCC=CCC=CCN")
    flat = len(unspecified_double_bonds(Chem.MolFromSmiles(parent)))
    assert flat == 5, flat
    outcome = get_source("stereo:enumerate").propose(_parent(parent),
                                                     random.Random(7))
    assert outcome.bounded
    rule = outcome.found[0][1]
    assert "4 of 5" in rule, rule
    assert "the rest left as they were" in rule, rule
