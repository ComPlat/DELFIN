"""BRICS assembly as a space source: ``brics:build``.

Red on main and on the crossover branch: there is no BRICS source, so
``get_source("brics:build")`` raises ``KeyError``.

What this source is required to guarantee:

* it assembles from the pieces of BOTH parents under the published bond
  rules (Degen, Wagner, Lessel, Rarey, *ChemMedChem* 3, 1503 (2008)), using
  RDKit's own BRICS implementation -- no second set of rules;
* a product whose double bond came back without a configuration is not
  entered flat: BRICS reassembles a stilbene bridge as C=C with no
  configuration, and a flat string folds the E and the Z molecule into one
  entry that no later reader can tell apart;
* the rule recorded names the BRICS pieces the product is made of;
* its own bound is reported, so a build over a bounded assembly is not read
  as a complete sweep;
* a parent BRICS cannot cut is refused by name.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
#: The seed with a dicyanovinyl acceptor, measured at beta_HRS 373.07.
PARTNER = "CN(C)c1ccc(/C=C/c2ccc(C=C(C#N)C#N)cc2)cc1"


def _canonical(smiles: str) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _parents(first: str, second: str):
    from delfin.chemdarwin.types import Candidate

    return [Candidate(smiles=first, provenance=("space",)),
            Candidate(smiles=second, provenance=("seed",))]


def _products(outcome):
    return {found[0] for found in outcome.found}


def test_the_source_exists_under_its_published_name():
    from delfin.chemdarwin.space import get_source, source_names

    source = get_source("brics:build")
    assert source.name == "brics:build"
    assert source.parents_wanted == 2
    assert source.needs_data is None
    assert "brics:build" in source_names()


def test_it_assembles_from_the_pieces_of_both_parents():
    """The measured case: the donor directly on the partner's acceptor."""
    from delfin.chemdarwin.space import get_source

    outcome = get_source("brics:build").propose(
        _parents(SEED, PARTNER), random.Random(7))
    products = _products(outcome)
    assert _canonical("CN(C)c1ccc(C=C(C#N)C#N)cc1") in products, sorted(products)


def test_no_product_carries_a_double_bond_without_a_configuration():
    """BRICS reassembles the bridge flat; the space may not hold it flat.

    Measured (2026-12-31): RDKit rebuilds the stilbene bridge as C=C with no
    configuration, so the E and the Z molecule would share one entry.
    """
    from rdkit import Chem

    from delfin.chemdarwin.space import get_source

    outcome = get_source("brics:build").propose(
        _parents(SEED, PARTNER), random.Random(7))
    assert outcome.found
    for smiles in _products(outcome):
        mol = Chem.MolFromSmiles(smiles)
        for bond in mol.GetBonds():
            if bond.GetBondType() != Chem.BondType.DOUBLE:
                continue
            if bond.GetStereo() == Chem.BondStereo.STEREONONE:
                assert not _could_be_either(mol, bond), smiles


def _could_be_either(mol, bond) -> bool:
    """Whether this double bond has two distinguishable sides."""
    from rdkit import Chem

    stereo = Chem.FindPotentialStereo(mol)
    return any(element.type == Chem.StereoType.Bond_Double
               and element.centeredOn == bond.GetIdx()
               and element.specified != Chem.StereoSpecified.Specified
               for element in stereo)


def test_the_other_configuration_of_a_rebuilt_bridge_is_offered():
    """The bridge comes back flat, and the Z molecule is a product of its own.

    The E isomer of this rebuilt bridge IS the seed, so the contract drops it
    (no product equal to a parent) and the Z isomer is what the assembly
    adds -- two molecules the flat string would have folded into one.
    """
    from delfin.chemdarwin.space import get_source

    outcome = get_source("brics:build").propose(
        _parents(SEED, PARTNER), random.Random(7))
    products = _products(outcome)
    assert _canonical("CN(C)c1ccc(/C=C\\c2ccc([N+](=O)[O-])cc2)cc1") in products
    assert _canonical(SEED) not in products, "a parent came back as a product"


def test_the_rule_names_the_pieces_the_product_is_made_of():
    from delfin.chemdarwin.space import get_source

    outcome = get_source("brics:build").propose(
        _parents(SEED, PARTNER), random.Random(7))
    for found in outcome.found:
        assert len(found) == 3, found
        _smiles, rule, took_part = found
        assert "*]" in rule, rule
        assert set(took_part) == {SEED, PARTNER}, found


def test_a_parent_brics_cannot_cut_is_refused_by_name():
    from delfin.chemdarwin.space import get_source

    outcome = get_source("brics:build").propose(
        _parents("C", "CC"), random.Random(7))
    assert not outcome.found
    assert "brics:build" in outcome.reason


def test_the_bound_is_reported_when_it_bites():
    """A bounded assembly must not read as a complete sweep."""
    from delfin.chemdarwin.space import BricsSource, ExhaustiveStrategy, build_space

    outcome = BricsSource(max_products=3).propose(
        _parents(SEED, PARTNER), random.Random(7))
    assert len(outcome.found) <= 3
    assert outcome.bounded
    space = build_space([SEED, PARTNER], [BricsSource(max_products=3)],
                        ExhaustiveStrategy(), depth=1, max_molecules=500,
                        rng=random.Random(7))
    assert space.stopped == "sampled", space.stopped


def test_the_record_names_the_bounds_it_ran_under():
    from delfin.chemdarwin.space import get_source

    provenance = get_source("brics:build").record_provenance
    assert provenance["max_products"] >= 1
    assert provenance["max_isomers"] >= 1


def test_the_space_verb_reaches_the_brics_source(tmp_path):
    """Advertised and reachable from the command line."""
    import json

    from delfin.chemdarwin.cli import run_cli

    out = tmp_path / "space"
    rc = run_cli(["space", "--seed", SEED, "--seed", PARTNER,
                  "--source", "brics:build",
                  "--out", str(out), "--depth", "1"])
    assert rc == 0, "the BRICS source is advertised and cannot be reached"
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    assert "brics:build" in json.dumps(record)


def test_the_cap_is_not_crossed_by_the_configurations_of_one_assembly():
    """One assembly can answer several configurations; the cap still holds.

    Measured (2026-12-31): with a cap of 13 the source returned 14 products,
    because the cap was checked only between assemblies.
    """
    from delfin.chemdarwin.space import BricsSource

    source = BricsSource(max_products=13)
    outcome = source.propose(_parents(SEED, PARTNER), random.Random(7))
    assert len(outcome.found) <= 13, len(outcome.found)
    assert outcome.bounded
