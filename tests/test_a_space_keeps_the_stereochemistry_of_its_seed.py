"""A space keeps the stereochemistry of the molecules it names.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a), for the reason each test
names: there :class:`delfin.chemdarwin.space.RuleSetSource` drives the
morphing engine with ``isomeric=False`` -- the dashboard tab's call -- so
every product SMILES comes back with its double-bond configuration stripped,
and the E and the Z form of one skeleton canonicalise onto the same string.

Why this is a defect rather than a preference: the space record names the
molecules a measurement is run on next. For a push-pull chromophore the
configuration of the bridge double bond is not decoration -- the two isomers
differ in the property being searched for -- so a record that cannot tell
them apart names a molecule nobody measured.

The anchor test below passes on the base too: the ``morphing:ruleset``
OPERATOR already asked the engine for isomeric products, which is what makes
the source's flat default a drift between two callers of one engine rather
than a property of the engine.
"""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

#: 4-dimethylamino-4'-nitrostilbene, the textbook push-pull chromophore, in
#: its E form (the form that is made and measured) and its Z form.
E_SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
Z_SEED = "CN(C)c1ccc(/C=C\\c2ccc([N+](=O)[O-])cc2)cc1"

#: One rule, applied away from the bridge: bromination of an aromatic CH.
#: The bridge is untouched by it, so a product that lost the configuration
#: lost it in the plumbing, not in the chemistry.
BROMINATION = "[c&H1:1]>>[c:1]Br\n"


def _rule_file(tmp_path, text: str = BROMINATION):
    path = tmp_path / "one_rule.txt"
    path.write_text(text, encoding="utf-8")
    return path


def _space(seeds, source, depth: int = 1):
    import random

    from delfin.chemdarwin.space import build_space, get_strategy
    return build_space(list(seeds), [source], get_strategy("exhaustive"),
                       depth=depth, rng=random.Random(0))


def _stereo_bonds(smiles: str) -> list[str]:
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, smiles
    return [str(bond.GetStereo()) for bond in mol.GetBonds()
            if str(bond.GetStereo()) != "STEREONONE"]


def test_a_space_product_keeps_the_double_bond_configuration_of_its_parent(
        tmp_path):
    from delfin.chemdarwin.space import RuleSetSource

    space = _space([E_SEED], RuleSetSource(_rule_file(tmp_path)))
    products = [smiles for smiles in space.entries if smiles != E_SEED]
    assert products, "the rule fires on this seed: a space with no product "
    flat = [smiles for smiles in products if not _stereo_bonds(smiles)]
    assert not flat, ("every product of a stereodefined seed keeps the "
                      f"configuration; these did not: {flat[:3]}")


def test_the_e_and_the_z_seed_stay_two_molecules(tmp_path):
    """Control case: the collapse is what a flat product string causes.

    Built from both configurations at once, the two halves of the space
    must not meet. With flat products every product of the E seed equals
    the matching product of the Z seed, so the space holds half as many
    molecules as it names parents for.
    """
    from delfin.chemdarwin.space import RuleSetSource

    rules = _rule_file(tmp_path)
    one = _space([E_SEED], RuleSetSource(rules))
    both = _space([E_SEED, Z_SEED], RuleSetSource(rules))
    products_one = {s for s in one.entries if s != E_SEED}
    products_both = {s for s in both.entries if s not in (E_SEED, Z_SEED)}
    assert len(products_both) == 2 * len(products_one), (
        "each configuration has its own products: "
        f"{len(products_one)} from one seed, {len(products_both)} from two")


def test_the_morphing_operator_source_already_kept_it():
    """The anchor: one engine, two callers, and the operator was right.

    Passes on the base as well -- it is here so a red above names the
    source's default rather than a broken engine or a broken RDKit.
    """
    from delfin.chemdarwin.space import get_source

    source = get_source("operator:morphing:ruleset")
    space = _space([E_SEED], source)
    products = [smiles for smiles in space.entries if smiles != E_SEED]
    assert products, "the shipped rule set reaches something from this seed"
    assert any(_stereo_bonds(smiles) for smiles in products), (
        "the operator asks for isomeric products, so at least one product "
        "of a stereodefined seed carries a configuration")
