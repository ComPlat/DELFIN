"""The shipped isostere rule set: every rule loads, and every rule fires.

``delfin/chemdarwin/rules/isosteres.txt`` is DATA, not code: the rule-set
space source reads it by path (``ruleset:<path>``) and the dashboard offers
it the way it offers ``organic.txt``. A rule file is edited by hand, and the
two ways a hand edit goes wrong are a line RDKit cannot compile and a line
RDKit compiles to a pattern that matches nothing a chromophore has. The
loader already refuses the first (``rules.load_rule_file`` raises with the
line number). Nothing refuses the second: a rule that never fires loads,
registers as an operator, and quietly contributes nothing to every space
built from the file.

So this suite holds the file to the claim its header makes -- that these are
the published replacements for push-pull chromophores -- by firing each rule
at the chromophores the header names. The seeds below are the reference
systems of the literature the header cites: DANS and its aldehyde, the
weaker donors it ladders up from, the dicyanovinyl acceptor it ladders up
to, a carbazole emitter for the TADF side, and the two saturated groups the
classic tables replace.

What would make each test fail: a rule whose SMARTS no longer compiles, a
rule that matches none of these systems, a count header that no longer
matches the rules under it, two rules that carry the same comment (the
registry refuses the duplicate and the whole file stops loading), or the
file being moved out of the package.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.chemdarwin import rules as rules_module
from delfin.chemdarwin import space

pytest.importorskip("rdkit")

#: The reference systems the file header cites, by the name they go under.
SEEDS = {
    "DANS": "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "the aldehyde of DANS": "CN(C)c1ccc(/C=C/c2ccc(C=O)cc2)cc1",
    "the methoxy donor": "COc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "the primary amine donor": "Nc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "the dicyanovinyl acceptor": "CN(C)c1ccc(/C=C/c2ccc(C=C(C#N)C#N)cc2)cc1",
    "a carbazole emitter": "N#Cc1ccc(N2c3ccccc3-c3ccccc32)cc1",
    "a methyl ester acceptor": "COC(=O)c1ccc(/C=C/c2ccc(N(C)C)cc2)cc1",
    "a tert-butyl donor": "CC(C)(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
}


def shipped() -> Path:
    """The shipped isostere file, by the loader's own directory."""
    return rules_module.shipped_rules_dir() / "isosteres.txt"


def loaded() -> list[rules_module.Rule]:
    """Every rule in the shipped file, in file order."""
    return rules_module.load_rule_file(shipped())


def test_the_shipped_isostere_file_loads():
    """The loader reads it: a malformed line would raise with its number."""
    found = loaded()
    assert found, f"{shipped()} holds no rules"


def test_the_declared_count_matches_the_rules_under_it():
    """A truncated copy must fail at load, which needs the count to be true."""
    text = shipped().read_text(encoding="utf-8")
    declared = [line for line in text.splitlines()
                if line.strip().startswith("# rules:")]
    assert len(declared) == 1, (
        f"{shipped()} declares its count {len(declared)} times; the loader "
        f"reads the last one, so more than one is a silent disagreement")
    assert int(declared[0].split(":", 1)[1]) == len(loaded()), (
        f"{declared[0]!r} does not match the {len(loaded())} rules in the file")


def test_every_rule_is_a_one_reactant_reaction():
    """A two-reactant template in this file would never be handed a partner."""
    wrong = [(rule.line_number, rule.comment, rule.arity)
             for rule in loaded() if rule.arity != 1]
    assert not wrong, (
        f"these rules do not take exactly one reactant: {wrong}; the rule-set "
        f"source applies a rule to one parent, so a second template never "
        f"receives a molecule and the rule cannot fire")


def test_no_two_rules_carry_the_same_comment():
    """The comment names the operator, and the registry refuses a duplicate."""
    comments = [rule.comment for rule in loaded()]
    repeated = sorted({name for name in comments if comments.count(name) > 1})
    assert not repeated, (
        f"these comments appear more than once: {repeated}; "
        f"register_rule_file would refuse the second and the file would "
        f"stop loading as a whole")


@pytest.mark.parametrize("line_number", [rule.line_number for rule in
                                         rules_module.load_rule_file(
                                             rules_module.shipped_rules_dir()
                                             / "isosteres.txt")])
def test_each_rule_fires_on_one_of_the_reference_systems(line_number):
    """A rule that matches none of them contributes nothing to any space."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    rule = next(r for r in loaded() if r.line_number == line_number)
    reaction = AllChem.ReactionFromSmarts(rule.smarts)
    assert reaction is not None, f"line {line_number} does not compile"
    fired: dict[str, str] = {}
    for name, smiles in SEEDS.items():
        parent = Chem.MolFromSmiles(smiles)
        assert parent is not None, f"the test's own seed {name} does not read"
        for products in reaction.RunReactants((parent,)):
            for product in products:
                try:
                    Chem.SanitizeMol(product)
                except Exception:
                    continue
                fired[name] = Chem.MolToSmiles(product)
    assert fired, (
        f"line {line_number} ({rule.comment}) fires on none of "
        f"{sorted(SEEDS)}: it would load, register as an operator, and "
        f"contribute nothing to every space built from this file")


def test_the_space_source_reads_the_shipped_file_by_path():
    """The file is reached the way a run reaches it: ruleset:<path>."""
    import random

    source = space.get_source(f"ruleset:{shipped()}", None)
    built = space.build_space([SEEDS["DANS"]], [source],
                              space.ExhaustiveStrategy(), depth=1,
                              rng=random.Random(20261231))
    products = [smiles for smiles in built.molecules()
                if smiles not in built.seeds]
    assert products, "the shipped rule set found nothing around DANS"
    stats = built.per_source[source.name]
    assert stats["provenance"]["sha256"], (
        "the record does not name the bytes the rules were compiled from")


def test_the_acceptor_ladder_reaches_the_dicyanovinyl_acceptor():
    """The ladder's point: the aldehyde is condensed, not merely decorated."""
    import random

    source = space.get_source(f"ruleset:{shipped()}", None)
    built = space.build_space([SEEDS["the aldehyde of DANS"]], [source],
                              space.ExhaustiveStrategy(), depth=1,
                              rng=random.Random(20261231))
    assert SEEDS["the dicyanovinyl acceptor"] in built.molecules(), (
        "the Knoevenagel rule did not reach the dicyanovinyl acceptor from "
        "the aldehyde; that condensation is the step the ladder exists for")


def test_the_file_registers_one_operator_per_rule():
    """Registration is how a run draws these rules in the GA, not only space."""
    from delfin.chemdarwin import registry

    names = rules_module.register_rule_file(shipped())
    try:
        assert len(names) == len(loaded()), (
            f"{len(names)} operators for {len(loaded())} rules")
        assert len(set(names)) == len(names), f"duplicate names: {names}"
    finally:
        for name in names:
            registry.unregister_operator(name)


#: Substrates a named rule must leave alone. Each carries something that an
#: unspecific pattern would mistake for the group the comment names -- an
#: aryl acetate or a longer ether for a methoxy, an N-methyl amide or a
#: diethylamino or an aryl ammonium for a dimethylamino. The products of
#: such a match are not the exchange the comment names: the matched atoms
#: are unmapped, so the acyl group or the second ring goes with them.
NOT_THEIRS = {
    "donor ladder: methoxy to dimethylamino": (
        "CC(=O)Oc1ccccc1", "c1ccccc1OCOc1ccccc1", "CCOc1ccccc1"),
    "donor exchange: dimethylamino to diphenylamino": (
        "CC(=O)N(C)c1ccccc1", "CCN(CC)c1ccccc1", "C[N+](C)(C)c1ccccc1"),
    "donor ladder: dimethylamino to pyrrolidino": (
        "CC(=O)N(C)c1ccccc1", "CCN(CC)c1ccccc1", "C[N+](C)(C)c1ccccc1"),
    "donor exchange: dimethylamino to carbazol-9-yl": (
        "CC(=O)N(C)c1ccccc1", "CCN(CC)c1ccccc1", "C[N+](C)(C)c1ccccc1"),
    "donor weakening: dimethylamino to morpholino": (
        "CC(=O)N(C)c1ccccc1", "CCN(CC)c1ccccc1", "C[N+](C)(C)c1ccccc1"),
}


@pytest.mark.parametrize("comment,substrate",
                         [(comment, substrate)
                          for comment, group in NOT_THEIRS.items()
                          for substrate in group])
def test_a_named_rule_does_not_fire_on_a_substrate_without_its_group(
        comment, substrate):
    """An unspecific pattern deletes what it matched: N(C)C ate an acyl group."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    rule = next(r for r in loaded() if r.comment == comment)
    reaction = AllChem.ReactionFromSmarts(rule.smarts)
    parent = Chem.MolFromSmiles(substrate)
    assert parent is not None, f"the test's own substrate {substrate} does not read"
    made = []
    for products in reaction.RunReactants((parent,)):
        for product in products:
            try:
                Chem.SanitizeMol(product)
            except Exception:
                continue
            made.append(Chem.MolToSmiles(product))
    assert not made, (
        f"{comment!r} fires on {substrate}, which carries no such group, and "
        f"answers {sorted(set(made))}: the matched atoms are unmapped, so "
        f"whatever hung on them was deleted with them")


def test_the_azo_rule_leaves_the_new_bridge_without_a_configuration():
    """A reaction SMARTS carries no E/Z across; the record must not invent one."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    rule = next(r for r in loaded()
                if r.comment == "bridge isostere: vinylene to azo")
    reaction = AllChem.ReactionFromSmarts(rule.smarts)
    parent = Chem.MolFromSmiles(SEEDS["DANS"])
    products = reaction.RunReactants((parent,))
    made = []
    for group in products:
        for product in group:
            Chem.SanitizeMol(product)
            made.append(Chem.MolToSmiles(product))
    assert made, "the azo rule found nothing on DANS"
    for smiles in made:
        mol = Chem.MolFromSmiles(smiles)
        azo = [bond for bond in mol.GetBonds()
               if bond.GetBondType() == Chem.BondType.DOUBLE
               and bond.GetBeginAtom().GetSymbol() == "N"
               and bond.GetEndAtom().GetSymbol() == "N"]
        assert len(azo) == 1, f"{smiles} does not carry one azo bond"
        assert azo[0].GetStereo() == Chem.BondStereo.STEREONONE, (
            f"{smiles} claims a configuration the rule did not establish")


def test_the_configuration_source_fills_in_what_the_azo_rule_left_open():
    """The two sources compose: the rule set exchanges, stereo:enumerate assigns."""
    import random

    from rdkit import Chem

    rule = next(r for r in loaded()
                if r.comment == "bridge isostere: vinylene to azo")
    from rdkit.Chem import AllChem

    reaction = AllChem.ReactionFromSmarts(rule.smarts)
    product = reaction.RunReactants((Chem.MolFromSmiles(SEEDS["DANS"]),))[0][0]
    Chem.SanitizeMol(product)
    flat = Chem.MolToSmiles(product)
    source = space.get_source("stereo:enumerate", None)
    from delfin.chemdarwin.types import Candidate

    outcome = source.propose([Candidate(smiles=flat)], random.Random(1))
    configured = sorted(found[0] for found in outcome.found)
    assert len(configured) == 2, (
        f"stereo:enumerate answered {configured} for the azo product; both "
        f"configurations of one double bond were expected")
    assert all("/" in smiles or "\\" in smiles for smiles in configured), (
        f"{configured} carries no configuration")
