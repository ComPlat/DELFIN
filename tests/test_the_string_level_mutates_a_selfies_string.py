"""The string level: a SELFIES token edit as a space source.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a) and on the commit before
this one: there is no :mod:``delfin.chemdarwin.strings`` and
``get_source("selfies:mutate")`` raises ``KeyError``.

What this level is, and what it is not. Every SELFIES token sequence decodes
to a valid molecule (Krenn et al., *Mach. Learn.: Sci. Technol.* 1, 045024
(2020)), so a random edit of the string is a random MOLECULE rather than a
parse error, and the edit set used here is STONED's (Nigam, Pollice, Krenn,
dos Passos Gomes, Aspuru-Guzik, *Chem. Sci.* 12, 7079 (2021)), implemented
from the paper because the authors' repository carries no licence file.
That makes the level WIDE, not SAFE: measured on
4-dimethylamino-4'-nitrostilbene (2026-12-26), 200 draws give 113 distinct
molecules, most of them valid and no longer chromophores -- dearomatised
rings, phosphines, carbenium ions. Under a chromophore constraint set (the
two aryl rings and the two end groups protected, exotic elements and
cumulenes forbidden) the same 200 draws leave 7 molecules and 172 refusals,
and the 7 are variants a chemist recognises. The method is offered; the
constraint is what makes it worth measuring, and the two are separate
decisions.

The ``selfies`` package (Apache-2.0) is neither shipped nor installed by
DELFIN, so the refusal paths run everywhere and the proposal paths skip
where the package is absent -- the same discipline the CReM suite has.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the space canonicalises with RDKit")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: A chromophore constraint set: what must survive, and what may not appear.
PROTECTED = ["c1ccccc1", "N(C)C", "[N+](=O)[O-]"]
FORBIDDEN = ["[B,P,Si,Se,se,p,b]", "[C+1,C-1,c+1,c-1]", "[#6]=[#6]=[#6]"]


def _space_module():
    from delfin.chemdarwin import space
    return space


def _candidate(smiles: str):
    from delfin.chemdarwin.space import Candidate
    return Candidate(smiles=smiles, provenance=("seed",))


def test_the_string_source_is_in_the_registry_and_needs_no_data():
    """It is offered by name, and what it can lack is a package, not data.

    A source whose ``needs_data`` were set would be refused up front by
    ``build_space``; this one is refused at propose time instead, because
    installing a package is the operator's step and the refusal must name
    it where it happens.
    """
    space = _space_module()
    assert "selfies:mutate" in space.source_names()
    source = space.get_source("selfies:mutate")
    assert source.name == "selfies:mutate"
    assert source.needs_data is None
    assert source.parents_wanted == 1


def test_an_unknown_kind_or_alphabet_is_refused_by_name():
    space = _space_module()
    with pytest.raises(KeyError) as caught:
        space.SelfiesSource("interpolate")
    assert "mutate" in str(caught.value)
    with pytest.raises(KeyError) as caught:
        space.SelfiesSource("mutate", alphabet="everything")
    assert "parent" in str(caught.value) and "robust" in str(caught.value)


def test_without_the_package_the_source_refuses_by_name(monkeypatch):
    """No proposal, no traceback: a reason naming the package and licence."""
    from delfin.chemdarwin import strings
    from delfin.chemdarwin.space import SelfiesSource

    monkeypatch.setattr(strings, "selfies_importable", lambda: False)
    outcome = SelfiesSource().propose([_candidate(SEED)], random.Random(0))
    assert not outcome.found
    assert "selfies" in outcome.reason
    assert "Apache-2.0" in outcome.reason, outcome.reason


def test_the_record_names_the_draw_the_space_was_built_with():
    """Alphabet, edits and draws go into the record: two spaces built with
    different settings are different spaces, and the setting is not
    recoverable from the molecules."""
    from delfin.chemdarwin.space import SelfiesSource

    record = SelfiesSource("mutate", alphabet="robust", edits=2,
                           proposals=5).record_provenance
    assert record["package"] == "selfies"
    assert record["alphabet"] == "robust"
    assert record["edits"] == 2
    assert record["proposals"] == 5
    assert "version" in record


def test_the_edits_are_the_three_the_method_published():
    """Replace, insert, delete -- and delete is withheld where there is one
    token left, which is why the kinds are filtered per draw."""
    from delfin.chemdarwin.strings import EDIT_KINDS

    assert set(EDIT_KINDS) == {"replace", "insert", "delete"}


# ---------------------------------------------------------------------------
# the proposal paths, which need the real package
# ---------------------------------------------------------------------------

def test_a_mutant_is_a_valid_molecule_and_the_rule_names_the_edit():
    pytest.importorskip("selfies", reason="the string level needs selfies")
    from rdkit import Chem

    from delfin.chemdarwin.strings import mutate, tokens_of

    tokens = tokens_of(SEED)
    assert len(tokens) > 10, tokens
    rng = random.Random(0)
    seen = 0
    for _ in range(20):
        product, rule = mutate(SEED, rng)
        if product is None:
            continue
        seen += 1
        assert Chem.MolFromSmiles(product) is not None, product
        assert rule.startswith("selfies: ")
        assert "@" in rule, rule
    assert seen > 10, "most draws decode, which is the point of SELFIES"


def test_the_same_seed_gives_the_same_space_twice():
    pytest.importorskip("selfies", reason="the string level needs selfies")
    space = _space_module()

    def build():
        source = space.SelfiesSource("mutate", proposals=12)
        return set(space.build_space(
            [SEED], [source], space.get_strategy("exhaustive"), depth=1,
            rng=random.Random(7)).entries)

    assert build() == build()


def test_the_constraints_are_what_make_this_level_usable():
    """The measurement the module docstring carries, as a test.

    Not the exact counts -- those move with the grammar version -- but the
    three properties that must hold: the constrained space is a subset of
    the unconstrained one, every molecule in it still carries what was
    protected and none of it carries what was forbidden, and the record
    says how many were refused.
    """
    pytest.importorskip("selfies", reason="the string level needs selfies")
    from rdkit import Chem

    space = _space_module()

    def build(gate):
        source = space.SelfiesSource("mutate", proposals=60)
        built = space.build_space([SEED], [source],
                                  space.get_strategy("exhaustive"), depth=1,
                                  rng=random.Random(0), gate=gate)
        row = space.space_record(built, {})["sources"][0]
        return set(built.entries), row

    wide, _ = build(None)
    narrow, row = build(space.Gate(protected=PROTECTED, forbidden=FORBIDDEN))
    assert narrow <= wide
    assert len(narrow) < len(wide), (
        "a constraint set that refuses nothing would not be a measurement")
    assert row["blocked"] > 0
    for smiles in narrow - {SEED}:
        mol = Chem.MolFromSmiles(smiles)
        for smarts in PROTECTED:
            assert mol.HasSubstructMatch(Chem.MolFromSmarts(smarts)), (
                f"{smiles} passed the gate without {smarts}")
        for smarts in FORBIDDEN:
            assert not mol.HasSubstructMatch(Chem.MolFromSmarts(smarts)), (
                f"{smiles} passed the gate carrying {smarts}")
