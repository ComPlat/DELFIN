"""The space record names the reaction that made each molecule.

A finding of an independent review of the space verb: the morphing source
recorded the OPERATOR name where the rule belongs and credited every
molecule it was handed as a parent. With seeds CCO, CCC and benzene, the
amine CCN -- a one-reactant mutation of the alcohol -- was recorded as
"morphing:ruleset" with parents (CCO, CCO, c1ccccc1): an ancestry it never
had, and nothing to reproduce it with. The two single-SMARTS operators,
which the other provenance tests use, could not show this: their rule IS
their name and both parents of a crossover really do take part.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

from delfin.chemdarwin.space import (  # noqa: E402
    build_space, get_source, get_strategy)

SEEDS = ["CCO", "CCC", "c1ccccc1"]


def _space(source_name, **kwargs):
    return build_space(SEEDS, [get_source(source_name)],
                       get_strategy("exhaustive"), depth=1,
                       rng=random.Random(1), **kwargs)


def _origin(space, smiles):
    entry = space.entries.get(smiles)
    assert entry is not None, (
        f"{smiles} is not in the space: {sorted(space.entries)}")
    return entry["origin"]


def test_the_rule_recorded_is_the_reaction_that_fired():
    """Not the name of the source that drove 18 of them."""
    space = _space("operator:morphing:ruleset", max_molecules=20)
    origin = _origin(space, "CCN")
    assert ">>" in origin.rule, (
        f"the record says {origin.rule!r}, which no one can reproduce the "
        f"molecule from")
    assert origin.rule == "[CX4:1][OX2H1:2]>>[CX4:1][NH2:2]"


def test_only_the_molecules_that_took_part_are_parents():
    """A one-reactant mutation of the alcohol has one parent."""
    space = _space("operator:morphing:ruleset", max_molecules=20)
    parents = _origin(space, "CCN").parents
    assert parents == ("CCO",), f"recorded parents: {parents}"


def test_a_crossover_product_names_both_the_molecules_it_joined():
    """CONTROL: a two-reactant rule really does have two parents."""
    space = _space("operator:morphing:ruleset", max_molecules=20)
    origin = _origin(space, "c1ccc(-c2ccccc2)cc1")
    assert origin.parents == ("c1ccccc1", "c1ccccc1")
    assert origin.rule == "[cH:1].[cH:2]>>[c:1][c:2]"


def test_control_a_single_smarts_operator_records_its_own_smarts():
    """CONTROL: unchanged for an operator whose rule is its only rule."""
    space = _space("operator:mutation:oh_to_nh2", max_molecules=20)
    origin = _origin(space, "CCN")
    assert ">>" in origin.rule
    assert origin.parents == ("CCO",)


def test_a_source_that_names_no_parents_is_taken_to_mean_all_of_them():
    """The pair form keeps its meaning: a source need not report parents."""
    from delfin.chemdarwin.space import SourceOutcome

    class _PairSource:
        name = "probe:pairs"
        parents_wanted = 2
        needs_data = None

        def propose(self, parents, rng):
            return SourceOutcome(found=(("CCOCC", "probe"),), raw=1)

    space = build_space(["CCO", "CCC"], [_PairSource()],
                        get_strategy("exhaustive"), depth=1,
                        rng=random.Random(1), max_molecules=20)
    origin = _origin(space, "CCOCC")
    assert sorted(origin.parents) == ["CCC", "CCO"], (
        "a source that reports no parents is taken at its word that all "
        "the molecules it was given took part")
