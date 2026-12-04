"""The two shipped operators: one mutation, one crossover.

Both are RDKit reaction SMARTS, written here from the reaction classes they
name -- no code from another GA package, and no dependency on one.

Why these two and not a "cut a bond and rejoin" pair: the obvious first
choice was a fragmentation reaction (``[#6;!R:1]-!@[#6;!R:2]>>[#6:1].[#6:2]``),
and it is wrong for a GA that scores whole molecules -- one application
returns two fragments, neither of which is the candidate the parent became.
A mutation must map one parent onto one offspring. The biaryl coupling below
is the reaction that does rejoin two fragments, and it is the crossover.

The operators are the extension point a chemist replaces first: subclass
:class:`ReactionSmartsOperator`, name the reaction, done. The base class
holds the contract the conformance tests check -- run, sanitise, drop
invalid products, never return a parent unchanged, say why when nothing
survives.
"""

from __future__ import annotations

import random
from typing import Sequence

from rdkit import Chem
from rdkit.Chem import AllChem

from .molecule import canonical, mol_from_smiles
from .registry import register_operator
from .types import Candidate, OperatorOutcome

__all__ = [
    "BiarylCrossover",
    "OhToNh2Mutation",
    "ReactionSmartsOperator",
]


class ReactionSmartsOperator:
    """A reaction SMARTS applied to parents, with the offspring filtered.

    Input: parents (as :class:`Candidate`), the run's RNG. Output: an
    :class:`OperatorOutcome` holding only sanitised, canonical products that
    differ from every parent.

    The RNG is accepted and normally unused: a reaction SMARTS is
    deterministic, so an operator that needs a choice (which bond, which of
    several equally good products) draws it from here and stays seedable.
    """

    name: str = ""
    #: The reaction SMARTS, ``reactants>>products``.
    smarts: str = ""
    #: How many parents this operator wants: 1 a mutation, 2+ a crossover.
    arity: int = 1

    def __init__(self) -> None:
        self._reaction = AllChem.ReactionFromSmarts(self.smarts)
        # A product with a bad valence must not abort the whole operator.
        self._reaction.Initialize()

    def apply(self, parents: Sequence[Candidate],
              rng: random.Random) -> OperatorOutcome:
        if len(parents) < self.arity:
            return OperatorOutcome(
                reason=f"{self.name} needs {self.arity} parents, "
                       f"got {len(parents)}")
        mols = []
        for parent in parents[:self.arity]:
            mol = mol_from_smiles(parent.smiles)
            if mol is None:
                return OperatorOutcome(
                    reason=f"parent {parent.smiles!r} is not a molecule")
            mols.append(mol)
        try:
            products = self._reaction.RunReactants(tuple(mols))
        except Exception as exc:  # RDKit raises on some unmatched templates
            return OperatorOutcome(
                reason=f"reaction {self.name} could not run: {exc}")
        if not products:
            return OperatorOutcome(
                reason=f"{self.name} found no site in "
                       f"{', '.join(p.smiles for p in parents[:self.arity])}")

        parent_smiles = {_canonical_parent(p) for p in parents[:self.arity]}
        seen: set[str] = set()
        kept: list[Candidate] = []
        for product_set in products:
            smiles = _join_product(product_set)
            if smiles is None:
                continue
            canon = canonical(smiles)
            if canon is None or canon in seen or canon in parent_smiles:
                continue
            seen.add(canon)
            kept.append(Candidate(
                smiles=canon,
                provenance=tuple(
                    part for parent in parents[:self.arity]
                    for part in parent.provenance
                ) + (self.name,),
            ))
        if not kept:
            return OperatorOutcome(
                raw=len(products),
                reason=f"{self.name} produced {len(products)} product(s), "
                       f"none a valid new molecule")
        return OperatorOutcome(candidates=tuple(kept), raw=len(products))


def _join_product(product_set) -> str | None:
    """One SMILES for a product set: fragments joined, then re-parsed.

    A reaction may legitimately return two fragments (a salt, a leaving
    group). They are joined with ``.`` and the combined string is
    canonicalised, so the candidate is the whole product of the reaction
    rather than one arbitrary piece of it.
    """
    parts = []
    for mol in product_set:
        if mol is None:
            return None
        try:
            # The product carries the reactant's atom map numbers; the run
            # writes them into nothing, but they break canonicalisation
            # equality with an unmapped copy, so they are cleared.
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            parts.append(Chem.MolToSmiles(mol))
        except Exception:
            return None
    return ".".join(parts) if parts else None


def _canonical_parent(parent: Candidate) -> str:
    return canonical(parent.smiles) or parent.smiles


@register_operator
class OhToNh2Mutation(ReactionSmartsOperator):
    """Replace an alcohol's oxygen by nitrogen: R-OH -> R-NH2.

    Chosen because the transform is small, always maps one molecule onto
    one molecule, and changes QED and logP in opposite directions often
    enough that a GA has something to climb -- which is what makes the
    end-to-end path a path and not a random walk.
    """

    name = "mutation:oh_to_nh2"
    smarts = "[CX4:1][OX2H1:2]>>[CX4:1][NH2:2]"
    arity = 1


@register_operator
class BiarylCrossover(ReactionSmartsOperator):
    """Join two aromatic C-H carbons into a biaryl bond.

    A crossover because it needs two parents and the offspring carries a
    substructure of each. It returns many products for two rings (every
    pair of positions), which the base class de-duplicates by canonical
    SMILES and filters against the parents.
    """

    name = "crossover:biaryl"
    smarts = "[cH:1].[cH:2]>>[c:1][c:2]"
    arity = 2
