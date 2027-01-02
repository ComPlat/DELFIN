"""Matched molecular pairs: the transformations a data set already made.

The curated rule file (``rules/isosteres.txt``) says which replacements the
literature makes. This module says which replacements a SET OF MOLECULES
makes -- the same kind of knowledge, read off data instead of written down,
which is what matched molecular pair analysis is for (Hussain and Rea,
*J. Chem. Inf. Model.* **50**, 339 (2010); the indexing and the size
discipline follow mmpdb, Dalke, Hert and Kramer, *J. Chem. Inf. Model.*
**58**, 902 (2018)).

The algorithm is theirs and the implementation is this package's own, over
RDKit's ``rdMMPA`` fragmenter, so no new dependency enters for it:

1. cut every molecule of the set at each single acyclic bond (one cut);
2. call the larger half the CONTEXT and the smaller half the VARIABLE part,
   and index the variable parts by their context;
3. a context seen with two different variable parts is a matched pair, and
   the ordered pair of variable parts is a transformation;
4. count in how many distinct contexts each transformation was seen -- its
   SUPPORT -- and keep the ones seen often enough.

What the support is for: a transformation seen in one context is an
observation about one molecule, and a space built from those is the junk
this package exists to avoid. The default floor is two distinct contexts,
and the record names the floor the space was built with.

NOT built here: multi-cut pairs (two and three cuts, which mmpdb indexes
and which need the context to carry two attachment points), property deltas
(this package measures the property itself, so a mined delta would be a
second answer to the question the oracle answers), and any database format.
The input is a file of SMILES, one per line, because that is what a user
has.
"""

from __future__ import annotations

import hashlib
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMMPA

from .molecule import canonical

__all__ = ["DEFAULT_MAX_VARIABLE_HEAVY", "DEFAULT_MIN_SUPPORT",
           "MatchedPairError", "Transformations", "apply_transformations",
           "load_molecules_with_digest", "mine_transformations"]

#: How many distinct contexts a transformation must appear in before it is
#: offered. Two is the lowest number that is not a single observation.
DEFAULT_MIN_SUPPORT = 2

#: The largest variable part, in heavy atoms, a pair may exchange. mmpdb
#: bounds this for the same reason: beyond it the "transformation" is the
#: whole molecule and the context is a handle.
DEFAULT_MAX_VARIABLE_HEAVY = 13

#: RDKit's fragmenter takes a bound on how many bonds it will consider and
#: answers NOTHING for a molecule that has more -- its default is 20, which
#: a C21 chain already exceeds, so a long-chain series mined to zero
#: transformations while every variable part was one atom. The bound here is
#: generous and explicit, and a molecule that still exceeds it is counted
#: rather than dropped in silence.
MAX_CUT_BONDS = 100

#: Lines longer than this are refused with their number rather than read:
#: a binary file handed to a SMILES reader otherwise arrives as one
#: unreadable line per megabyte.
MAX_SMILES_LINE_BYTES = 4096


class MatchedPairError(ValueError):
    """A molecule file that cannot be read, with its line number."""


def load_molecules_with_digest(path: "str | Path") -> tuple[tuple[str, ...],
                                                            str]:
    """The canonical molecules in *path*, and the sha256 of its bytes.

    The format is the one a user already has: one SMILES per line, an
    optional name after whitespace, ``#`` for a comment, blank lines
    ignored. A line RDKit cannot read is refused with its 1-based number,
    because a file read half-silently is a mined table nobody can trace.
    """
    target = Path(path)
    try:
        raw = target.read_bytes()
    except OSError as exc:
        raise MatchedPairError(f"{target}: {exc}") from exc
    digest = hashlib.sha256(raw).hexdigest()
    molecules: list[str] = []
    seen: set[str] = set()
    for number, line in enumerate(raw.split(b"\n"), start=1):
        if len(line) > MAX_SMILES_LINE_BYTES:
            raise MatchedPairError(
                f"{target}:{number}: the line is {len(line)} bytes, over the "
                f"{MAX_SMILES_LINE_BYTES} this reader accepts")
        try:
            text = line.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise MatchedPairError(
                f"{target}:{number}: not UTF-8 text") from exc
        # The comment separator is a SPACE and a hash, never a bare hash:
        # "#" is a triple bond in SMILES, and splitting on it truncated
        # every nitrile in the file -- measured on the isostere campaign's
        # own output, whose third line is a benzonitrile.
        if text.lstrip().startswith("#"):
            continue
        text = text.split(" #", 1)[0].strip()
        if not text:
            continue
        smiles = text.split()[0]
        key = canonical(smiles)
        if key is None:
            raise MatchedPairError(
                f"{target}:{number}: {smiles!r} is not a molecule RDKit "
                f"can read")
        if key in seen:
            continue
        seen.add(key)
        molecules.append(key)
    if not molecules:
        raise MatchedPairError(f"{target}: no molecule in the file")
    return tuple(molecules), digest


def _heavy_atoms(smiles: str) -> int:
    """Heavy atoms in a fragment SMILES, attachment point excluded."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1
               and atom.GetSymbol() != "*")


def _one_attachment(mol) -> bool:
    """Exactly one dummy atom, labelled 1, which is what molzip joins on."""
    dummies = [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]
    return len(dummies) == 1 and dummies[0].GetAtomMapNum() == 1


def _joined_cleanly(mol) -> bool:
    """One connected molecule with no attachment point left over.

    molzip does not raise when the labels do not match: it answers the two
    pieces side by side, dummy atoms and all, and that passed
    canonicalisation as a "product" -- measured on a hand-built table whose
    replacement carried no attachment point, where ethanol plus "N" was
    reported as the product CC[*:1].N.
    """
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return False
    return len(Chem.GetMolFrags(mol)) == 1


def _one_cut_pairs(smiles: str) -> list[tuple[str, str]]:
    """Every (context, variable) pair of ONE acyclic cut of *smiles*.

    ``rdMMPA.FragmentMol`` with one cut answers an empty core and both
    halves in its chain string, so the halves are separated here and the
    larger one is called the context -- the convention matched-pair
    analysis uses, and the one that keeps a transformation a change TO a
    molecule rather than a change OF it.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    pairs: list[tuple[str, str]] = []
    for _core, chains in rdMMPA.FragmentMol(mol, maxCuts=1,
                                            maxCutBonds=MAX_CUT_BONDS,
                                            resultsAsMols=False):
        halves = [half for half in chains.split(".") if half]
        if len(halves) != 2:
            continue
        first, second = halves
        if _heavy_atoms(first) >= _heavy_atoms(second):
            context, variable = first, second
        else:
            context, variable = second, first
        pairs.append((context, variable))
    return pairs


class Transformations:
    """The mined table: which variable part becomes which, how often.

    Attributes:
        table: variable part -> ((replacement, support), ...), the
            replacements ordered by support and then by text, so a mined
            space is the same space on a second run.
        molecules: how many distinct molecules were read.
        contexts: how many contexts carried more than one variable part.
        pairs: how many ordered transformations passed the support floor.
        min_support: the floor they passed.
        max_variable_heavy: the size bound the variable parts were under.
    """

    __slots__ = ("table", "molecules", "contexts", "uncut", "pairs",
                 "min_support", "max_variable_heavy")

    def __init__(self, table, *, molecules: int, contexts: int,
                 min_support: int, max_variable_heavy: int,
                 uncut: int = 0) -> None:
        self.table = table
        self.molecules = molecules
        self.contexts = contexts
        #: Molecules no cut reached: no single acyclic bond, or more cut
        #: bonds than the fragmenter accepts.
        self.uncut = uncut
        self.pairs = sum(len(values) for values in table.values())
        self.min_support = min_support
        self.max_variable_heavy = max_variable_heavy


def mine_transformations(molecules, *, min_support: int = DEFAULT_MIN_SUPPORT,
                         max_variable_heavy: int = DEFAULT_MAX_VARIABLE_HEAVY
                         ) -> Transformations:
    """The transformations *molecules* already contain.

    A pair is counted once per CONTEXT, not once per molecule pair: two
    molecules differing in the same way at the same site are one
    observation, and counting them twice would let a duplicated entry in a
    file buy a transformation its data does not support.
    """
    if int(min_support) < 1:
        raise ValueError("a support floor below one accepts every pair")
    by_context: dict[str, set[str]] = defaultdict(set)
    read = 0
    uncut = 0
    for smiles in molecules:
        read += 1
        pairs = _one_cut_pairs(smiles)
        if not pairs:
            # Either the molecule has no single acyclic bond (benzene) or
            # it has more cut bonds than the fragmenter accepts. Counted,
            # because a molecule that contributed nothing to the table is
            # not the same as a molecule that was never read.
            uncut += 1
        for context, variable in pairs:
            if _heavy_atoms(variable) > int(max_variable_heavy):
                continue
            by_context[context].add(variable)
    support: dict[tuple[str, str], int] = Counter()
    shared = 0
    for variants in by_context.values():
        if len(variants) < 2:
            continue
        shared += 1
        for left in variants:
            for right in variants:
                if left != right:
                    support[(left, right)] += 1
    table: dict[str, tuple[tuple[str, int], ...]] = {}
    grouped: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for (left, right), count in support.items():
        if count >= int(min_support):
            grouped[left].append((right, count))
    for left, values in grouped.items():
        table[left] = tuple(sorted(values, key=lambda item: (-item[1],
                                                            item[0])))
    return Transformations(table, molecules=read, contexts=shared,
                           uncut=uncut, min_support=int(min_support),
                           max_variable_heavy=int(max_variable_heavy))


def apply_transformations(smiles: str, transformations: Transformations, *,
                          max_products: int
                          ) -> tuple[list[tuple[str, str, int]], int, int]:
    """Apply the mined table to *smiles*.

    Returns ``(products, attempted, omitted)``, where a product is
    ``(smiles, rule, support)`` and *omitted* counts the products the cap
    stopped -- a space whose source truncated in silence is not the space
    its record claims.
    """
    products: list[tuple[str, str, int]] = []
    attempted = 0
    omitted = 0
    seen: set[str] = set()
    parent_key = canonical(smiles)
    for context, variable in _one_cut_pairs(smiles):
        replacements = transformations.table.get(variable, ())
        if not replacements:
            continue
        left = Chem.MolFromSmiles(context)
        if left is None or not _one_attachment(left):
            continue
        for replacement, support in replacements:
            attempted += 1
            right = Chem.MolFromSmiles(replacement)
            if right is None or not _one_attachment(right):
                continue
            try:
                joined = Chem.molzip(left, right)
            except (ValueError, RuntimeError):
                continue
            if not _joined_cleanly(joined):
                continue
            product = canonical(Chem.MolToSmiles(joined))
            if product is None or product == parent_key or product in seen:
                continue
            # Counted AFTER the product is built and found new: the check
            # used to come first, so a further rule application raised
            # "omitted" even when it would only have produced a duplicate,
            # and a cap that stopped nothing claimed a truncated space.
            if len(products) >= int(max_products):
                # Remembered as well as counted: two cuts can reach the
                # same product, and a cap that stopped both of them
                # stopped ONE molecule, not two.
                seen.add(product)
                omitted += 1
                continue
            seen.add(product)
            products.append(
                (product, f"{variable} >> {replacement}", int(support)))
    return products, attempted, omitted
