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
from pathlib import Path
from typing import Sequence

from rdkit import Chem
from rdkit.Chem import AllChem

from . import morphing
from .molecule import canonical, mol_from_smiles
from .registry import register_operator
from .types import Candidate, OperatorOutcome

__all__ = [
    "BiarylCrossover",
    "OhToNh2Mutation",
    "ReactionSmartsOperator",
    "RuleSetMorphingOperator",
]

#: The library's two shipped operator reactions live in a rule FILE like any
#: other: ``delfin/chemdarwin/rules/morphing_default.txt``, read by the
#: loader in ``rules.py``. ``default_rules_text`` returns its engine text
#: and caches it; ``DEFAULT_RULES`` is that text, kept as the name callers
#: (and the reachability measurement of the engine over the same chemistry)
#: already use. It is NO LONGER a hand-typed copy of the two operators'
#: SMARTS: the file is the one source, and
#: tests/test_the_shipped_rule_sets_have_one_source.py pins the file's two
#: lines against ``OhToNh2Mutation.smarts`` and ``BiarylCrossover.smarts``,
#: so the two cannot drift apart silently.
DEFAULT_RULES_FILE = "morphing_default"

_ruleset_cache: dict[str, str] = {}


def default_rules_text() -> str:
    """The shipped default rule set, read from its file by the loader.

    A malformed or truncated file raises ``RuleFileError`` here -- at the
    first read, with the file and the 1-based line -- which is the loader's
    guarantee, not a second one.
    """
    return ruleset_text(DEFAULT_RULES_FILE)


def ruleset_text(name: str) -> str:
    """The engine box text of a NAMED rule set, read by the loader.

    A name is either a shipped rule-set name (``morphing_default``, the
    file of that name under ``delfin/chemdarwin/rules/``) or a path to a
    rule file. Both go through :func:`delfin.chemdarwin.rules.load_rule_file`
    -- there is one loader -- and the result is cached per name, so a GA
    that proposes thousands of times reads and compiles the file once.
    """
    cached = _ruleset_cache.get(name)
    if cached is not None:
        return cached
    from . import rules as _rules

    candidate = _rules.shipped_rules_dir() / f"{name}.txt"
    path = candidate if candidate.is_file() else Path(name)
    loaded = _rules.load_rule_file(path)
    text = "\n".join(rule.smarts for rule in loaded)
    _ruleset_cache[name] = text
    return text


#: The shipped default rule set as box text -- the file's content (see
#: ``DEFAULT_RULES_FILE``).
DEFAULT_RULES = default_rules_text()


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


@register_operator
class RuleSetMorphingOperator:
    """The dashboard's morphing engine, driven for one breeding proposal.

    Where the two shipped operators are one hard-coded SMARTS each, this
    one drives :func:`delfin.chemdarwin.morphing.apply_rules` — many
    rules, iterations (products re-enter the next round inside a single
    ``apply``), per-rule forbidden/protected patterns, and the three
    seed-relative validity guards. One engine, one copy of the loop: the
    dashboard's Run button and this operator run the same function.

    The contract differs from ``ReactionSmartsOperator`` in one honest
    way: ``arity = 3``. The engine consumes a seed and, for rules that
    need two reactants (the shipped crossover; RDKit refuses a one-molecule
    call on a two-template rule), partner molecules. ``parents[0]`` is the
    seed, ``parents[1:]`` the partners. Three is also the registry's
    documented way to stay out of the default run (``run._fits`` skips
    arity > 2), which matters: the default route's reachable set is
    pinned at nine, and this operator changes it — so it is reached by an
    explicit ``delfin chemdarwin run --operators morphing:ruleset``,
    never by silently widening every existing run.

    Defaults are GA-appropriate, not the dashboard's: ``keep_rings`` is
    off (the shipped crossover grows rings too), ``iterations`` is 3 so
    one proposal can be a short search, and the growth cap stays on.
    """

    name = "morphing:ruleset"
    arity = 3
    #: The NAMED rule set this operator drives: a shipped rule-set name or
    #: a rule-file path, read by the loader (see :func:`ruleset_text`). One
    #: way in, not two: the rule set is a named file like every other, no
    #: longer a module constant the shipped SMARTS retype by hand.
    #: ``DEFAULT_RULES`` stays as the module's text of that file.
    rule_set: str = DEFAULT_RULES_FILE
    #: Explicit box text overriding the named rule set (a subclass or a
    #: caller that supplies its own rules directly); ``None`` means "use
    #: ``rule_set``". An empty string here is an explicit EMPTY rule set —
    #: a recorded failure, not a fallback to the default.
    rules: str | None = None
    iterations = 3
    keep_rings = False
    # How many products one proposal may produce before the engine stops.
    # Not a taste: measured on this route with no ceiling, one proposal at
    # iterations=3 produced 672033 raw products in 253 s for two usable
    # children, and a budget-50 run spent its wall clock inside breeding
    # instead of inside the oracle. The engine's heavy-atom cap bounds how
    # big a product is, never how many there are, and every survivor of a
    # round re-enters the next -- so the ceiling belongs here, where the
    # run's work is paid for. The dashboard keeps no ceiling (None): a
    # person waits for their own click, a GA run must not.
    max_products = 200

    def apply(self, parents, rng):
        """Seed with parents[0], partner multi-reactant rules with the rest.

        The RNG is accepted and unused: the engine is deterministic by
        construction, which is what the run's determinism record checks.
        """
        if len(parents) < self.arity:
            return OperatorOutcome(
                reason=f"{self.name} needs {self.arity} parents, "
                       f"got {len(parents)}")
        if not isinstance(rng, random.Random):
            # An assert is not an argument check: python -O removes it, and
            # the run then proceeded with whatever it was handed. The rest
            # of the package answers a wrong argument with ValueError, and
            # the run's route turns that into a recorded refusal.
            raise ValueError(
                f"{self.name}: the run's RNG must be passed to the "
                f"operator, got {type(rng).__name__}")
        # The rule set resolves through the loader (see rule_set); an
        # explicit `rules` text overrides it. Resolution is inside the try
        # below: a named file that cannot load raises RuleFileError (a
        # ValueError), which the except turns into a recorded failure --
        # run.py calls apply() bare, and a configuration mistake must not
        # abort a run that is otherwise healthy.
        seed = parents[0]
        partner_parents = parents[1:self.arity]
        partners = tuple(p.smiles for p in partner_parents)
        try:
            box = self.rules if self.rules is not None \
                else ruleset_text(self.rule_set)
            # parse_rules inside the try: a rule set that is empty or holds
            # only labels raised straight out of apply() while a malformed
            # reaction became a recorded failure, so one configuration
            # mistake aborted the whole run and the other did not.
            rule_lines = morphing.parse_rules(box)
            partners_map = {line: partners for line in rule_lines}
            result = morphing.apply_rules(
                seed.smiles, box, iterations=self.iterations,
                keep_rings=self.keep_rings, partners=partners_map,
                max_products=self.max_products,
                # The GA scores the molecules it is handed, so the strings
                # it builds candidates from must BE those molecules:
                # stereochemistry and isotopes kept, a multi-template
                # product set kept whole (and then judged by the
                # fragmentation guard), and the pattern filters read
                # against the seed so they hold across rounds.
                isomeric=True, join_products=True,
                filters_from_seed=True)
        except ValueError as exc:
            raw = sum(getattr(exc, "counters", {}).values())
            return OperatorOutcome(raw=raw,
                                   reason=f"{self.name}: {exc}")
        parent_smiles = {_canonical_parent(p) for p in parents[:self.arity]}
        # Which parent a partner SMILES belongs to, so a child inherits the
        # history of the molecules that MADE it. Before this every survivor
        # carried all three parents' provenance, including partners that
        # took no part in its rule: a one-reactant mutation of ethanol
        # claimed a benzene and a propane ancestor.
        # First instance wins, matching the product deduplication, which
        # keeps the first route to a molecule: two parents that ARE the
        # same molecule cannot be told apart by what the engine reports
        # (it reports SMILES), so a last-one-wins map handed a product of
        # the first instance the second instance's history.
        by_partner: dict[str, Candidate] = {}
        for parent in partner_parents:
            by_partner.setdefault(canonical(parent.smiles) or parent.smiles,
                                  parent)
        seen: set[str] = set()
        kept: list[Candidate] = []
        # What made each child, for a record that can reproduce it: the
        # concrete rule line and the molecules that took part. The space
        # verb writes this into every entry's origin; without it a
        # product of 18 rules was recorded as "morphing:ruleset" with
        # every supplied parent credited.
        origins: list[tuple[str, str, tuple[str, ...]]] = []
        for smiles, _mol in result.products:
            canon = canonical(smiles)
            if canon is None or canon in seen or canon in parent_smiles:
                continue
            seen.add(canon)
            _rule, used = result.origins.get(smiles, ("", ()))
            contributors = [seed]
            for partner_smiles in used:
                parent = by_partner.get(canonical(partner_smiles)
                                        or partner_smiles)
                if parent is not None:
                    contributors.append(parent)
            kept.append(Candidate(
                smiles=canon,
                provenance=tuple(
                    part for parent in contributors
                    for part in parent.provenance) + (self.name,)))
            origins.append((canon, _rule or self.name,
                            tuple(p.smiles for p in contributors)))
        # Every raw product the engine made: the survivors plus every
        # reason one did not survive. Summing survivors and five of the
        # eight counters reported raw=1 for a proposal that ran 72 product
        # sets, which went straight into the record's children_proposed.
        raw = len(result.products) + sum(result.counters.values())
        if not kept:
            return OperatorOutcome(
                raw=raw,
                reason=f"{self.name} produced {raw} product(s), "
                       f"none a valid new molecule")
        return OperatorOutcome(candidates=tuple(kept), raw=raw,
                               origins=tuple(origins))
