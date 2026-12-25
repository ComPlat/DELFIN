"""The mutation space around a seed: sources propose, a strategy decides.

ChemDarwin's question is not only "which molecule scores best" but "what is
reachable from this system at all". This module answers the second one. It
builds the space around one or more seed molecules by applying every
requested SOURCE to every molecule a STRATEGY hands it, and it records where
each molecule came from.

Two seams, deliberately separate:

``Source``
    WHERE candidates come from. A source proposes molecules and says which
    concrete rule produced each one. It never scores and never selects.
    Every registered operator is a source through :class:`OperatorSource`,
    so the reaction SMARTS a chemist curates and a ported literature method
    enter the same way.
``Strategy``
    WHICH molecules are expanded next, and when to stop. A strategy never
    builds a molecule. :class:`ExhaustiveStrategy` expands everything the
    last round found; a sampler, the GA, or a quality-diversity walk are the
    same seam with a different answer.

The machinery between them sits here once: canonical-SMILES identity,
de-duplication across sources, the molecule cap, the per-round accounting and
the record. A new method is a new class, never a change in the middle.

What the record answers that a single method cannot: for each source, how
many molecules it proposed, how many of those were new, and how many NO
OTHER source found. The last number is the reason to carry several methods
at all, and it is measured here rather than asserted.

Determinism: sources are applied in sorted name order and molecules in
canonical-SMILES order, so the same definition twice gives the same record.
The RNG is passed to every source and normally unused -- a reaction SMARTS
is deterministic -- but a source that must choose draws from it and stays
seedable.

No scoring happens here. Nothing in this module imports an oracle, and the
space is built without spending a single evaluation: what a space costs is
RDKit time, and what a measurement costs is the run's budget.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Protocol, runtime_checkable

from .molecule import canonical
from .registry import OPERATORS, get_operator
from .types import Candidate

__all__ = [
    "ExhaustiveStrategy",
    "OperatorSource",
    "Origin",
    "STRATEGIES",
    "Source",
    "SourceOutcome",
    "Space",
    "build_space",
    "get_source",
    "get_strategy",
    "operator_sources",
    "source_names",
    "space_record",
]

#: Schema version of the record this module writes. A reader checks it
#: before trusting the keys below.
SCHEMA_VERSION = 1

#: How many molecules a space may hold before the build stops and says so.
#: A space is bounded by the caller, never by what the sources run out of:
#: two reaction rules on a biaryl seed reach five figures in three rounds.
MAX_MOLECULES_DEFAULT = 2000


@dataclass(frozen=True)
class Origin:
    """Where one molecule came from: source, concrete rule, parents, round.

    ``rule`` is the rule AS APPLIED -- the reaction SMARTS for a
    reaction-SMARTS source, the transformation id for a matched-pair source,
    the model and its settings for a generative one. It is what a chemist
    needs to repeat the step by hand, which a source name alone is not.
    """

    source: str
    rule: str
    parents: tuple[str, ...]
    round: int

    def as_dict(self) -> dict:
        return {"source": self.source, "rule": self.rule,
                "parents": list(self.parents), "round": self.round}


@dataclass(frozen=True)
class SourceOutcome:
    """What a source answers: the molecules it found, or why it found none.

    ``found`` holds ``(smiles, rule)`` pairs, or ``(smiles, rule,
    parents)`` triples where a source knows which of the molecules it was
    given took part in that product -- a pair means all of them did.
    ``reason`` is filled when the source produced nothing -- an empty
    answer with no reason is a source that failed silently, which the
    driver counts as a refusal under the name ``unexplained``.
    """

    found: tuple[tuple[str, ...], ...] = ()
    reason: str = ""
    raw: int = 0


@runtime_checkable
class Source(Protocol):
    """Where candidates come from. Proposes molecules; never scores them."""

    #: The name the record and the command line use.
    name: str
    #: How many parents one proposal consumes: 1 a neighbourhood method,
    #: 2 or more a method that combines molecules.
    parents_wanted: int
    #: What data the caller must supply before this source can run (a path
    #: to a reaction collection, a fragment database, model weights), or
    #: None when the source needs nothing beyond the seed. A source that
    #: needs data and was given none is refused BY NAME before the build
    #: starts -- it never silently produces an empty space.
    needs_data: str | None

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        ...


class OperatorSource:
    """Any registered ChemDarwin operator, as a space source.

    The operator keeps its guarantees (sanitised products, nothing equal to
    a parent, a reason when nothing survives); this adapter adds only the
    rule text, so the record says WHICH reaction made a molecule and not
    merely that an operator did.

    An operator that drives many rules reports per product which rule
    fired and which molecules took part (``OperatorOutcome.origins``), and
    that is what the entry records. Without it the morphing source wrote
    the operator name as the rule and credited every supplied parent: a
    one-reactant alcohol mutation of ``CCO`` was recorded as
    ``morphing:ruleset`` with benzene among its parents -- an ancestry it
    never had, and no reaction to reproduce it with.
    """

    def __init__(self, operator) -> None:
        self._operator = operator
        self.name = f"operator:{operator.name}"
        self.parents_wanted = int(getattr(operator, "arity", 1))
        self.needs_data = None
        # The reaction SMARTS when the operator carries one, else its name:
        # a hand-written graph edit has no SMARTS to quote.
        self._rule = getattr(operator, "smarts", "") or operator.name

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        outcome = self._operator.apply(parents, rng)
        origins = {smiles: (rule, used) for smiles, rule, used
                   in getattr(outcome, "origins", ()) or ()}
        found = []
        for candidate in outcome.candidates:
            rule, used = origins.get(candidate.smiles, (self._rule, ()))
            found.append((candidate.smiles, rule, tuple(used))
                         if used else (candidate.smiles, rule))
        return SourceOutcome(
            found=tuple(found),
            reason=outcome.reason,
            raw=int(getattr(outcome, "raw", 0) or 0),
        )


def _ensure_operators_registered() -> None:
    """Fill the operator registry, which is filled by import side effect.

    Measured before this existed: in a fresh interpreter,
    ``from delfin.chemdarwin.space import get_source`` followed by
    ``get_source("operator:mutation:oh_to_nh2")`` raised KeyError with
    ``available: []``, and ``source_names()`` answered ``[]``. The command
    line hid it, because it imports ``run`` (and through it the operators)
    first -- so the library answered one way and the CLI another, decided
    by import order.
    """
    from . import operators  # noqa: F401 -- registers the shipped operators


def operator_sources() -> tuple[OperatorSource, ...]:
    """Every registered operator as a source, in sorted name order."""
    _ensure_operators_registered()
    return tuple(OperatorSource(get_operator(name))
                 for name in sorted(OPERATORS))


def source_names() -> list[str]:
    """Every source name this build can serve, sorted."""
    _ensure_operators_registered()
    return sorted(f"operator:{name}" for name in OPERATORS)


def get_source(name: str) -> Source:
    """A source by name, or ``KeyError`` naming what exists.

    ``all`` is not accepted here: expanding it is the caller's decision and
    the record must name the sources it actually used, never a shorthand.
    """
    _ensure_operators_registered()
    if name.startswith("operator:"):
        operator = name.split(":", 1)[1]
        if operator in OPERATORS:
            return OperatorSource(get_operator(operator))
    raise KeyError(f"no ChemDarwin space source {name!r}; available: "
                   f"{source_names()}")


@runtime_checkable
class Strategy(Protocol):
    """Which molecules are expanded next. Never builds a molecule."""

    name: str

    def frontier(self, space: Space, round_index: int) -> tuple[str, ...]:
        ...


class ExhaustiveStrategy:
    """Expand everything the previous round found, in canonical order.

    Round 0 expands the seeds. Round n expands exactly the molecules round n
    found and nothing else, so a molecule is never expanded twice and the
    space grows by whole shells around the seed. This is the strategy that
    answers "what is reachable in n steps"; it is not the one to use with an
    expensive source, which is what the sampling and search strategies on
    the same seam are for.
    """

    name = "exhaustive"

    def frontier(self, space: Space, round_index: int) -> tuple[str, ...]:
        return tuple(sorted(smiles for smiles, entry in space.entries.items()
                            if entry["round"] == round_index))


#: The strategies this build ships, by name.
STRATEGIES: dict[str, type] = {ExhaustiveStrategy.name: ExhaustiveStrategy}


def get_strategy(name: str) -> Strategy:
    """A strategy by name, or ``KeyError`` naming what exists."""
    if name not in STRATEGIES:
        raise KeyError(f"no ChemDarwin space strategy {name!r}; "
                       f"available: {sorted(STRATEGIES)}")
    return STRATEGIES[name]()


@dataclass
class Space:
    """The molecules found, with where each came from and who found it."""

    seeds: tuple[str, ...]
    entries: dict[str, dict]
    rounds: list[dict]
    per_source: dict[str, dict]
    stopped: str = ""

    def molecules(self) -> list[str]:
        """Every molecule in the space, seeds included, canonical order."""
        return sorted(self.entries)

    def unique_to(self, source: str) -> list[str]:
        """Molecules only *source* found -- no seed, no other source.

        A seed the source re-proposes is not its unique contribution: with
        seeds CCO and CCN the alcohol mutation answers CCN, and counting
        that credited the source with widening a space that still held
        nothing but its starting molecules.
        """
        return sorted(smiles for smiles, entry in self.entries.items()
                      if entry["found_by"] == {source}
                      and smiles not in self.seeds)


def _parent_sets(source: Source, smiles: str,
                 seeds: Sequence[str]) -> list[list[Candidate]]:
    """Every parent combination one molecule offers *source* this round.

    A one-parent source gets exactly one: the molecule itself. A source that
    combines molecules gets one combination per PARTNER, and the partners are
    the seeds together with the molecule itself -- so a coupling that only
    fires between two copies of the same fragment is reached, which is how
    the shipped biaryl crossover makes biphenyl out of benzene.

    The partners are the seeds and not everything found so far: that is the
    difference between a space that finishes and the quadratic product of a
    growing frontier. The bound is stated here rather than discovered by a
    run that never ends, and the record names the parents of every molecule,
    so what was tried is readable afterwards.

    For a source wanting three parents or more, the remaining places are
    filled with the seeds in their declared order and the molecule itself as
    the last resort; no combinatorial sweep over those places is attempted.
    """
    me = Candidate(smiles=smiles, provenance=("space",))
    if source.parents_wanted <= 1:
        return [[me]]
    partners: list[str] = []
    for candidate_smiles in list(seeds) + [smiles]:
        if candidate_smiles not in partners:
            partners.append(candidate_smiles)
    sets: list[list[Candidate]] = []
    for partner in partners:
        parents = [me, Candidate(smiles=partner,
                                 provenance=("seed",) if partner in seeds
                                 else ("space",))]
        filler = list(seeds) + [smiles]
        while len(parents) < source.parents_wanted:
            parents.append(Candidate(smiles=filler[len(parents) % len(filler)],
                                     provenance=("space",)))
        sets.append(parents)
    return sets


def _note_refusal(stats: dict, reason: str) -> None:
    """Count a proposal that produced nothing, keeping a few examples.

    The count is the number; the examples are the first three distinct
    reasons, so a reader sees WHAT a source refused without the record
    growing one key per parent molecule. The driver does not classify the
    text: a source owns its wording, and a classifier here would turn a
    reworded message into a silent "other".
    """
    stats["refused"] += 1
    text = reason or "the source produced nothing and gave no reason"
    if text not in stats["examples"] and len(stats["examples"]) < 3:
        stats["examples"].append(text)


def _absorb(space: Space, row: dict, source: Source,
            parents: Sequence[Candidate], outcome: SourceOutcome,
            round_number: int, max_molecules: int) -> None:
    """Take one proposal into the space, with its accounting.

    A molecule already in the space is not replaced: its ORIGIN stays the
    first path that reached it and the later source is added to
    ``found_by``, so "who found this" and "how was it first made" are two
    different questions with two different answers.

    Sets ``space.stopped`` when the molecule cap is reached; the caller
    stops on it, so a capped space never half-fills another round.
    """
    stats = space.per_source[source.name]
    if not outcome.found:
        _note_refusal(stats, outcome.reason)
        row["refused"] += 1
        return
    for entry_found in outcome.found:
        smiles, rule = entry_found[0], entry_found[1]
        # A source may name the parents that took part; one that does not
        # is taken at its word that all of them did.
        contributors = (tuple(entry_found[2]) if len(entry_found) > 2
                        else tuple(p.smiles for p in parents))
        canon = canonical(smiles)
        if canon is None:
            # A source that answers with something RDKit cannot read is not
            # trusted into the space.
            _note_refusal(stats, f"proposed {smiles!r}, which RDKit cannot "
                                 f"read")
            row["refused"] += 1
            continue
        stats["proposed"] += 1
        row["proposed"] += 1
        entry = space.entries.get(canon)
        if entry is not None:
            entry["found_by"].add(source.name)
            stats["rediscovered"] += 1
            continue
        if len(space.entries) >= max_molecules:
            # The cap bounds the SPACE, not this proposal. The rest of what
            # the source returned is still counted above as proposed and
            # recorded here as over the cap, because returning at the first
            # molecule over it left the proposal half-counted: a capped
            # comparison then read six distinct products as one proposal.
            space.stopped = "max_molecules"
            stats["over_cap"] += 1
            row["over_cap"] += 1
            continue
        space.entries[canon] = {
            "round": round_number,
            "origin": Origin(source=source.name, rule=rule,
                             parents=contributors,
                             round=round_number),
            "found_by": {source.name},
        }
        stats["new"] += 1
        row["new"] += 1


def build_space(seeds: Sequence[str], sources: Sequence[Source],
                strategy: Strategy, *, depth: int = 1,
                max_molecules: int = MAX_MOLECULES_DEFAULT,
                rng: random.Random | None = None) -> Space:
    """Build the space around *seeds* with *sources* under *strategy*.

    Args:
        seeds: the starting molecules as SMILES. Each is canonicalised and a
            seed RDKit cannot read is refused by name, never dropped.
        sources: the sources to apply, in any order (they are applied sorted
            by name, which is part of the determinism guarantee).
        strategy: decides which molecules each round expands.
        depth: how many rounds to run. Depth 1 is the immediate
            neighbourhood of the seeds.
        max_molecules: the hard cap. Reaching it stops the build and is
            recorded as the reason, so a truncated space is never read as a
            finished one.
        rng: the run's RNG, passed to every source.

    Returns:
        The :class:`Space`, with every molecule, its origin, which sources
        found it, and the per-round and per-source accounting.

    Raises:
        ValueError: an empty seed list, an empty source list, a depth or cap
            below one, a seed that is not a molecule, or a source that needs
            data it was not given -- named, before any work is done.
    """
    if not seeds:
        raise ValueError("a space needs at least one seed molecule")
    if not sources:
        raise ValueError("a space needs at least one source")
    if depth < 1:
        raise ValueError(f"depth must be at least 1, got {depth}")
    if max_molecules < 1:
        raise ValueError(f"max_molecules must be at least 1, got "
                         f"{max_molecules}")
    unsupplied = [(s.name, s.needs_data) for s in sources if s.needs_data]
    if unsupplied:
        detail = "; ".join(f"{name} needs {what}" for name, what in
                           sorted(unsupplied))
        raise ValueError(
            f"these sources were given no data to work from: {detail}. "
            f"A source without its data produces an empty space, which "
            f"reads like a space with nothing in it.")
    names = [s.name for s in sources]
    twice = sorted({name for name in names if names.count(name) > 1})
    if twice:
        # The accounting is kept per NAME while the build iterates every
        # instance: the same source handed in twice proposed twice and
        # recorded the second pass as a rediscovery of the first, which
        # is a number about the caller and not about the chemistry.
        raise ValueError(
            f"these sources were given more than once: "
            f"{', '.join(twice)}. One source per name, or their counts "
            f"would be added together under that one name.")
    rng = rng if rng is not None else random.Random(0)

    canon_seeds: list[str] = []
    for smiles in seeds:
        canon = canonical(smiles)
        if canon is None:
            raise ValueError(f"seed {smiles!r} is not a molecule RDKit can "
                             f"read, so no space can be built around it")
        if canon not in canon_seeds:
            canon_seeds.append(canon)

    if len(canon_seeds) > max_molecules:
        # A cap below the number of seeds cannot be honoured: the seeds are
        # in the space before any source runs, so the alternative would be
        # to drop one silently or to exceed the cap the caller named.
        raise ValueError(
            f"max_molecules {max_molecules} is smaller than the "
            f"{len(canon_seeds)} seed molecules the space starts from")

    space = Space(
        seeds=tuple(canon_seeds),
        entries={smiles: {"round": 0, "origin": None, "found_by": set()}
                 for smiles in canon_seeds},
        rounds=[],
        per_source={s.name: {"proposed": 0, "new": 0, "rediscovered": 0,
                             "refused": 0, "over_cap": 0, "examples": []}
                    for s in sources},
    )
    ordered = sorted(sources, key=lambda s: s.name)
    if len(space.entries) >= max_molecules:
        # The seeds already fill the cap: no round can add a molecule, and
        # the reason the space stops is the cap, not the depth it reached.
        space.stopped = "max_molecules"

    for round_index in range(depth):
        if space.stopped:
            break
        frontier = strategy.frontier(space, round_index)
        if not frontier:
            space.stopped = "no_new_molecules"
            break
        # shell: what the strategy offered this round. expanded: what was
        # actually processed, which is smaller once the cap stops the
        # round mid-shell -- counting the shell as expanded reported work
        # that never happened.
        row = {"round": round_index + 1, "shell": len(frontier),
               "expanded": 0, "proposed": 0, "new": 0, "refused": 0,
               "over_cap": 0}
        for parent_smiles in frontier:
            row["expanded"] += 1
            for source in ordered:
                for parents in _parent_sets(source, parent_smiles,
                                            space.seeds):
                    _absorb(space, row, source, parents,
                            source.propose(parents, rng),
                            round_index + 1, max_molecules)
                    if space.stopped:
                        break
                if space.stopped:
                    break
            if space.stopped:
                break
        space.rounds.append(row)
        if space.stopped:
            break
    if not space.stopped:
        space.stopped = "depth_reached"
    for name in space.per_source:
        space.per_source[name]["unique"] = len(space.unique_to(name))
    return space


def space_record(space: Space, definition: dict) -> dict:
    """The record of one space: the definition, the accounting, the molecules.

    Every collection is sorted by a key that does not depend on the order
    Python happened to produce it in, so the same definition twice gives
    byte-identical JSON.
    """
    molecules = []
    for smiles in space.molecules():
        entry = space.entries[smiles]
        origin = entry["origin"]
        molecules.append({
            "smiles": smiles,
            "round": entry["round"],
            "is_seed": entry["round"] == 0,
            "origin": origin.as_dict() if origin is not None else None,
            "found_by": sorted(entry["found_by"]),
        })
    sources = []
    for name in sorted(space.per_source):
        stats = space.per_source[name]
        sources.append({
            "name": name,
            "proposed": stats["proposed"],
            "new": stats["new"],
            "rediscovered": stats["rediscovered"],
            "unique": stats.get("unique", 0),
            "refused": stats["refused"],
            "example_refusals": list(stats["examples"]),
        })
    return {
        "schema_version": SCHEMA_VERSION,
        "definition": dict(definition),
        "stopped": space.stopped,
        "counts": {
            "seeds": len(space.seeds),
            "molecules": len(space.entries),
            "rounds_run": len(space.rounds),
        },
        "rounds": [dict(row) for row in space.rounds],
        "sources": sources,
        "molecules": molecules,
    }
