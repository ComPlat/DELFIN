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
seedable. The sampling strategy draws from the very same RNG, never from
the module's ``random`` state, so a sampled space is reproducible by seed.

No scoring happens here. Nothing in this module imports an oracle, and the
space is built without spending a single evaluation: what a space costs is
RDKit time, and what a measurement costs is the run's budget.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol, runtime_checkable

from delfin.fixtures_store import sha256_file

from .molecule import canonical
from .registry import OPERATORS, get_operator
from .types import Candidate, OperatorOutcome

__all__ = [
    "MAX_STEREO_PRODUCTS",
    "STEREO_KINDS",
    "STEREO_PREFIX",
    "StereoSource",
    "configurations",
    "set_double_bond",
    "unspecified_double_bonds",
    "BRICS_KINDS",
    "BRICS_PREFIX",
    "BricsSource",
    "MAX_BRICS_ISOMERS",
    "MAX_BRICS_PRODUCTS",
    "CROSSOVER_KINDS",
    "CROSSOVER_PREFIX",
    "CrossoverSource",
    "MAX_CROSSOVER_PAIRS",
    "Gate",
    "MODEL_KINDS",
    "MODEL_PREFIX",
    "MODEL_WEIGHTS_KEY",
    "ModelSource",
    "SELFIES_KINDS",
    "SelfiesSource",
    "CREM_KINDS",
    "CReMSource",
    "FRAGMENT_PREFIX",
    "FragmentSource",
    "ExhaustiveStrategy",
    "RandomSampleStrategy",
    "RANDOM_SAMPLE_NAME",
    "SAMPLE_DEFAULT",
    "OperatorSource",
    "Origin",
    "RULESET_PREFIX",
    "RuleSetSource",
    "STRATEGIES",
    "Source",
    "SourceOperator",
    "SourceOutcome",
    "Space",
    "build_space",
    "get_source",
    "get_strategy",
    "operator_sources",
    "source_names",
    "space_record",
]

#: The name prefix of the curated-rule-set sources: ``ruleset:<path>``.
RULESET_PREFIX = "ruleset:"

#: The name prefix of the fragment-library family: ``fragment:<path>``. The
#: library is DATA, so the path is part of the source's name and of the
#: record -- a space built from "fragment" alone could not be identified.
FRAGMENT_PREFIX = "fragment:"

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
    #: How many proposals the source did NOT make because a bound of its
    #: own bit -- a cap on how many combinations it grafts, say. A space
    #: whose source omitted reachable products is not a complete space, so
    #: the number is counted per source and the build stops as "sampled";
    #: a cap that truncated in silence let an exhaustive build claim
    #: "depth_reached" over 200 of 1060 eligible recombinations.
    omitted: int = 0
    #: Whether a bound of the source's own stopped it WITHOUT a count: an
    #: assembly reads a generator and knows it stopped early, not by how
    #: much. It marks the space incomplete exactly as the omission count
    #: does; what it does not do is claim a number no run produced.
    bounded: bool = False


class Gate:
    """The constraints EVERY product must pass, whatever source made it.

    A source decides what it CAN make; the gate decides what the space is
    allowed to hold. Keeping the two apart is what lets a method as wide as
    a random string edit be offered at all: the caller names the
    substructures that must survive and the ones that must not appear, and
    a product that breaks either is refused -- counted per source, so the
    record says how much of a source's output the constraints removed.
    Before this, a pattern file reached the rule-set source alone and the
    command line refused it beside any other source, because a constraint
    the build never sees is worse than no constraint.

    Both checks are the morphing engine's own
    (:func:``delfin.chemdarwin.morphing.check_forbidden_patterns``,
    :func:``delfin.chemdarwin.morphing.check_protected_patterns``) and keep
    their reference semantics: the comparison is against the PARENT the
    product came from, counted, not merely present. A forbidden pattern the
    parent already carries is therefore not a reason to refuse the child,
    and a protected pattern the parent does not carry cannot be lost. For a
    source that works from several parents the reference is the first
    parent THAT SOURCE named for the product (a proposal may name them per
    product), and only otherwise the first parent the proposal was made
    from -- a recombination answers products grown from either side of a
    pair in one proposal, and the side a product came from is the only
    reference under which "lost" and "formed" mean anything.

    The patterns come from the same loader as a rule file's own
    (:func:``delfin.chemdarwin.rules.load_pattern_file``): a SMARTS RDKit
    cannot read is refused with its 1-based line number before any build
    starts, never silently dropped.
    """

    def __init__(self, forbidden: Sequence[str] = (),
                 protected: Sequence[str] = ()) -> None:
        self.forbidden = tuple(forbidden)
        self.protected = tuple(protected)
        #: Compiled on first use and kept: a gate runs over every product
        #: of every source, and compiling a SMARTS per product was the one
        #: way to make a pattern file cost more than the chemistry.
        self._compiled: tuple | None = None

    @property
    def empty(self) -> bool:
        """Whether this gate refuses nothing (no pattern was given)."""
        return not self.forbidden and not self.protected

    def refusal(self, parent: str, product: str) -> str | None:
        """Why *product* may not enter the space, or ``None``.

        The reason names the pattern that refused it, not the molecule: the
        record keeps three distinct reasons per source, and a reason that
        carried the SMILES would fill all three with one pattern.
        """
        if self.empty:
            return None
        from rdkit import Chem

        from .morphing import (_compile_smarts_list,
                               check_forbidden_patterns,
                               check_protected_patterns)
        if self._compiled is None:
            self._compiled = (_compile_smarts_list(self.forbidden),
                              _compile_smarts_list(self.protected))
        forbidden, protected = self._compiled
        parent_mol = Chem.MolFromSmiles(parent)
        product_mol = Chem.MolFromSmiles(product)
        if parent_mol is None or product_mol is None:
            return (f"the constraints could not be checked against "
                    f"{parent!r}")
        for smarts, pattern in forbidden:
            if not check_forbidden_patterns(parent_mol, product_mol,
                                            [smarts],
                                            _compiled=[(smarts, pattern)]):
                return f"forms the forbidden pattern {smarts}"
        for smarts, pattern in protected:
            if not check_protected_patterns(parent_mol, product_mol,
                                            [smarts],
                                            _compiled=[(smarts, pattern)]):
                return f"loses the protected pattern {smarts}"
        return None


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


class SourceOperator:
    """Any space source, as a GA operator -- the other direction of
    :class:`OperatorSource`.

    The two halves of this package could not meet before this adapter: the
    `space` verb grows a neighbourhood from a seed with every method the
    caller names (reaction rules, a fragment library, a string edit, a
    database model, a program of the caller's own) and scores nothing,
    while the `run` verb breeds and scores but drew only from the three
    registered operators. A GA started on a chromophore therefore could
    not use the fragment libraries at all. The adapter maps the source
    contract onto the operator contract and adds nothing else: the run's
    budget meter, its one RNG, its niche map and its evidence record stay
    exactly the ones the GA already has, which is why the sources inherit
    them for free.

    What the adapter owes the operator contract, and a source does not
    promise by itself: canonical products, no product equal to a parent,
    no duplicate inside one proposal, and a reason whenever nothing
    survives. The source's own reason is kept and the filter's reasons are
    appended to it, so a draw that bred nothing says whether the source
    found nothing or the filter removed what it found -- the GA counts
    those two apart (`operator_empty` against `invalid_product`).

    `gate` is the caller's constraint set (:class:`Gate`), applied to every
    product exactly as in a space build. It is what lets a method as wide
    as a random string edit be offered to a scoring loop at all: without
    the forbidden/protected patterns, a wide source spends real oracle
    calls on molecules the chemist would not look at.
    """

    def __init__(self, source: Source, gate: Gate | None = None) -> None:
        self._source = source
        self._gate = gate
        #: The source name IS the operator name: `--operators
        #: fragment:<path>`, the record's operator list and a child's
        #: provenance then all read the same, and a reader can tell which
        #: library or which model made a molecule.
        self.name = source.name
        self.arity = int(getattr(source, "parents_wanted", 1) or 1)
        #: What the source says about the data it loaded -- the library or
        #: database path, the sha256 of the bytes it read, its own filter
        #: settings. The run record quotes it, so a scored child can be
        #: traced to the exact method and the exact bytes that made it;
        #: without it the record named "fragment:..." and nothing else.
        self.record_provenance = dict(
            getattr(source, "record_provenance", None) or {})
        #: Carried through so a run can refuse a source that was given no
        #: data BY NAME, before the first measurement is paid for.
        self.needs_data = getattr(source, "needs_data", None)

    def apply(self, parents: Sequence[Candidate],
              rng: random.Random) -> OperatorOutcome:
        if len(parents) < self.arity:
            return OperatorOutcome(
                reason=f"{self.name} needs {self.arity} parents, "
                       f"got {len(parents)}")
        used = tuple(parents[:self.arity])
        parent_smiles = {canonical(parent.smiles) or parent.smiles
                         for parent in used}
        outcome = self._source.propose(used, rng)
        # The child's lineage is the parents' own, oldest first, with this
        # source's name last -- the convention every shipped operator
        # follows, so a source-bred child reads like any other child.
        ancestry = tuple(part for parent in used
                         for part in parent.provenance)
        seen: set[str] = set()
        kept: list[Candidate] = []
        origins: list[tuple[str, str, tuple[str, ...]]] = []
        filtered: list[str] = []
        for entry in outcome.found:
            smiles = entry[0]
            rule = entry[1] if len(entry) > 1 and entry[1] else self.name
            took_part = (tuple(entry[2]) if len(entry) > 2 and entry[2]
                         else tuple(parent.smiles for parent in used))
            canon = canonical(smiles)
            if canon is None:
                filtered.append("not a molecule")
                continue
            if canon in parent_smiles:
                filtered.append("a parent unchanged")
                continue
            if canon in seen:
                continue
            if self._gate is not None and not self._gate.empty:
                # The gate asks the parent THIS product was grown from:
                # the first participant the source names for it, and
                # parents[0] when it names none. A source that reports the
                # partner alone was the reason this used parents[0] --
                # since the rule-set source names the applied-to molecule
                # first, the two readings agree there, and they differ for
                # a recombination, which answers products from both sides
                # of a pair in one proposal. Measured on the stilbene pair
                # with the nitro group protected: gating every product
                # against parents[0] admitted into a BREEDING run the three
                # children the space build refused.
                reference = took_part[0] if took_part else used[0].smiles
                refusal = self._gate.refusal(reference, canon)
                if refusal:
                    filtered.append(refusal)
                    continue
            seen.add(canon)
            kept.append(Candidate(smiles=canon,
                                  provenance=ancestry + (self.name,)))
            origins.append((canon, rule, took_part))
        # raw is what the GA reads to tell "the template matched nothing"
        # from "it matched and nothing survived": a source that counts its
        # own raw products is believed, else the proposals it returned are
        # the count.
        raw = int(getattr(outcome, "raw", 0) or 0) or len(outcome.found)
        if not kept:
            reasons = [reason for reason in (outcome.reason,) if reason]
            if filtered:
                reasons.append(
                    f"{len(filtered)} product(s) were filtered: "
                    + "; ".join(sorted(set(filtered))))
            return OperatorOutcome(
                raw=raw,
                reason="; ".join(reasons)
                       or f"{self.name} proposed nothing and said nothing")
        return OperatorOutcome(candidates=tuple(kept), raw=raw,
                               origins=tuple(origins))


#: CReM's three operations, as the space names them. CReM (DrrDom/crem,
#: BSD-3-Clause, reviewed in ``docs/design/chemdarwin-licence-audit.md``)
#: replaces a fragment by fragments that occur in the SAME CHEMICAL CONTEXT
#: in a reference database. A reaction rule says "this transformation is
#: chemically sensible" from a chemist's curated set; CReM says "this
#: substitution actually occurs next to these neighbours" from a
#: database of real molecules. That is a different KIND of method, which is
#: what makes its "found by no other source" number mean something: two
#: reaction-rule sources agree by construction, a rule and a context model
#: can disagree.
CREM_KINDS: dict[str, str] = {
    "mutate": "replace a fragment by fragments occurring in the same "
              "chemical context in the database",
    "grow": "replace a single-atom R-group by database fragments, "
            "expanding the molecule",
    "link": "join fragments taken from the database onto the molecule",
}

#: One cached import of the CReM package (``None`` = not tried, ``False`` =
#: absent). DELFIN neither ships nor installs it: the package and its
#: fragment database belong to the operator (the licence register entry in
#: ``scripts/dependency_licences.toml`` records the terms, not an install).
#: Checked on every call -- not once at import and never through a
#: subprocess -- because a test monkeypatches ``crem_importable`` to drive
#: the refusal and the proposal paths without the package.
_crem_imported: object = None


def crem_importable() -> bool:
    """Whether the guarded ``import crem.crem`` works in this environment.

    ``crem.crem`` and not ``crem``: the three operations this source calls
    (``mutate_mol``, ``grow_mol``, ``link_mols``) live in that submodule,
    so an environment that carries the package directory without the
    module must answer "not importable" HERE -- naming the package to
    install -- instead of raising at the call, where the refusal would
    read as a failure of the database.
    """
    global _crem_imported
    if _crem_imported is None:
        try:
            import crem.crem  # noqa: F401
        except ImportError:
            _crem_imported = False
        else:
            _crem_imported = True
    return bool(_crem_imported)


#: The first bytes of every SQLite file. A CReM fragment database is one,
#: and this header is all of it this source reads before handing the PATH
#: to CReM: the file is never deserialised, so a database a caller did not
#: build cannot execute anything here.
SQLITE_HEADER = b"SQLite format 3\x00"

#: The context radius CReM matches fragments in, which is the upstream
#: default (crem.readthedocs.io). It is named here because the record
#: quotes the operation and the database digest, and a radius changed
#: silently would change what "the same database" produces.
CREM_RADIUS = 3


def _database_sha256(path: Path) -> str:
    """Chunked raw-bytes sha256 via the repository's one implementation
    (``delfin.fixtures_store.sha256_file``, already used by this package's
    ``evidence.py``). The wrapper exists for the failure shape: a fragment
    database is gigabytes, and one that cannot be opened or read must
    refuse with its path, never return an empty digest. (The other same-
    named helper, ``change_journal.sha256_file``, decodes text with
    ``errors="replace"`` and would hash a binary database wrongly.)"""
    try:
        return sha256_file(path)
    except OSError as exc:
        raise ValueError(f"the fragment database {str(path)!r} could not "
                         f"be read: {exc}") from exc


class CReMSource:
    """One CReM operation as a space source: ``crem:mutate``, ``crem:grow``,
    ``crem:link``.

    Two things the caller supplies, never DELFIN:

    * the ``crem`` package itself -- DELFIN neither ships nor installs it;
      the import is guarded and a missing package is refused BY NAME;
    * the fragment database, as a path (``--source-data crem:mutate=PATH``).
      Its sha256 goes into the record's definition, so a space is read
      against the exact database that built it; nothing is downloaded here.

    Every refusal names both halves it is about: the source never answers
    with a silently empty space. The one thing a source may not do.

    Determinism: proposals are sorted by canonical SMILES before being
    returned, so a database iteration order that varies between runs does
    not vary the record.
    """

    def __init__(self, kind: str, database: str | None = None) -> None:
        if kind not in CREM_KINDS:
            raise KeyError(f"no CReM operation {kind!r}; available: "
                           f"{sorted(CREM_KINDS)}")
        self.kind = kind
        self.name = f"crem:{kind}"
        # ``link`` joins TWO molecules through a linker fragment from the
        # database; ``mutate`` and ``grow`` transform one. The driver hands
        # a source as many parents as it asks for, so the arity belongs
        # here -- a link source offered one molecule refuses by name
        # instead of calling the upstream function with a missing
        # argument.
        self.parents_wanted = 2 if kind == "link" else 1
        self.database = database
        # What build_space refuses on before any work is data NEEDED AND
        # NOT GIVEN: with the database supplied this is None, so the
        # package-absent refusal happens at propose time (naming package
        # and data), and the no-data refusal happens up front, where the
        # seam puts it.
        self.needs_data = None if database is not None else (
            f"the CReM fragment database for {kind!r} via --source-data "
            f"{self.name}=<path>")
        self._digest: str | None = None

    def _database_error(self) -> str:
        """Why this source cannot run against its data, or ``""`` if it can.

        Checked BEFORE the package so a caller who supplied neither gets
        the data refusal (which ``build_space`` also raises up front); one
        who supplied a path that is not a file is refused at ``get_source``
        time and again here, never mid-build with a bare traceback.
        """
        if self.database is None:
            return (f"{self.name} needs the CReM fragment database: pass "
                    f"--source-data {self.name}=<path>")
        if not Path(self.database).is_file():
            return (f"{self.name} was given database {self.database!r}, "
                    f"which is not a file")
        # A CReM fragment database is an SQLite file that CReM itself
        # opens. Its 16-byte header is the whole of what this source reads
        # from the file: it refuses a wrong file BY NAME before a
        # gigabyte-scale digest, and it deserialises nothing -- a data
        # file the caller supplies is never turned into Python objects
        # here.
        try:
            with open(self.database, "rb") as handle:
                header = handle.read(len(SQLITE_HEADER))
        except OSError as exc:
            return (f"{self.name} could not read the database "
                    f"{self.database!r}: {exc}")
        if header != SQLITE_HEADER:
            return (f"{self.name} was given database {self.database!r}, "
                    f"which is not an SQLite file: CReM builds its "
                    f"fragment database with SQLite, and this file does "
                    f"not start with its header")
        return ""

    def digest(self) -> str:
        """The sha256 of the database file, computed once and cached.

        The record quotes it beside the path: a path says where the
        database lived, the digest says WHICH database it was.
        """
        error = self._database_error()
        if error:
            raise ValueError(error)
        if self._digest is None:
            self._digest = _database_sha256(Path(self.database))
        return self._digest

    def _load(self) -> tuple[str, str]:
        """The database PATH to hand CReM, and the database's sha256.

        DELFIN does not open the database to read its content: CReM takes
        ``db_name=<path>`` and queries the SQLite file itself. What this
        source reads is the 16-byte header (the wrong-file refusal) and
        the bytes the digest hashes -- nothing in a file the caller
        supplies is ever turned into Python objects.

        Both the import and the path refuse by name: an absent package
        says which package to install and what else it needs; an unreadable
        database says which file failed. Either refusal is a ``reason`` on
        the outcome, counted as a refusal, never an empty proposal.
        """
        error = self._database_error()
        if error:
            raise ValueError(error)
        if not crem_importable():
            raise ImportError(
                f"{self.name} needs the 'crem' Python package (DrrDom/crem, "
                f"BSD-3-Clause), which DELFIN neither ships nor installs. "
                f"Install it, and pass the fragment database it needs via "
                f"--source-data {self.name}=<path>.")
        # The import is checked BEFORE the digest is computed: hashing a
        # gigabyte-scale fragment database to refuse the run anyway would
        # make the refusal cost the thing it is refusing about.
        return str(self.database), self.digest()

    def _propose_raw(self, parents: Sequence[Candidate],
                     db_name: str) -> list[str]:
        """The CReM call itself, as the upstream API documents it.

        The contract (crem.readthedocs.io, "Mutate, grow and link", read
        2026-12-25): the three operations live in ``crem.crem``; each takes
        an RDKit molecule plus ``db_name`` -- the PATH of the SQLite
        fragment database -- and returns a GENERATOR of SMILES, which is
        why every call here is materialised with ``list``.

        What differs per operation, and why this is not one call with a
        kind argument:

        * ``mutate_mol`` replaces an existing fragment, and may only
          replace a hydrogen when the hydrogens are explicit, so the
          molecule goes through ``Chem.AddHs`` first;
        * ``grow_mol`` replaces a hydrogen itself and adds the hydrogens
          internally, so it must NOT be handed an ``AddHs`` molecule --
          doing so replaces hydrogens twice over;
        * ``link_mols`` joins TWO molecules with a linker from the
          database, which is why ``parents_wanted`` is 2 for that kind.

        A package that answers otherwise fails LOUD: the exception text
        becomes the refusal reason and the database digest stays in the
        record, so a wrong environment is never read as an empty space.
        """
        from rdkit import Chem
        from crem.crem import grow_mol, link_mols, mutate_mol

        mols = []
        for parent in parents[:self.parents_wanted]:
            mol = Chem.MolFromSmiles(parent.smiles)
            if mol is None:
                raise ValueError(f"RDKit could not read the parent "
                                 f"{parent.smiles!r}")
            mols.append(mol)
        if self.kind == "mutate":
            return list(mutate_mol(Chem.AddHs(mols[0]), db_name=db_name,
                                   radius=CREM_RADIUS))
        if self.kind == "grow":
            return list(grow_mol(mols[0], db_name=db_name,
                                 radius=CREM_RADIUS))
        return list(link_mols(mols[0], mols[1], db_name=db_name,
                              radius=CREM_RADIUS))

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        """Propose the CReM neighbourhood of the parent molecule(s).

        The upstream call is in :meth:`_propose_raw`, which states the
        contract it was written against. Here is what the space needs from
        it: a refusal that names both halves it is about (package and
        database), proposals canonicalised through the package's one
        canonicaliser, and a rule string that pins each molecule to the
        operation AND the database digest -- CReM has no curated SMARTS to
        quote, its rule IS the database.
        """
        if len(parents) < self.parents_wanted:
            return SourceOutcome(
                reason=f"{self.name} needs {self.parents_wanted} parent "
                       f"molecule(s), got {len(parents)}")
        try:
            db_name, digest = self._load()
        except (ImportError, ValueError) as exc:
            return SourceOutcome(reason=str(exc))
        try:
            raw_smiles = list(self._propose_raw(parents, db_name))
        except Exception as exc:
            return SourceOutcome(
                reason=f"{self.name} failed on {parents[0].smiles!r} "
                       f"against database {self.database!r} (sha256 "
                       f"{digest[:12]}...): {exc}")
        found: list[tuple[str, str]] = []
        failed: list[str] = []
        for smiles in raw_smiles:
            canon = canonical(smiles)
            if canon is None:
                failed.append(smiles)
                continue
            # The rule is the operation pinned to the exact database: CReM
            # has no curated SMARTS to quote -- its "rule" is the database
            # itself -- so reproducibility means naming the kind AND the
            # digest, not a fragment list the source cannot honestly give.
            found.append((canon, f"crem:{self.kind}@{digest[:12]}"))
        found.sort()
        if not found:
            reason = (f"no proposal from {self.name} for "
                      f"{parents[0].smiles!r}")
            if failed:
                reason += (f": {len(failed)} answer(s) RDKit could not read"
                           f", first {failed[0]!r}")
            return SourceOutcome(reason=reason, raw=len(raw_smiles))
        return SourceOutcome(found=tuple(found), raw=len(raw_smiles),
                             reason="" if not failed else
                             f"{len(failed)} unreadable answer(s) dropped")
class RuleSetSource:
    """A curated reaction-SMARTS file, as a space source: ``ruleset:<path>``.

    Where :class:`OperatorSource` wraps ONE registered operator, this source
    takes a whole rule file the way a chemist curates it. It writes no second
    loader and no second engine: the file is read by
    :func:`delfin.chemdarwin.rules.load_rule_file` (a malformed line is
    refused there with its 1-based line number, a truncated file by its
    declared count) and applied by
    :func:`delfin.chemdarwin.morphing.apply_rules` (the same engine the
    dashboard's ChemDarwin tab drives, with the validity guards, the
    forbidden/protected filters and the counters). The rule recorded for a
    molecule is the SMARTS line loaded from that file.

    ``needs_data`` is the seam that refuses a caller who named no file:
    ``get_source("ruleset")`` / ``get_source("ruleset:")`` answers an
    UNCONFIGURED source whose ``needs_data`` names the missing rule-file
    path, and :func:`build_space` refuses it BY NAME before any work — the
    same contract every data-needing source has, never a silent empty space.

    Stereochemistry is KEPT. The space record names the molecules a
    measurement is then run on, and the configuration of a double bond is
    part of which molecule that is: the E and the Z isomer of one skeleton
    differ in the properties this package searches for, so a flat product
    string folds two molecules into one entry no later reader can tell
    apart. Measured on 4-dimethylamino-4'-nitrostilbene with the shipped
    organic rule set (2026-12-25): with flat products every product of the
    seed came back with its stilbene double bond unspecified, and the two
    configurations of the seed collapsed onto one another.

    The remaining engine options still default to the DASHBOARD's call --
    no product ceiling, filters read against the molecule the rule was
    applied to -- because that is the question this source answers: what a
    rule set reaches from a seed. The tab keeps its own flat key by driving
    ``apply_rules`` directly, which is unchanged. A caller that needs other
    semantics passes them explicitly, or drives the ``morphing:ruleset``
    operator, which already sets them.

    The record carries WHAT was read: :attr:`record_provenance` holds the
    file path and the sha256 of its bytes, so a space built from a rule set
    can be identified afterwards — a quote in the record without a digest
    cannot be checked against the file it claims.
    """

    #: What a space record adds for this source: the file it read and a
    #: digest of the exact bytes it read, so the rule set is identifiable.
    record_provenance: dict

    def __init__(self, path: "str | Path | None" = None, *,
                 forbidden_file: "str | Path | None" = None,
                 protected_file: "str | Path | None" = None,
                 iterations: int = 1, keep_rings: bool = False,
                 max_products: int | None = None,
                 isomeric: bool = True, join_products: bool = False,
                 filters_from_seed: bool = False) -> None:
        self.name = (f"{RULESET_PREFIX}{path}" if path is not None
                     else RULESET_PREFIX.rstrip(":") + ":")
        self.iterations = int(iterations)
        self.keep_rings = bool(keep_rings)
        self.max_products = max_products
        self.isomeric = bool(isomeric)
        self.join_products = bool(join_products)
        self.filters_from_seed = bool(filters_from_seed)
        self._forbidden = None
        self._protected = None
        self.record_provenance = {}
        if path is None:
            # Configured by nobody: the caller named the source kind without
            # a file. needs_data is what build_space refuses by name.
            self.needs_data = ("the path to a reaction-SMARTS rule file, as "
                               f"in {RULESET_PREFIX}/path/to/rules.txt")
            self.parents_wanted = 1
            self._rules = ()
            self._rule_text = ""
            return
        from .rules import (load_pattern_file, load_rule_file_with_digest,
                            rule_file_digest_bytes)
        # Load HERE, at construction: a malformed line or a truncated file
        # is refused with its file and 1-based line number before the build
        # touches a seed, not as a half-built space.
        # An empty rule file needs no check here: load_rule_file refuses it
        # ("no rules in it") with the file name, so a branch checking the
        # loaded list again would be one no product path can ever take.
        loaded, sha256 = load_rule_file_with_digest(path)
        self._rules = tuple(loaded)
        # One text for the engine: the loaded SMARTS, one per line, in file
        # order. The loader already refused every line RDKit could not
        # compile and validate, and stripped every comment.
        self._rule_text = "\n".join(rule.smarts for rule in self._rules)
        # The source walks one molecule per round through every rule; rules
        # that declare more reactant templates than one molecule supplies
        # are completed with the partners the driver offers (the same
        # semantics as the morphing:ruleset operator's parents[1:]).
        self.parents_wanted = max(1, max(rule.arity for rule in self._rules))
        self.needs_data = None
        # The digest is over the file's bytes as read at construction, next
        # to the load above: the record says WHICH bytes produced this
        # space, not merely which path was named when it was written.
        self.record_provenance = {
            "file": str(path),
            "sha256": sha256,
        }
        # The chemist's constraints, read by the SAME pattern loader the tab
        # ships from, each with its own digest: a reproduction of a run
        # needs the constraints identified, not merely quoted. ';' is what
        # the tab's box joins multiple patterns with, so a pattern file and
        # the box agree.
        for kind, pattern_path in (("forbidden", forbidden_file),
                                   ("protected", protected_file)):
            if pattern_path is None:
                continue
            pattern_bytes = Path(pattern_path).read_bytes()
            patterns = load_pattern_file(pattern_path)
            joined = ";".join(patterns) if patterns else None
            if kind == "forbidden":
                self._forbidden = joined
            else:
                self._protected = joined
            self.record_provenance[f"{kind}_file"] = str(pattern_path)
            self.record_provenance[f"{kind}_sha256"] = (
                rule_file_digest_bytes(pattern_bytes))

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from . import morphing
        seed = parents[0]
        partners_map = None
        if len(parents) > 1:
            partner_smis = tuple(p.smiles for p in parents[1:])
            partners_map = {rule.smarts: partner_smis
                            for rule in self._rules}
        try:
            result = morphing.apply_rules(
                seed.smiles, self._rule_text, iterations=self.iterations,
                keep_rings=self.keep_rings,
                forbidden_patterns=self._forbidden,
                protected_patterns=self._protected,
                partners=partners_map, max_products=self.max_products,
                isomeric=self.isomeric, join_products=self.join_products,
                filters_from_seed=self.filters_from_seed)
        except ValueError as exc:
            # The engine's own diagnosis (which counter emptied the run),
            # attributed to the file: an empty answer with no reason is a
            # silent failure, and build_space counts it as "unexplained".
            raw = sum(getattr(exc, "counters", {}).values())
            return SourceOutcome(raw=raw,
                                 reason=f"{self.name}: {exc}")
        found = []
        for smiles, _mol in result.products:
            rule, used = result.origins.get(smiles, ("", ()))
            # The SMARTS line loaded from the file; a product the engine
            # could not attribute falls back to the source name, which is
            # what an unattributed product honestly is.
            rule_text = rule or self.name
            # The seed took part in every product: the rule was applied TO
            # it, and the engine reports only the partners it joined in. An
            # adapter that reads the participants as the whole ancestry
            # (SourceOperator) would otherwise name a partner as the only
            # parent of a molecule that is mostly the seed.
            took_part = ((seed.smiles,)
                         + tuple(p for p in used if p != seed.smiles)
                         if used else ())
            found.append((smiles, rule_text, took_part) if took_part
                         else (smiles, rule_text))
        reason = "" if found else (
            f"{self.name}: no rule fired on {seed.smiles}")
        return SourceOutcome(found=tuple(found), reason=reason,
                             raw=len(result.products)
                             + sum(result.counters.values()))


class FragmentSource:
    """A fragment LIBRARY as a space source: ``fragment:<path>``.

    The fragment level of the package's three (see
    :mod:``delfin.chemdarwin.fragments``): the parent is cut at one or two of
    its own acyclic bonds and a library piece is grafted where the cut piece
    was. One library file therefore serves every position a cut can land on,
    and the record names the transformation itself -- which piece came out,
    which went in -- rather than only that a library was used.

    This source is property-neutral BY CONSTRUCTION. A library of acceptors
    for second-order nonlinear optics and a library of donors for a
    thermally activated delayed fluorescence emitter are the same kind of
    file; what differs is which file the caller names. Nothing in this class
    or in :mod:``delfin.chemdarwin.fragments`` knows a property.

    What keeps the space worth measuring is the size constraint matched-pair
    analysis uses: the replaced piece is smaller than the piece that stays
    (:data:``delfin.chemdarwin.fragments.MAX_REMOVED_FRACTION``). Without it
    the same machinery proposes a molecule that kept the new acceptor and
    threw the chromophore away -- measured on
    4-dimethylamino-4'-nitrostilbene (2026-12-25): 15 cuts without the
    constraint, 8 with it, and the 7 it drops are the ones that remove more
    of the parent than they keep.

    WHERE a piece may go is the library's own declaration: a header line
    ``# attach: <SMARTS>`` names the context its pieces belong in, and only
    the cuts whose exposed atoms match it are offered -- both ends for a
    two-point cut. Without it the same cutter grafts a conjugated acceptor
    onto the nitrogen of a dialkylamino donor, which is a molecule RDKit
    accepts and nobody would make. Measured on the same seed (2026-12-26):
    211 molecules from the three shipped NLO libraries with every cut
    offered, 99 with their declared context. A library that declares nothing
    is offered every cut.

    ``needs_data`` is the seam that refuses a caller who named no file, the
    same contract the rule-set and CReM sources have: ``get_source
    ("fragment")`` answers an UNCONFIGURED source and :func:``build_space``
    refuses it by name before any work.

    The record carries WHAT was read: :attr:``record_provenance`` holds the
    library path and the sha256 of its bytes.
    """

    #: What a space record adds for this source: the library it read and a
    #: digest of the exact bytes it read.
    record_provenance: dict

    def __init__(self, path: "str | Path | None" = None, *,
                 max_cuts: int | None = None,
                 min_kept: int | None = None,
                 max_removed_fraction: float | None = None) -> None:
        from .fragments import (MAX_CUTS, MAX_REMOVED_FRACTION,
                               MIN_KEPT_HEAVY_ATOMS)
        #: The compiled context the library declared, or None. Compiled
        #: once here, not once per cut: propose() runs it over every cut of
        #: every parent.
        self._attach = None
        self.attach_smarts: str | None = None
        self.name = (f"{FRAGMENT_PREFIX}{path}" if path is not None
                     else FRAGMENT_PREFIX.rstrip(":") + ":")
        self.parents_wanted = 1
        self.max_cuts = MAX_CUTS if max_cuts is None else int(max_cuts)
        self.min_kept = (MIN_KEPT_HEAVY_ATOMS if min_kept is None
                         else int(min_kept))
        self.max_removed_fraction = (
            MAX_REMOVED_FRACTION if max_removed_fraction is None
            else float(max_removed_fraction))
        self.record_provenance = {}
        if path is None:
            self.needs_data = ("the path to a fragment library file, as in "
                               f"{FRAGMENT_PREFIX}/path/to/acceptors.txt")
            self._fragments = ()
            return
        from .fragments import load_library_with_digest
        # Loaded HERE, at construction, and in ONE read: a line RDKit
        # cannot read, a piece with no attachment point or a truncated file
        # is refused with its file and 1-based line number before the build
        # touches a seed -- and the digest in the record is of the bytes
        # these pieces were parsed from, not of a second read of the path
        # that can see a file somebody replaced in between.
        fragments, attach_smarts, digest = load_library_with_digest(path)
        self._fragments = tuple(fragments)
        # WHERE the pieces may go, declared by the library itself. A
        # misspelt or unreadable directive is refused here, with its line.
        self.attach_smarts = attach_smarts
        if self.attach_smarts is not None:
            from rdkit import Chem
            self._attach = Chem.MolFromSmarts(self.attach_smarts)
        self.needs_data = None
        # The size constraints go into the record with the digest: a space
        # built with a different floor is a different space, and a reader
        # who cannot see the filter cannot tell the two apart.
        self.record_provenance = {"file": str(path),
                                  "sha256": digest,
                                  "max_cuts": self.max_cuts,
                                  "min_kept_heavy_atoms": self.min_kept,
                                  "max_removed_fraction":
                                      self.max_removed_fraction,
                                  "attach": self.attach_smarts}

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from .fragments import cut_attaches_to, cuts_of, graft

        parent = parents[0]
        cuts = cuts_of(parent.smiles, max_cuts=self.max_cuts,
                       min_kept=self.min_kept,
                       max_removed_fraction=self.max_removed_fraction)
        if not cuts:
            return SourceOutcome(
                reason=(f"{self.name}: no cut of {parent.smiles} leaves more "
                        f"than it removes"))
        if self._attach is not None:
            fitting = [cut for cut in cuts
                       if cut_attaches_to(cut, self._attach)]
            if not fitting:
                return SourceOutcome(
                    reason=(f"{self.name}: none of the {len(cuts)} cut(s) of "
                            f"{parent.smiles} exposes an atom this library "
                            f"attaches to ({self.attach_smarts})"))
            cuts = fitting
        found: list[tuple[str, ...]] = []
        attempts = 0
        for cut in cuts:
            for fragment in self._fragments:
                if fragment.arity != cut.arity:
                    continue
                attempts += 1
                product, _reason = graft(cut, fragment)
                if product is None or product == parent.smiles:
                    # A graft that is not a molecule, and the identity
                    # replacement (the same piece put back), are both
                    # nothing new; the space counts them through ``raw``.
                    continue
                # The transformation as applied, which is what a chemist
                # repeats by hand: what came out, what went in, and the
                # library's own name for the piece when it has one.
                rule = f"{cut.removed} >> {fragment.smiles}"
                if fragment.comment:
                    rule = f"{rule}  # {fragment.comment}"
                found.append((product, rule))
        if not found:
            return SourceOutcome(
                raw=attempts,
                reason=(f"{self.name}: {len(cuts)} cut(s) of "
                        f"{parent.smiles} and {len(self._fragments)} "
                        f"library piece(s) made nothing new"))
        return SourceOutcome(found=tuple(found), raw=attempts)


#: How many products one matched-pair proposal returns at most. A mined
#: table applied to a parent is combinatorial in (cuts x replacements): a
#: table mined from a few dozen chromophores already offers hundreds, so
#: the source stops at a bound it names in the record through ``omitted``.
MAX_MATCHED_PAIR_PRODUCTS = 200

MMP_PREFIX = "mmp:"


class MatchedPairSource:
    """A molecule SET as a space source: ``mmp:<path>``.

    The counterpart of ``ruleset:<path>``. A rule file says which
    replacements the literature makes; this source works out which
    replacements a DATA SET makes, by matched molecular pair analysis
    (Hussain and Rea 2010; the indexing and the size discipline follow
    mmpdb, Dalke, Hert and Kramer 2018), and offers those. The mining is
    in :mod:``delfin.chemdarwin.matched_pairs``; what is here is the
    source contract around it.

    Why it is worth having beside the curated file: the file carries what
    somebody wrote down, and a user's own series carries what their group
    actually makes -- including the replacements nobody published. The two
    are the same KIND of knowledge and the space records which it used, so
    a mined product is never mistaken for a cited one: the rule in the
    record carries the support, the number of distinct contexts the
    transformation was seen in.

    The support floor is what keeps the space worth measuring. A
    transformation seen in ONE context is an observation about one
    molecule; the default floor of two is the lowest number that is not
    that, and the record names the floor the space was built with.

    ``needs_data`` refuses a caller who named no file, the same contract
    the rule-set, fragment and CReM sources have.
    """

    #: What a space record adds for this source: the file it mined, the
    #: sha256 of its bytes, the floor and the size bound it mined under,
    #: and what the mining found.
    record_provenance: dict

    def __init__(self, path: "str | Path | None" = None, *,
                 min_support: int | None = None,
                 max_variable_heavy: int | None = None,
                 max_products: int = MAX_MATCHED_PAIR_PRODUCTS) -> None:
        from .matched_pairs import (DEFAULT_MAX_VARIABLE_HEAVY,
                                    DEFAULT_MIN_SUPPORT)

        self.name = (f"{MMP_PREFIX}{path}" if path is not None
                     else MMP_PREFIX.rstrip(":") + ":")
        self.parents_wanted = 1
        if int(max_products) < 1:
            # A cap of zero is not a bounded source, it is a source that
            # proposes nothing while every transformation applies -- and
            # it answered "none applies", which is a different statement.
            raise ValueError(
                "a matched-pair source must be allowed at least one "
                f"product per proposal (got max_products={max_products})")
        self.max_products = int(max_products)
        self.min_support = (DEFAULT_MIN_SUPPORT if min_support is None
                            else int(min_support))
        self.max_variable_heavy = (
            DEFAULT_MAX_VARIABLE_HEAVY if max_variable_heavy is None
            else int(max_variable_heavy))
        self.record_provenance = {}
        self.transformations = None
        if path is None:
            self.needs_data = ("the path to a file of molecules, one SMILES "
                               f"per line, as in {MMP_PREFIX}/path/to/"
                               "series.smi")
            return
        from .matched_pairs import (load_molecules_with_digest,
                                    mine_transformations)
        # Read and mined HERE, at construction, in ONE read: a line RDKit
        # cannot read is refused with its file and 1-based number before
        # the build touches a seed, and the digest in the record is of the
        # bytes these transformations were mined from -- not of a second
        # read of a path somebody replaced in between.
        molecules, digest = load_molecules_with_digest(path)
        self.transformations = mine_transformations(
            molecules, min_support=self.min_support,
            max_variable_heavy=self.max_variable_heavy)
        self.needs_data = None
        self.record_provenance = {
            "file": str(path),
            "sha256": digest,
            "molecules": self.transformations.molecules,
            "shared_contexts": self.transformations.contexts,
            "transformations": self.transformations.pairs,
            "min_support": self.min_support,
            "max_variable_heavy": self.max_variable_heavy,
        }

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from .matched_pairs import apply_transformations

        parent = parents[0]
        if self.transformations is None:
            return SourceOutcome(
                reason=f"{self.name}: no molecule file was named")
        if not self.transformations.table:
            return SourceOutcome(
                reason=(f"{self.name}: the file holds no transformation "
                        f"seen in {self.min_support} or more contexts"))
        products, attempted, omitted = apply_transformations(
            parent.smiles, self.transformations,
            max_products=self.max_products)
        if not products:
            # The omission count travels even here: a source that found
            # nothing because its own cap stopped everything must not read
            # as a source nothing applied to.
            return SourceOutcome(
                raw=attempted, omitted=omitted,
                reason=(f"{self.name}: none of the "
                        f"{self.transformations.pairs} mined "
                        f"transformation(s) applies to {parent.smiles}"))
        # The support travels WITH the transformation: a reader of the
        # record must be able to tell a replacement seen in two contexts
        # from one seen in twenty, because that is the whole difference
        # between a mined rule and a guess.
        found = tuple((product, f"{rule}  # support {support}")
                      for product, rule, support in products)
        return SourceOutcome(found=found, raw=attempted, omitted=omitted)

#: How many assembled molecules one BRICS proposal returns at most. The
#: assembly is combinatorial in the fragment pool -- two chromophores give a
#: pool of six pieces and an unbounded enumeration keeps extending biphenyl
#: chains -- so the source stops at a bound it names in the record.
MAX_BRICS_PRODUCTS = 100

#: How many configurations of ONE flat product are entered at most. BRICS
#: rebuilds a double bond without a configuration; 4 covers the two
#: configurations of two such bonds, which is what a push-pull chromophore
#: with an extended bridge has.
MAX_BRICS_ISOMERS = 4

#: The BRICS operations this package offers, and what each does.
BRICS_KINDS = {
    "build": "reassemble the pieces of both parents under the BRICS rules",
}

#: The name prefix of the BRICS family: ``brics:<kind>``.
BRICS_PREFIX = "brics:"


def unspecified_double_bonds(mol) -> list[int]:
    """The double bonds with two distinguishable sides and no configuration.

    One implementation for every source that has to answer the question: an
    assembly rebuilds a bridge flat, an archive entry arrives flat, and both
    need the same list before either can say what the molecule IS.
    """
    from rdkit import Chem

    return [element.centeredOn
            for element in Chem.FindPotentialStereo(mol)
            if element.type == Chem.StereoType.Bond_Double
            and element.specified != Chem.StereoSpecified.Specified]


def set_double_bond(mol, index: int, stereo) -> bool:
    """Write one configuration onto one double bond; False if it has no sides.

    The reference atoms are set here and not left to RDKit: a bond carrying a
    configuration without them is written back to SMILES WITHOUT it, which is
    how a configured product can still read as flat.
    """
    bond = mol.GetBondWithIdx(index)
    if len(bond.GetStereoAtoms()) == 2:
        # The bond already names the two atoms its configuration is read
        # against: keep them. Choosing new reference atoms while inverting
        # the label cancels the inversion -- measured on C/C=C(\C)F, where
        # the first neighbour in atom order is the OTHER substituent, so the
        # "flip" answered the parent again and the source then refused a
        # molecule that does have a configured bond.
        bond.SetStereo(stereo)
        return True
    begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
    left = next((neighbour.GetIdx() for neighbour in begin.GetNeighbors()
                 if neighbour.GetIdx() != end.GetIdx()), None)
    right = next((neighbour.GetIdx() for neighbour in end.GetNeighbors()
                 if neighbour.GetIdx() != begin.GetIdx()), None)
    if left is None or right is None:
        return False
    bond.SetStereoAtoms(left, right)
    bond.SetStereo(stereo)
    return True


def configurations(mol, max_isomers: int) -> tuple[list[str], bool, int]:
    """The configurations, whether it was bounded, and how many bonds it set.

    Only DOUBLE BONDS are enumerated, not unspecified stereocentres: what this
    answers is the flat bridge a reassembly or an archive entry carries, and
    enumerating every centre of a large molecule would return a combinatorial
    list nobody asked for.
    """
    import itertools

    from rdkit import Chem

    flat = unspecified_double_bonds(mol)
    if not flat:
        return [Chem.MolToSmiles(mol)], False, 0
    ceiling = max(1, int(max_isomers))
    width = 1
    while width < len(flat) and 2 ** (width + 1) <= ceiling:
        width += 1
    # More flat bonds than the bound can configure: the ones left keep
    # whatever RDKit wrote, and the caller is told it stopped early.
    bounded = width < len(flat)
    out: list[str] = []
    for choice in itertools.product(
            (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ), repeat=width):
        if len(out) >= ceiling:
            # A ceiling below the configurations of even one bond still
            # bounds the answer: returning two under a stated maximum of one
            # is a record that claims a number no run honoured.
            bounded = True
            break
        copy = Chem.Mol(mol)
        for index, stereo in zip(flat[:width], choice):
            set_double_bond(copy, index, stereo)
        smiles = Chem.MolToSmiles(copy)
        if smiles not in out:
            out.append(smiles)
    return out, bounded, width


#: How many configurations one stereo proposal returns at most.
MAX_STEREO_PRODUCTS = 16

#: The two stereochemical operations, and what each does.
STEREO_KINDS = {
    "enumerate": "give every configuration to a double bond left unspecified",
    "flip": "invert one specified double-bond configuration at a time",
}

#: The name prefix of the stereochemical family: ``stereo:<kind>``.
STEREO_PREFIX = "stereo:"


class StereoSource:
    """Configuration as a mutation: ``stereo:enumerate`` and ``stereo:flip``.

    The cheapest change this package can make to a molecule, and one the
    other sources cannot make at all: the connectivity stays exactly as it is
    and only the geometry about a double bond changes. It matters because the
    properties this package searches for do not survive it -- measured on the
    stilbene seed with the response chain of this package, the Z isomer of
    the bridge answers beta_HRS 113.05 against the E isomer's 230.90.

    ``enumerate`` is the archive case: an entry that arrives as a flat SMILES
    is not one molecule but two, and this source says which two. ``flip``
    is the search case: it offers the other configuration of a bond that has
    one, so a loop can ask whether the isomer it was handed is the better of
    the pair instead of assuming it.
    """

    #: What a space record adds for this source: the operation and its bound.
    record_provenance: dict

    def __init__(self, kind: str = "enumerate", *,
                 max_products: int | None = None) -> None:
        if kind not in STEREO_KINDS:
            raise KeyError(f"no ChemDarwin stereo operation {kind!r}; "
                           f"available: {sorted(STEREO_KINDS)}")
        self.kind = kind
        self.name = f"{STEREO_PREFIX}{kind}"
        self.parents_wanted = 1
        self.needs_data = None
        self.max_products = (MAX_STEREO_PRODUCTS if max_products is None
                             else int(max_products))
        self.record_provenance = {"kind": self.kind,
                                  "max_products": self.max_products}

    def _flips(self, mol) -> list[tuple[str, str]]:
        """Each specified double bond inverted once, with what was done."""
        from rdkit import Chem

        opposite = {Chem.BondStereo.STEREOE: Chem.BondStereo.STEREOZ,
                    Chem.BondStereo.STEREOZ: Chem.BondStereo.STEREOE,
                    Chem.BondStereo.STEREOTRANS: Chem.BondStereo.STEREOCIS,
                    Chem.BondStereo.STEREOCIS: Chem.BondStereo.STEREOTRANS}
        label = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z",
                 Chem.BondStereo.STEREOTRANS: "trans",
                 Chem.BondStereo.STEREOCIS: "cis"}
        out: list[tuple[str, str]] = []
        for bond in mol.GetBonds():
            stereo = bond.GetStereo()
            if stereo not in opposite:
                continue
            copy = Chem.Mol(mol)
            if not set_double_bond(copy, bond.GetIdx(), opposite[stereo]):
                continue
            begin = bond.GetBeginAtomIdx() + 1
            end = bond.GetEndAtomIdx() + 1
            out.append((Chem.MolToSmiles(copy),
                        f"{self.name}: {label[stereo]} to "
                        f"{label[opposite[stereo]]} at the double bond "
                        f"between atoms {begin} and {end}"))
        return out

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from rdkit import Chem

        if not parents:
            return SourceOutcome(reason=f"{self.name}: no parent")
        parent = parents[0].smiles
        mol = Chem.MolFromSmiles(parent)
        if mol is None:
            return SourceOutcome(
                reason=f"{self.name}: RDKit cannot read {parent!r}")
        bounded = False
        if self.kind == "enumerate":
            flat = unspecified_double_bonds(mol)
            products, bounded, configured = configurations(mol,
                                                           self.max_products)
            # What the rule says is what was DONE: under a bound only the
            # first bonds are configured, and a rule that named every
            # unspecified bond described work the product does not carry.
            if configured >= len(flat):
                did = (f"{len(flat)} unspecified double bond(s) given a "
                       f"configuration")
            else:
                did = (f"{configured} of {len(flat)} unspecified double "
                       f"bond(s) given a configuration, the rest left as "
                       f"they were")
            made = [(smiles, f"{self.name}: {did}") for smiles in products]
        else:
            made = self._flips(mol)
            if len(made) > self.max_products:
                made = made[:self.max_products]
                bounded = True
        canon_parent = canonical(parent) or parent
        found: list[tuple[str, ...]] = []
        seen: set[str] = set()
        for smiles, rule in made:
            canon = canonical(smiles)
            if canon is None or canon == canon_parent or canon in seen:
                continue
            seen.add(canon)
            found.append((canon, rule))
        if not found:
            if self.kind == "enumerate":
                why = ("every double bond of it already carries a "
                       "configuration")
            else:
                why = "it has no configured double bond to invert"
            return SourceOutcome(
                raw=len(made), bounded=bounded,
                reason=f"{self.name}: {parent} is unchanged -- {why}")
        return SourceOutcome(found=tuple(found), raw=len(made),
                             bounded=bounded)

class BricsSource:
    """Both parents cut into BRICS pieces and reassembled: ``brics:build``.

    The third published way this package offers to leave a seed: not a
    curated rule, not one library piece grafted into one cut, but the parents
    taken apart at the bonds medicinal chemistry breaks and built back up
    from the pool. The rules are the published ones (Degen, Wagner, Lessel,
    Rarey, *ChemMedChem* 3, 1503 (2008)) and the implementation is RDKit's
    own ``rdkit.Chem.BRICS``: no second rule set appears here, and no
    dependency is added.

    What it reaches that the fragment source cannot: a product that keeps
    NEITHER parent whole. Measured on the stilbene seed with its
    dicyanovinyl mutant (2026-12-31): the pool is six pieces and the assembly
    answers the donor directly on the dicyanovinyl acceptor, the biphenyl
    homologues of both parents, and the seed itself.

    CONFIGURATION is the catch, and the reason this source does more than
    call RDKit. BRICS cuts the stilbene bridge into two alkene halves and
    builds them back as ``C=C`` with no configuration at all, so the E and
    the Z molecule would share one entry that no later reader could tell
    apart -- and the two differ in exactly the properties this package
    searches for. A product whose double bond came back unspecified is
    therefore entered as its CONFIGURATIONS, each a molecule of its own, up
    to :data:`MAX_BRICS_ISOMERS`; beyond that the proposal says it was
    bounded.

    The gate reference for an assembly is the first parent. A product built
    from a shared pool descends from both, and "lost a protected group" has
    no meaning against a pool; the first parent is the reading this source
    declares, and a caller who needs more asks the forbidden half, which is
    about what a product FORMS rather than what it kept.
    """

    #: What a space record adds for this source: the bounds it ran under.
    record_provenance: dict

    def __init__(self, kind: str = "build", *,
                 max_products: int | None = None,
                 max_isomers: int | None = None) -> None:
        if kind not in BRICS_KINDS:
            raise KeyError(f"no ChemDarwin BRICS operation {kind!r}; "
                           f"available: {sorted(BRICS_KINDS)}")
        self.kind = kind
        self.name = f"{BRICS_PREFIX}{kind}"
        self.parents_wanted = 2
        self.needs_data = None
        self.max_products = (MAX_BRICS_PRODUCTS if max_products is None
                             else int(max_products))
        self.max_isomers = (MAX_BRICS_ISOMERS if max_isomers is None
                            else int(max_isomers))
        self.record_provenance = {"kind": self.kind,
                                  "max_products": self.max_products,
                                  "max_isomers": self.max_isomers}

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from rdkit import Chem
        from rdkit.Chem import BRICS

        if len(parents) < 2:
            return SourceOutcome(
                reason=(f"{self.name}: an assembly needs two parents, got "
                        f"{len(parents)}"))
        first, second = parents[0].smiles, parents[1].smiles
        pool: set[str] = set()
        for smiles in (first, second):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return SourceOutcome(
                    reason=f"{self.name}: RDKit cannot read {smiles!r}")
            pool |= set(BRICS.BRICSDecompose(mol))
        pieces = [Chem.MolFromSmiles(piece) for piece in sorted(pool)]
        pieces = [piece for piece in pieces if piece is not None]
        if len(pieces) < 2:
            return SourceOutcome(
                reason=(f"{self.name}: BRICS finds no bond it may cut in "
                        f"{first} or {second}, so there is nothing to "
                        f"reassemble"))
        found: list[tuple[str, ...]] = []
        seen: set[str] = set()
        raw = 0
        bounded = False
        # scrambleReagents=False: the enumeration order is the pool order,
        # which is sorted here, so the same two parents answer the same
        # products in the same order on every machine.
        for assembled in BRICS.BRICSBuild(pieces, scrambleReagents=False):
            if len(found) >= self.max_products:
                bounded = True
                break
            raw += 1
            try:
                assembled.UpdatePropertyCache(strict=False)
                Chem.SanitizeMol(assembled)
            except Exception:  # RDKit raises its own exception types
                continue
            # Read back through SMILES before anything is said about the
            # product's stereochemistry: on the molecule the builder hands
            # over, FindPotentialStereo answered nothing for the very bridge
            # it had just rebuilt flat (measured 2026-12-31), and three
            # products went into the space without a configuration.
            assembled = Chem.MolFromSmiles(Chem.MolToSmiles(assembled))
            if assembled is None:
                continue
            products, cut_short, _set = configurations(assembled,
                                                       self.max_isomers)
            bounded = bounded or cut_short
            for product in products:
                if len(found) >= self.max_products:
                    # One assembly can answer several configurations, and the
                    # outer check runs only between assemblies: without this,
                    # a cap of 13 returned 14 products.
                    bounded = True
                    break
                if product in (first, second) or product in seen:
                    continue
                seen.add(product)
                rebuilt = Chem.MolFromSmiles(product)
                if rebuilt is None:
                    continue
                # The pieces the product is made of, in the same BRICS
                # vocabulary the pool is written in: what a chemist checks
                # the assembly against.
                rule = ("brics: "
                        + " + ".join(sorted(BRICS.BRICSDecompose(rebuilt))))
                found.append((product, rule, (first, second)))
        if not found:
            return SourceOutcome(
                raw=raw, bounded=bounded,
                reason=(f"{self.name}: {raw} assembly/assemblies of "
                        f"{len(pieces)} piece(s) from {first} and {second} "
                        f"made nothing new"))
        return SourceOutcome(found=tuple(found), raw=raw, bounded=bounded)


#: How many cut pairs one crossover proposal grafts at most. Both parents
#: are offered every cut matched-pair analysis finds, so the pairs are the
#: product of two cut lists -- 8 by 1 on the measured stilbene pair, but a
#: large pair of parents reaches hundreds, and every pair costs a graft.
#: Above this bound the pairs are DRAWN from the run's RNG rather than taken
#: in iteration order, so a bounded proposal stays reproducible by seed.
MAX_CROSSOVER_PAIRS = 200

#: The crossover operations this package offers, and what each does. One
#: for now; a swap of whole RING SYSTEMS belongs beside it under the same
#: prefix and needs a cutter this one does not have (see the class).
CROSSOVER_KINDS = {
    "graph": "recombine two parents at one acyclic bond of each",
}

#: The name prefix of the crossover family: ``crossover:<kind>``.
CROSSOVER_PREFIX = "crossover:"


class CrossoverSource:
    """Two parents recombined at their own bonds: ``crossover:graph``.

    Every other source in this module proposes from ONE molecule. A loop
    with only those walks away from its seed one group at a time and can
    never put what two parents learned into one child, which is the half of
    a genetic algorithm the benchmark literature measures every later
    method against: the graph-based GA of Jensen, *Chem. Sci.* **10**, 3567
    (2019) cuts two parents and recombines the halves, and on the usual
    objectives it matches or beats the generative models of its time.

    It writes no chemistry of its own and no second engine. The cut is
    RDKit's matched-pair cutter and the graft is RDKit's ``molzip``, the
    same two steps :class:`FragmentSource` takes --  what differs is where
    the incoming piece comes from: not a curated library file but the OTHER
    PARENT's own cut. The matched-pair size constraint therefore holds here
    too (the piece that stays is larger than the piece replaced), which is
    what keeps a child a recombination of its parents rather than a new
    molecule that kept neither.

    BOTH directions are proposed, which is the paper's two children: the
    first parent keeping and the second donating, and the other way round.
    Measured on 4-dimethylamino-4'-nitrostilbene with 1,4-dicyanobenzene
    (2026-12-31): 6 products, 3 per direction, among them the seed with the
    partner's nitrile in place of its nitro group (the published
    acceptor-swap move) and 4-dimethylaminobenzonitrile, the partner
    carrying the seed's donor.

    Measured again on two parents the libraries had already improved -- the
    seed with a dicyanovinyl acceptor (beta_HRS 373.07 in 1e-30 esu) and the
    seed with a pyrrolidino donor (255.01): 24 children from the one pair, 4
    of them above BOTH parents, the best at 705.73 -- parent one's vinylic
    acceptor carrying parent two's nitro group, 1.9 times the better parent
    and 3.1 times the seed. Against a weak partner (1,4-dicyanobenzene,
    beta 0.00) the same source answered 6 children and none above the seed:
    recombination earns its oracle calls between parents that are already
    good, which is the selector's business and not this source's.

    WHERE a piece may land can be declared, for the same measured reason the
    fragment libraries declare it: 1 of those 6 products is the N-cyanamide
    of the seed's dimethylamino donor, a molecule RDKit accepts and nobody
    would make. The context is a SMARTS the kept parent's exposed atom must
    match (``--source-data crossover:graph="[c]"`` for the ring positions
    alone), and a SMARTS RDKit cannot read is refused at selection with the
    text it was given.

    NOT here: the ring crossover of the same paper, which cuts two bonds
    INSIDE a ring and recombines the halves into a new ring. The cutter
    this source reuses cuts acyclic bonds only, so a ring system is moved
    whole or not at all; the ring-level operation is its own source with
    its own guarantees, not a flag on this one.

    The record names both parents of every product (the one that kept and
    the one that donated), and the rule is the transformation itself --
    what came out, what went in -- so a reader repeats the step by hand.
    """

    #: What a space record adds for this source: the filter it ran under.
    record_provenance: dict

    def __init__(self, kind: str = "graph", attach: str | None = None, *,
                 max_cuts: int | None = None, min_kept: int | None = None,
                 max_removed_fraction: float | None = None,
                 max_pairs: int | None = None) -> None:
        from .fragments import (MAX_CUTS, MAX_REMOVED_FRACTION,
                                MIN_KEPT_HEAVY_ATOMS)
        if kind not in CROSSOVER_KINDS:
            raise KeyError(f"no ChemDarwin crossover {kind!r}; available: "
                           f"{sorted(CROSSOVER_KINDS)}")
        self.kind = kind
        self.name = f"{CROSSOVER_PREFIX}{kind}"
        self.parents_wanted = 2
        self.needs_data = None
        self.max_cuts = MAX_CUTS if max_cuts is None else int(max_cuts)
        self.min_kept = (MIN_KEPT_HEAVY_ATOMS if min_kept is None
                         else int(min_kept))
        self.max_removed_fraction = (
            MAX_REMOVED_FRACTION if max_removed_fraction is None
            else float(max_removed_fraction))
        self.max_pairs = (MAX_CROSSOVER_PAIRS if max_pairs is None
                          else int(max_pairs))
        self.attach_smarts = attach or None
        self._attach = None
        if self.attach_smarts is not None:
            from rdkit import Chem
            # Compiled HERE, at selection: a misspelt context must fail
            # with the text the caller gave, before a build spends a cut on
            # it, and compiling it per cut was measured to cost more than
            # the chemistry on the fragment source.
            self._attach = Chem.MolFromSmarts(self.attach_smarts)
            if self._attach is None:
                raise ValueError(
                    f"{self.name}: RDKit cannot read the attachment context "
                    f"{self.attach_smarts!r}")
        self.record_provenance = {
            "kind": self.kind,
            "max_cuts": self.max_cuts,
            "min_kept_heavy_atoms": self.min_kept,
            "max_removed_fraction": self.max_removed_fraction,
            "max_pairs": self.max_pairs,
            "attach": self.attach_smarts,
        }

    def _piece(self, cut):
        """The other parent's removed half, as a graftable fragment."""
        from rdkit import Chem

        from .fragments import Fragment, attachment_labels
        mol = Chem.MolFromSmiles(cut.removed)
        if mol is None:
            return None
        return Fragment(smiles=cut.removed, comment="", line_number=0,
                        attachments=attachment_labels(mol))

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from .fragments import cut_attaches_to, cuts_of, graft

        if len(parents) < 2:
            return SourceOutcome(
                reason=(f"{self.name}: crossover needs two parents, got "
                        f"{len(parents)}"))
        first, second = parents[0].smiles, parents[1].smiles
        if first == second:
            return SourceOutcome(
                reason=(f"{self.name}: both parents are {first}; crossover "
                        f"recombines two different molecules"))
        cuts = {smiles: cuts_of(smiles, max_cuts=self.max_cuts,
                                min_kept=self.min_kept,
                                max_removed_fraction=self.max_removed_fraction)
                for smiles in (first, second)}
        if not cuts[first] and not cuts[second]:
            return SourceOutcome(
                reason=(f"{self.name}: no cut of {first} or {second} leaves "
                        f"more than it removes"))
        pairs: list[tuple[str, str, object, object]] = []
        for keeper, donor in ((first, second), (second, first)):
            keeps = cuts[keeper]
            if self._attach is not None:
                keeps = [cut for cut in keeps
                         if cut_attaches_to(cut, self._attach)]
            for cut in keeps:
                for other in cuts[donor]:
                    if other.arity == cut.arity:
                        pairs.append((keeper, donor, cut, other))
        if not pairs:
            if self._attach is not None:
                return SourceOutcome(
                    reason=(f"{self.name}: no cut of {first} or {second} "
                            f"exposes an atom this context attaches to "
                            f"({self.attach_smarts})"))
            return SourceOutcome(
                reason=(f"{self.name}: the cuts of {first} and {second} "
                        f"leave no two halves of the same arity"))
        omitted = max(0, len(pairs) - self.max_pairs)
        if omitted:
            # Drawn, not truncated: taking the first N would make the
            # products depend on the cutter's iteration order, which is
            # neither the caller's choice nor reproducible as a sample.
            # The number left out travels with the answer -- measured on a
            # pair of substituted hexyl phenols, 1060 eligible pairs and
            # 200 grafted, which a silent cap let a depth-one build report
            # as a complete sweep.
            pairs = rng.sample(pairs, self.max_pairs)
        found: list[tuple[str, ...]] = []
        seen: set[str] = set()
        for keeper, donor, cut, other in pairs:
            piece = self._piece(other)
            if piece is None:
                continue
            product, _reason = graft(cut, piece)
            if product is None or product in (first, second):
                # A graft that is not a molecule, and a recombination that
                # reproduced a parent, are both nothing new; ``raw`` counts
                # them.
                continue
            if product in seen:
                continue
            seen.add(product)
            # What came out and what went in, with the parent the piece
            # came from: the step a chemist repeats by hand.
            rule = f"{cut.removed} >> {other.removed}  # from {donor}"
            found.append((product, rule, (keeper, donor)))
        if not found:
            return SourceOutcome(
                raw=len(pairs), omitted=omitted,
                reason=(f"{self.name}: {len(pairs)} recombination(s) of "
                        f"{first} and {second} made nothing new"))
        return SourceOutcome(found=tuple(found), raw=len(pairs),
                             omitted=omitted)


#: The string-level operations this package offers, and what each does.
#: One for now; the family is a dict because the published method has a
#: second half (the chemical PATH between two molecules by token
#: interpolation) that belongs beside it under the same prefix.
SELFIES_KINDS = {
    "mutate": "replace, insert or delete one SELFIES token of the parent",
}

#: The name prefix of the string-level family: ``selfies:<kind>``.
SELFIES_PREFIX = "selfies:"

#: How many mutants one call draws per parent. The published method draws
#: many and keeps what scores; a space keeps everything it reaches, so the
#: number is what bounds the round rather than what the search spends.
SELFIES_PROPOSALS_DEFAULT = 8


class SelfiesSource:
    """String mutation as a space source: ``selfies:mutate``.

    The first of the package's three levels (see
    :mod:``delfin.chemdarwin.strings``): the parent is written as a SELFIES
    string and one token is replaced, inserted or deleted. Every token
    sequence decodes to a valid molecule, so this level reaches molecules
    no reaction rule and no fragment library can name -- a different ring
    size, a different skeleton, an element the rules never introduce.

    IT IS WIDE, NOT SAFE, and the module docstring carries the measurement
    that says so: on 4-dimethylamino-4'-nitrostilbene most mutants are
    valid molecules that are no longer chromophores. What makes it usable
    is the caller's constraint (:class:``Gate``), which refuses a product
    that loses the substructure the caller named. Offering the method and
    bounding the method are two different decisions, and the space keeps
    them apart.

    No data and no weights: the only thing it needs is the ``selfies``
    package (Apache-2.0), which DELFIN neither ships nor installs. An
    absent package is refused BY NAME at propose time, the same seam the
    CReM source has, and the record names the version that ran -- a string
    edit means something different under a different grammar version.
    """

    record_provenance: dict

    def __init__(self, kind: str = "mutate", *, alphabet: str = "parent",
                 edits: int = 1,
                 proposals: int = SELFIES_PROPOSALS_DEFAULT) -> None:
        from .strings import ALPHABET_KINDS, selfies_version

        if kind not in SELFIES_KINDS:
            raise KeyError(f"no SELFIES operation {kind!r}; available: "
                           f"{sorted(SELFIES_KINDS)}")
        if alphabet not in ALPHABET_KINDS:
            raise KeyError(f"no SELFIES alphabet {alphabet!r}; available: "
                           f"{sorted(ALPHABET_KINDS)}")
        self.kind = kind
        self.name = f"{SELFIES_PREFIX}{kind}"
        self.parents_wanted = 1
        self.alphabet = alphabet
        self.edits = max(1, int(edits))
        self.proposals = max(1, int(proposals))
        # Nothing to supply: the package is the operator's to install, not
        # data a caller passes, so the refusal is not a needs_data one.
        self.needs_data = None
        # What a reader needs to repeat the draw: the grammar's version,
        # the alphabet it drew from, how many edits one mutant carries and
        # how many were drawn per parent. The seed itself is the space's.
        self.record_provenance = {"package": "selfies",
                                  "version": selfies_version(),
                                  "alphabet": self.alphabet,
                                  "edits": self.edits,
                                  "proposals": self.proposals}

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from .strings import mutate, selfies_importable, selfies_version

        if not selfies_importable():
            return SourceOutcome(reason=(
                f"{self.name} needs the 'selfies' Python package "
                f"(aspuru-guzik-group/selfies, Apache-2.0), which DELFIN "
                f"neither ships nor installs. Install it to use the "
                f"string level."))
        # The version is read once per call, not at construction: a source
        # built before the package was installed would otherwise record an
        # empty version for a run that had one.
        self.record_provenance["version"] = selfies_version()
        parent = parents[0]
        found: list[tuple[str, ...]] = []
        reasons: list[str] = []
        for _ in range(self.proposals):
            try:
                product, rule = mutate(parent.smiles, rng,
                                       alphabet_kind=self.alphabet,
                                       edits=self.edits)
            except ValueError as exc:
                # The parent cannot be written as SELFIES at all: the same
                # refusal for every draw, so it is reported once.
                return SourceOutcome(reason=f"{self.name}: {exc}")
            if product is None:
                reasons.append(rule)
                continue
            if product == parent.smiles:
                continue
            found.append((product, rule))
        if not found:
            return SourceOutcome(
                raw=self.proposals,
                reason=(f"{self.name}: {self.proposals} draw(s) from "
                        f"{parent.smiles} made nothing new"
                        + (f"; {reasons[0]}" if reasons else "")))
        return SourceOutcome(found=tuple(found), raw=self.proposals)


#: The model family's one kind so far: a program that answers the contract
#: in :mod:``delfin.chemdarwin.models``. Named kinds, not one bare name, so a
#: second way of reaching a model (an in-process adapter against a package
#: whose API has been verified) can sit beside it without renaming this one.
MODEL_KINDS = {
    "command": "a program of the caller's that proposes molecules",
}

#: The name prefix of the model family: ``model:<kind>``.
MODEL_PREFIX = "model:"

#: The ``--source-data`` key that names the weights, beside the one that names
#: the command. Weights are the caller's file and DELFIN never reads them:
#: the path is handed to the program and its digest goes into the record,
#: so a space says WHICH model produced it.
MODEL_WEIGHTS_KEY = "model:weights"

#: How many molecules one call asks the program for.
MODEL_COUNT_DEFAULT = 8


class ModelSource:
    """A model as a space source: ``model:command``.

    Scaffold decoration, linker design, flow networks and sequence models
    all answer the same question a rule answers -- given a molecule,
    propose related ones -- and all of them carry weights whose licence is
    decided per file. DELFIN therefore embeds none of them: the caller
    names a PROGRAM, DELFIN runs it under the contract in
    :mod:``delfin.chemdarwin.models``, and every line it prints is
    canonicalised and gated like any other proposal.

    Nothing is downloaded and no model file is read here. What the record
    carries is the command and its digest, the weights path the caller
    named and ITS digest, and the contract version the call was made under.

    The program is code DELFIN did not write, so it is run with argv and
    never through a shell, with the credentials scrubbed out of its
    environment, and bounded in time and in output. See the module for the
    whole list.
    """

    record_provenance: dict

    def __init__(self, kind: str = "command", command: str | None = None,
                 weights: str | None = None, *,
                 count: int = MODEL_COUNT_DEFAULT,
                 timeout_s: int | None = None) -> None:
        from .models import DEFAULT_TIMEOUT_S, MODEL_CONTRACT

        if kind not in MODEL_KINDS:
            raise KeyError(f"no model kind {kind!r}; available: "
                           f"{sorted(MODEL_KINDS)}")
        self.kind = kind
        self.name = f"{MODEL_PREFIX}{kind}"
        self.parents_wanted = 1
        self.command = command
        self.weights = weights
        self.count = max(1, int(count))
        self.timeout_s = (DEFAULT_TIMEOUT_S if timeout_s is None
                          else int(timeout_s))
        self.needs_data = None if command is not None else (
            f"the model program for {self.name}, as --source-data "
            f"{self.name}=<path>; it answers {MODEL_CONTRACT}")
        self.record_provenance = {}
        if command is None:
            return
        self.record_provenance = {
            "file": str(command),
            "sha256": self._digest_of(command),
            "weights": str(weights) if weights else None,
            "weights_sha256": self._digest_of(weights) if weights else None,
            "contract": MODEL_CONTRACT,
            "count": self.count,
            "timeout_s": self.timeout_s,
        }

    @staticmethod
    def _digest_of(path: str | None) -> str:
        """The sha256 of a file the caller named, or the empty string.

        A digest that cannot be computed is reported as empty rather than
        raised: the command itself is refused by
        :func:``delfin.chemdarwin.models.command_error`` with a better
        message, and a weights file that is a directory (a checkpoint
        directory is a real shape) has no single digest to give.
        """
        if not path:
            return ""
        try:
            return sha256_file(Path(path))
        except Exception:
            return ""

    def command_error(self) -> str:
        """Why this source cannot run, or the empty string if it can."""
        from .models import command_error

        if self.command is None:
            return (f"{self.name} needs the model program: pass "
                    f"--source-data {self.name}=<path>")
        return command_error(self.command)

    def propose(self, parents: Sequence[Candidate],
                rng: random.Random) -> SourceOutcome:
        from .models import run_model

        error = self.command_error()
        if error:
            return SourceOutcome(reason=f"{self.name}: {error}")
        parent = parents[0]
        # The seed is drawn from the space's RNG and handed on, so a
        # program that honours it reproduces with the space; one that
        # ignores it is recorded with the seed it was given anyway, which
        # is what tells a reader the space is not reproducible.
        seed = rng.randrange(2 ** 31)
        lines, dropped, reason = run_model(self.command, parent.smiles,
                                           count=self.count, seed=seed,
                                           weights=self.weights,
                                           timeout_s=self.timeout_s)
        if reason:
            return SourceOutcome(reason=f"{self.name}: {reason}")
        name = Path(self.command).name
        found = [(line, f"model {name} @seed {seed}") for line in lines
                 if line != parent.smiles]
        if not found:
            return SourceOutcome(
                raw=len(lines) + dropped,
                reason=(f"{self.name}: {name} answered {len(lines)} line(s), "
                        f"none of them a molecule other than the parent"
                        + (f" ({dropped} line(s) were not one SMILES)"
                           if dropped else "")))
        return SourceOutcome(found=tuple(found), raw=len(lines) + dropped)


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


def ruleset_path(name: str) -> "str | None":
    """The rule-file path a ``ruleset:<path>`` source name carries.

    ``None`` for every other name AND for the unconfigured spellings
    (``ruleset`` / ``ruleset:``), which ask for the rule-set source kind
    without naming a file: those are not paths, and an empty string would
    let a typo read as "a file called nothing".
    """
    if name == RULESET_PREFIX.rstrip(":") or name == RULESET_PREFIX:
        return None
    if name.startswith(RULESET_PREFIX):
        path = name[len(RULESET_PREFIX):]
        return path if path else None
    return None


def fragment_path(name: str) -> str | None:
    """The library path a ``fragment:<path>`` source name carries.

    ``None`` for every other name AND for the unconfigured spellings
    (``fragment`` / ``fragment:``), exactly as :func:``ruleset_path`` does
    for its family.
    """
    if name == FRAGMENT_PREFIX.rstrip(":") or name == FRAGMENT_PREFIX:
        return None
    if name.startswith(FRAGMENT_PREFIX):
        path = name[len(FRAGMENT_PREFIX):]
        return path if path else None
    return None


def mmp_path(name: str) -> str | None:
    """The molecule-file path an ``mmp:<path>`` source name carries.

    ``None`` for every other name AND for the unconfigured spellings
    (``mmp`` / ``mmp:``), exactly as :func:``ruleset_path`` does for its
    family.
    """
    if name == MMP_PREFIX.rstrip(":") or name == MMP_PREFIX:
        return None
    if name.startswith(MMP_PREFIX):
        path = name[len(MMP_PREFIX):]
        return path if path else None
    return None


def operator_sources() -> tuple[OperatorSource, ...]:
    """Every registered operator as a source, in sorted name order."""
    _ensure_operators_registered()
    return tuple(OperatorSource(get_operator(name))
                 for name in sorted(OPERATORS))


def source_names() -> list[str]:
    """Every source name this build can serve, sorted.

    The CReM sources are listed whether or not the package is importable:
    the command line must show them and then refuse BY NAME when the
    caller's machine lacks the package or the database -- a source hidden
    from the list cannot be named back to the person who needs to install
    something.

    A curated rule file is a source the moment it is named --
    ``ruleset:<path>`` — so the operator list is not the whole answer, and
    the family is shown by its prefix.
    """
    _ensure_operators_registered()
    return sorted([f"operator:{name}" for name in OPERATORS]
                  + [f"crem:{kind}" for kind in CREM_KINDS]
                  + [f"brics:{kind}" for kind in BRICS_KINDS]
                  + [f"stereo:{kind}" for kind in STEREO_KINDS]
                  + [f"crossover:{kind}" for kind in CROSSOVER_KINDS]
                  + [f"selfies:{kind}" for kind in SELFIES_KINDS]
                  + [f"model:{kind}" for kind in MODEL_KINDS]
                  + [RULESET_PREFIX.rstrip(":") + ":<path>",
                     FRAGMENT_PREFIX.rstrip(":") + ":<path>",
                     MMP_PREFIX.rstrip(":") + ":<path>"])


def get_source(name: str, data: dict[str, str] | None = None) -> Source:
    """A source by name, or ``KeyError`` naming what exists.

    ``data`` maps a source name to the path it needs (a fragment
    database); a path that is not a file is refused here, at selection
    time, not mid-build. ``all`` is not accepted here: expanding it is the
    caller's decision and the record must name the sources it actually
    used, never a shorthand.

    ``ruleset:<path>`` resolves to a :class:`RuleSetSource` over that file;
    the bare ``ruleset`` / ``ruleset:`` resolve to the unconfigured source,
    whose ``needs_data`` names the file a caller must supply -- a mistyped
    name therefore fails at the build with a named reason, never at the
    parser with an unknown one.
    """
    _ensure_operators_registered()
    if name.startswith("operator:"):
        operator = name.split(":", 1)[1]
        if operator in OPERATORS:
            return OperatorSource(get_operator(operator))
    if name.startswith("crem:"):
        kind = name.split(":", 1)[1]
        if kind in CREM_KINDS:
            source = CReMSource(kind, (data or {}).get(name))
            # The path is checked at selection so a typo in --source-data
            # answers with exit 2 and the name, the same shape as an
            # unknown source; a missing package is NOT checked here -- it
            # is the operator's to install, and the refusal belongs to the
            # run that needs it, naming both halves.
            error = source._database_error()
            if error and source.database is not None:
                raise ValueError(error)
            return source
    if name == RULESET_PREFIX.rstrip(":") or name.startswith(RULESET_PREFIX):
        path = ruleset_path(name)
        return RuleSetSource(path) if path else RuleSetSource(None)
    if name == MMP_PREFIX.rstrip(":") or name.startswith(MMP_PREFIX):
        # Mined at selection time, like a rule file is parsed at selection
        # time: an unreadable file answers with its line before the build
        # starts, and the digest in the record is of what was mined.
        path = mmp_path(name)
        return MatchedPairSource(path) if path else MatchedPairSource(None)
    if name.startswith(MODEL_PREFIX):
        kind = name.split(":", 1)[1]
        if kind in MODEL_KINDS:
            source = ModelSource(kind, (data or {}).get(name),
                                 (data or {}).get(MODEL_WEIGHTS_KEY))
            # A command that is not an executable file is a mistake in the
            # definition: answered here, at selection time, with the path.
            if source.command is not None:
                error = source.command_error()
                if error:
                    raise ValueError(error)
            return source
    if name.startswith(STEREO_PREFIX):
        kind = name.split(":", 1)[1]
        if kind in STEREO_KINDS:
            return StereoSource(kind)
    if name.startswith(BRICS_PREFIX):
        kind = name.split(":", 1)[1]
        if kind in BRICS_KINDS:
            return BricsSource(kind)
    if name.startswith(CROSSOVER_PREFIX):
        kind = name.split(":", 1)[1]
        if kind in CROSSOVER_KINDS:
            # The data value of this family is a SMARTS, not a path: the
            # context the kept parent's exposed atom must match. An
            # unreadable one raises here, at selection, with its text.
            return CrossoverSource(kind, (data or {}).get(name))
    if name.startswith(SELFIES_PREFIX):
        kind = name.split(":", 1)[1]
        if kind in SELFIES_KINDS:
            # No data and no path to check: what this source can lack is
            # the package, and that refusal belongs to the run that needs
            # it, naming what to install.
            return SelfiesSource(kind)
    if (name == FRAGMENT_PREFIX.rstrip(":")
            or name.startswith(FRAGMENT_PREFIX)):
        path = fragment_path(name)
        return FragmentSource(path) if path else FragmentSource(None)
    raise KeyError(f"no ChemDarwin space source {name!r}; available: "
                   f"{source_names()}")


@runtime_checkable
class Strategy(Protocol):
    """Which molecules are expanded next. Never builds a molecule."""

    name: str

    def frontier(self, space: Space, round_index: int,
                 rng: random.Random | None = None) -> tuple[str, ...]:
        """The molecules to expand this round.

        ``rng`` is the run's RNG, handed to every strategy by
        :func:`build_space`. A strategy that never chooses (like
        :class:`ExhaustiveStrategy`) ignores it; one that draws MUST draw
        from it -- never from the module ``random`` state, never from a
        re-seed inside the strategy -- or the run stops being reproducible
        by seed.
        """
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

    def frontier(self, space: Space, round_index: int,
                 rng: random.Random | None = None) -> tuple[str, ...]:
        # rng unused: this strategy chooses nothing, it offers everything.
        return _shell(space, round_index)


#: How many molecules the random strategy draws per round when the caller
#: names no number. The whole point of the strategy is that a round costs
#: at most this many source calls per shell molecule, so the default is a
#: bound a person can reason about, not a hidden full enumeration.
SAMPLE_DEFAULT = 10


def _shell(space: Space, round_index: int) -> tuple[str, ...]:
    """Every molecule the given round found, in canonical order.

    Round 0 is the seeds. This is what the strategy is offered in full;
    the round row records how many of it were actually expanded.
    """
    return tuple(sorted(smiles for smiles, entry in space.entries.items()
                        if entry["round"] == round_index))


class RandomSampleStrategy:
    """Draw at most N molecules of the round's shell, from the run's RNG.

    Exhaustive enumeration is unusable when one proposal costs real time
    -- a fragment-database lookup or a model call per molecule. This is
    the same seam with the other answer: the shell is still exactly the
    molecules the previous round found, but only a random N of them are
    expanded.

    Two things make a sample honest rather than a smaller bug:

    * the draw comes from the RNG ``build_space`` passes in and is never
      re-seeded inside the strategy, so the same run seed draws the same
      molecules everywhere; drawing through the module ``random`` state
      would make the record depend on how much happened to be drawn
      before it.
    * the row per round names the shell AND the drawn count, and a build
      that ever drew fewer than its shell stops as ``"sampled"`` -- a
      sampled space is never read as a complete one.

    When N reaches the shell size there is nothing to drop, so the whole
    shell comes back in canonical order: permuting an expansion that
    samples nothing would change the record for no reason.
    """

    name = "random"

    def __init__(self, n: int = SAMPLE_DEFAULT) -> None:
        if n < 1:
            raise ValueError(f"a sample must draw at least one molecule, "
                             f"got {n}")
        self.n = int(n)

    def frontier(self, space: Space, round_index: int,
                 rng: random.Random | None = None) -> tuple[str, ...]:
        shell = _shell(space, round_index)
        if self.n >= len(shell):
            return shell
        if rng is None:
            raise ValueError(
                "the random strategy draws from the run's RNG; call it "
                "through build_space, or pass rng=random.Random(seed)")
        # No sort after the draw: the drawn order IS the expansion order,
        # and sorting it back would hide which molecule was really picked
        # first -- the origin attribution depends on it.
        return tuple(rng.sample(shell, self.n))


#: The strategy name ``--sample`` selects, spelled once so the command
#: line and this module can never drift apart on it.
RANDOM_SAMPLE_NAME = RandomSampleStrategy.name

#: The strategies this build ships, by name.
STRATEGIES: dict[str, type] = {ExhaustiveStrategy.name: ExhaustiveStrategy,
                               RandomSampleStrategy.name: RandomSampleStrategy}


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
            round_number: int, max_molecules: int,
            gate: Gate | None = None) -> None:
    """Take one proposal into the space, with its accounting.

    A molecule already in the space is not replaced: its ORIGIN stays the
    first path that reached it and the later source is added to
    ``found_by``, so "who found this" and "how was it first made" are two
    different questions with two different answers.

    Sets ``space.stopped`` when the molecule cap is reached; the caller
    stops on it, so a capped space never half-fills another round.
    """
    stats = space.per_source[source.name]
    # What the source itself left out, before anything is said about what
    # it found: a bounded source answers products AND an omission, and the
    # omission is what keeps the record from reading as a complete sweep.
    stats["omitted"] += int(getattr(outcome, "omitted", 0) or 0)
    if getattr(outcome, "bounded", False):
        stats["bounded"] = True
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
        if gate is not None:
            # The caller's constraints, over every source's products. The
            # product is NOT counted as proposed: it never became a
            # candidate the space considered, the same reading the
            # unreadable-SMILES refusal above has.
            #
            # The reference is the parent THIS product was grown from, as
            # the source named it, not the molecule whose expansion the
            # proposal belongs to. A source that recombines two parents
            # proposes products on both sides of the pair in one answer:
            # with the frontier molecule as the fixed reference, every
            # product grown from the partner was measured against a
            # molecule it does not descend from, and a protected group the
            # partner never carried could not be lost. Measured on the
            # stilbene/dicyanobenzene pair (2026-12-31): with the nitro
            # group protected, 3 of the 6 recombinations were refused from
            # one side of the pair and entered the space from the other.
            blocked = gate.refusal(contributors[0] if contributors
                                   else parents[0].smiles, canon)
            if blocked is not None:
                stats["blocked"] += 1
                _note_refusal(stats, blocked)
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
                rng: random.Random | None = None,
                gate: Gate | None = None) -> Space:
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
        gate: the constraints every product must pass, whatever source made
            it (the Gate class). None means the space holds whatever the
            sources make. A blocked product is counted per source under
            "blocked", with the pattern that refused it, so a constraint
            that removes most of a source's output is visible.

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
        if smiles and any(character.isspace() for character in smiles.strip()):
            # SMILES allows a TITLE after the molecule, so RDKit reads
            # "I could not sample anything" as iodine named "could not
            # sample anything" -- measured 2026-12-26 on a model program's
            # output. A seed is a molecule, not a molecule and a label: a
            # line with a space in it is refused rather than silently read
            # as its first token.
            raise ValueError(
                f"seed {smiles!r} carries whitespace, so RDKit would read "
                f"only its first token as the molecule and the rest as that "
                f"molecule's name; pass the SMILES alone")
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
                             "refused": 0, "blocked": 0, "over_cap": 0,
                             "omitted": 0, "bounded": False,
                             "examples": [],
                             "provenance": dict(
                                 getattr(s, "record_provenance", None) or {})}
                    for s in sources},
    )
    ordered = sorted(sources, key=lambda s: s.name)
    # Whether any round expanded less than its full shell; the stop reason
    # a complete space never carries. Named here so the flag is bound to
    # the loop even when depth is spent before any round samples.
    sampled = False
    if len(space.entries) >= max_molecules:
        # The seeds already fill the cap: no round can add a molecule, and
        # the reason the space stops is the cap, not the depth it reached.
        space.stopped = "max_molecules"

    for round_index in range(depth):
        if space.stopped:
            break
        shell = _shell(space, round_index)
        frontier = strategy.frontier(space, round_index, rng)
        if not frontier:
            # A build that ever drew fewer than its shell is incomplete,
            # whatever ends it: reporting "no_new_molecules" for a sampled
            # build would claim the space ran dry where a draw of one
            # molecule simply never offered the rest of the shell.
            space.stopped = "sampled" if sampled else "no_new_molecules"
            break
        # shell: everything the round could expand. drawn: what the
        # strategy chose to expand -- the whole shell under the exhaustive
        # strategy, a draw of it under a sampling one. A strategy that
        # hands back fewer than the shell is sampling, whatever its name,
        # and the build remembers that for the stop reason. Drawing fewer
        # does NOT end the build -- a sampled space still grows by whole
        # sampled shells until the depth is reached -- but it ends the
        # claim of completeness.
        if len(frontier) < len(shell):
            sampled = True
        # expanded: what was actually processed, which is smaller once the
        # cap stops the round mid-draw -- counting the draw as expanded
        # reported work that never happened.
        row = {"round": round_index + 1, "shell": len(shell),
               "drawn": len(frontier),
               "expanded": 0, "proposed": 0, "new": 0, "refused": 0,
               "over_cap": 0}
        for parent_smiles in frontier:
            row["expanded"] += 1
            for source in ordered:
                for parents in _parent_sets(source, parent_smiles,
                                            space.seeds):
                    _absorb(space, row, source, parents,
                            source.propose(parents, rng),
                            round_index + 1, max_molecules, gate)
                    if space.stopped:
                        break
                if space.stopped:
                    break
            if space.stopped:
                break
        space.rounds.append(row)
        if space.stopped:
            break
    if any(stats.get("omitted") or stats.get("bounded")
           for stats in space.per_source.values()):
        # A SOURCE that left combinations out makes the build incomplete
        # exactly as a sampling strategy does: the shells were whole, the
        # proposals inside them were not.
        sampled = True
    if not space.stopped:
        # "sampled" outranks "depth_reached": a space that drew fewer
        # molecules than its shells held stopped incomplete even though
        # every requested round ran. A cap stop already named itself and
        # keeps the louder reason.
        space.stopped = "sampled" if sampled else "depth_reached"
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
        provenance = stats.get("provenance") or {}
        sources.append({
            "name": name,
            "proposed": stats["proposed"],
            "new": stats["new"],
            "rediscovered": stats["rediscovered"],
            "unique": stats.get("unique", 0),
            "refused": stats["refused"],
            "blocked": stats.get("blocked", 0),
            "example_refusals": list(stats["examples"]),
            **({"file": None, "sha256": None}
               if not provenance else provenance),
            # (provenance, when a source has one, carries the file it read
            # and the sha256 of the bytes it actually loaded -- and for a
            # rule-set source with constraint files, those too. A source
            # that read no file carries nulls: the key is always there, so
            # a reader never mistakes an omitted key for an unmodified
            # file.)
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
