"""The four comparison arms: archive-driven, matched ablation, random, graph GA.

A comparison with one arm is a presentation.  This module builds the four
arms the ChemDarwin claim needs, behind the seam that already exists
(:mod:`delfin.agent.chemdarwin.benchmark`: :class:`~.benchmark.Problem`,
:class:`~.benchmark.Strategy`, ``run_arm``, one shared meter).  The claim
under test is "the quality-diversity archive helped the search" -- so the
apparatus is built so that the claim CAN come out false:

1. ``archive_driven``      parents drawn from the quality-diversity archive.
2. ``archive_ablation``    the SAME operators, the SAME initialisation and
                           the same pool scale, with archive-based parent
                           selection and survival replaced by a fixed,
                           global, objective-ranked population.  This is the
                           arm that decides the claim: if arm 1 cannot beat
                           its own matched ablation, "the archive helped" is
                           unsupported however good the coverage picture
                           looks.
3. ``random_neighbourhood`` the same domain and validity filters with a
                           frozen sampling distribution: what a
                           enumerate-and-score campaign gets for free.
4. ``graph_ga``            an independent competitive baseline ported from
                           ``jensengroup/GB_GA`` (MIT; see
                           ``docs/design/chemdarwin-licence-audit.md``).
                           Attribution is in the strategy's own docstring
                           and in ``THIRD_PARTY_NOTICES.md``.

RULES THAT MAKE THIS A COMPARISON AND NOT A DEMONSTRATION
---------------------------------------------------------
* EVERY arm builds an identical :class:`QDArchive` from its own ``observe``
  calls -- the reporting archive -- and the report shows its coverage for
  all four arms.  Only arm 1 *uses* its archive to guide the search
  (parent selection reads it).  Without this rule arm 1 would be the only
  arm that can report coverage at all, and coverage would then measure the
  reporting code instead of the search.
* Arms are INTERLEAVED, seed-major round-robin (``s0:a1, s0:a2, s0:a3,
  s0:a4, s1:a1, ...``), not run one arm to completion after the other, so a
  shared host's availability over time does not become one arm's advantage.
  The order actually run is recorded in the report.
* Paired seeds: one declared seed list for every arm, and the report shows
  the PAIRED per-seed differences of every arm against the ablation, next
  to the means.  A means-only report is where an arm that won one seed and
  lost eleven hides.
* A failed launch consumes budget (``EvaluationFailed`` in the benchmark
  seam); a cache hit is charged the same LOGICAL evaluation in every arm
  (the meter's rule); physical measurements are counted by the domain and
  reported per record, separately from the logical budget.
* Equal spend is proven from the meter: every record must show
  ``budget == declared budget`` and ``over_budget_calls == 0``, the same
  assertion the existing bench records make, re-checked here over four arms.

THE DOMAIN: ONE CHEMICAL DOMAIN, ARBITRARY AND STATED
-----------------------------------------------------
Candidates are SMILES strings; the fitness is the product of two RDKit
descriptors (:data:`fitness` -- QED, in (0, 1), times a triangular peak at
10 heavy atoms).  A product with more than ``max_atoms`` heavy atoms is a
:func:`~.benchmark.EvaluationFailed`: the validity filter every arm shares,
and every arm can exhaust its budget against it (a proposed molecule that
is always invalid spends its whole budget on failures and reports a low
best-of-run -- the rule that a failed launch consumes budget, exercised).
This domain is chosen for the APPARATUS, not as science: it is cheap,
deterministic, runs with no binary, and its two behaviour coordinates
(atom count and QED) separate the archive's niches well enough to show the
archive and its ablation behaving differently.  A later campaign moves the
same four arms behind the xTB oracle seam; nothing here changes for it.
"""

from __future__ import annotations

import random
from typing import Any, Optional, Sequence

from .benchmark import EvaluationFailed, run_arm

#: QED and heavy-atom count per SMILES, shared by fitness() and
#: behaviour(). Bounded, so a long campaign cannot grow it without end.
_QED_MEMO_LIMIT = 50000


class _DescriptorLedger:
    """The descriptor memo and its computation counter for ONE domain run.

    ``fitness`` and ``behaviour`` are module-level functions (the arms call
    them directly), so the ledger they write to is module-level too -- but
    it is an OBJECT, and the domain that installed it keeps its own
    reference. A later domain installs a fresh ledger without changing what
    the earlier one reports: a shared counter made an arm's reported work
    change when the next arm was built.
    """

    __slots__ = ("memo", "computed")

    def __init__(self) -> None:
        self.memo: dict[str, tuple[float, int]] = {}
        self.computed = 0


#: The ledger the descriptor functions use: the one most recently
#: installed by a domain (one domain per (arm, seed) run).
_LEDGER = _DescriptorLedger()


def reset_descriptor_memo() -> "_DescriptorLedger":
    """Install a fresh descriptor ledger and return it.

    A domain is built per (arm, seed) so that run order cannot shift cache
    hits between arms -- but the memo sat module-wide, so the SECOND arm
    to see a molecule got its descriptors free while still counting a
    physical evaluation for them. Every fresh domain starts from an empty
    memo, which is what made that promise true again.
    """
    global _LEDGER
    _LEDGER = _DescriptorLedger()
    return _LEDGER

__all__ = [
    "ARCHIVE_ABLATION",
    "ARCHIVE_DRIVEN",
    "DOMAIN_NAME",
    "GRAPH_GA",
    "MoleculeDomain",
    "QDArchive",
    "RANDOM_NEIGHBOURHOOD",
    "SeedList",
    "four_arm_strategies",
    "format_arms_report",
    "paired_differences",
    "run_arms",
]
#: The declared seed list.  ONE list, the same for every arm (wave rule:
#: paired seeds).  A caller may pass a shorter prefix of it to
#: :func:`run_arms`, never a per-arm list.
SeedList: tuple[int, ...] = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)

#: The arms, in reporting order; arm 2 is the reference for the paired
#: differences because it is the one that decides the claim.
ARCHIVE_DRIVEN = "archive_driven"
ARCHIVE_ABLATION = "archive_ablation"
RANDOM_NEIGHBOURHOOD = "random_neighbourhood"
GRAPH_GA = "graph_ga"
ARM_ORDER: tuple[str, ...] = (
    ARCHIVE_DRIVEN, ARCHIVE_ABLATION, RANDOM_NEIGHBOURHOOD, GRAPH_GA,
)

DOMAIN_NAME = "chemdomain qed*logp10"

#: The seed molecules: three SMILES with increasing size, in this fixed
#: order.  Every arm with ``same_initialisation=True`` starts from these,
#: so initialisation is not one arm's hidden advantage.
DEFAULT_SEED_SMILES: tuple[str, ...] = ("CCO", "c1ccccc1O", "c1ccccc1-c2ccccc2")

#: Niches are (heavy-atom-bin, QED-bin); the bins are this fixed grid.
#: Atom bins: 1-4, 5-8, 9-12, 13-16 (17+ is beyond the validity filter).
#: QED bins: four equal quarters of (0, 1).  Stated, because coverage
#: means nothing until the grid it counts cells of is named.
ATOM_EDGES: tuple[int, ...] = (5, 9, 13, 17)
QED_EDGES: tuple[float, ...] = (0.25, 0.5, 0.75)
N_ATOM_BINS = len(ATOM_EDGES)          # 4
N_QED_BINS = len(QED_EDGES) + 1        # 4
N_CELLS = N_ATOM_BINS * N_QED_BINS     # 16


# ---------------------------------------------------------------------------
# the domain: fitness, behaviour, validity, one problem class for all arms
# ---------------------------------------------------------------------------

def _mol(smiles: str):
    """Parse a SMILES or None, with RDKit's parser noise blocked per call.

    Reuses :func:`delfin.chemdarwin.molecule.mol_from_smiles`, the one
    place the foundation scopes ``rdBase.BlockLogs()`` to the call (the
    arms propose many invalid molecules on purpose, and none of it is
    worth a line of stderr -- but a process-wide DisableLog is forbidden
    there for a reason this honours).
    """
    from delfin.chemdarwin.molecule import mol_from_smiles
    return mol_from_smiles(smiles)


def _qed_and_atoms(smiles: str, ledger=None) -> tuple[float, int]:
    """The molecule's QED and heavy-atom count, computed once per SMILES.

    fitness() and behaviour() both need the same two numbers, and both
    computed them again: measured at budget 3 (seed 1), the archive arm
    computed RDKit's QED eleven times for three evaluations, because the
    validity filter, the fitness and two archive insertions each recomputed
    it. The memo is sound because both are pure functions of the SMILES.
    """
    from rdkit.Chem import QED
    # The caller may name the ledger to charge -- a domain charges its
    # own, so two domains measuring in turn cannot take each other's
    # work. Without one the module-level ledger is used: that is the
    # path the operators and the archive take when they call fitness()
    # or behaviour() directly, and it belongs to the domain that
    # measured last.
    ledger = _LEDGER if ledger is None else ledger
    known = ledger.memo.get(smiles)
    if known is not None:
        return known
    mol = _mol(smiles)
    if mol is None:
        raise EvaluationFailed(f"{smiles!r} is not a molecule")
    answer = (float(QED.qed(mol)), mol.GetNumHeavyAtoms())
    ledger.computed += 1
    if len(ledger.memo) < _QED_MEMO_LIMIT:
        ledger.memo[smiles] = answer
    return answer

def fitness(smiles: str, *, ledger=None) -> float:
    """QED x a triangular peak at 10 heavy atoms; higher is better.

    A PRODUCT of the two descriptors, so a molecule scores well only when
    it is drug-like AND near the target size -- and its two factors are
    then exactly its behaviour coordinates (below).  No arm can score well
    by optimising one coordinate alone, which is what makes the archive's
    niches cost something to fill.
    """
    q, n = _qed_and_atoms(smiles, ledger)
    size_score = max(0.0, 1.0 - abs(n - 10) / 10.0)
    return q * size_score


def behaviour(smiles: str, *, ledger=None) -> tuple[int, int]:
    """The behaviour cell: (heavy-atom bin, QED bin) of *smiles*.

    The archive's niche is this cell -- stated, because "coverage" without
    a named behaviour space is a number about nothing.  Raises
    EvaluationFailed for a non-molecule, like :func:`fitness`.
    """
    q, n = _qed_and_atoms(smiles, ledger)
    ai = next((i for i, e in enumerate(ATOM_EDGES) if n < e), N_ATOM_BINS - 1)
    qi = next((i for i, e in enumerate(QED_EDGES) if q < e), len(QED_EDGES))
    return (ai, qi)


class MoleculeDomain:
    """The :class:`~.benchmark.Problem` every arm is run on: one class, not four.

    ``evaluate`` returns the fitness of a valid molecule and raises
    :class:`~.benchmark.EvaluationFailed` when the molecule does not parse
    or is larger than ``max_atoms`` heavy atoms -- the shared validity
    filter.  The meter charges the call BEFORE the problem sees it, so a
    refused candidate consumes budget exactly like a scored one; the driver
    counts those in ``n_failed_evaluations``.

    Physical versus logical: every ``evaluate`` call is one LOGICAL
    evaluation, cache hit included (the meter's rule, identical for every
    arm).  The number of PHYSICAL descriptor computations is counted here
    and exposed as ``physical_evaluations``, which the seam's record
    builder reads; a fresh domain per (arm, seed) keeps run order from
    shifting cache hits between arms.

    ``same_initialisation=True`` (the default, and what the four arms use)
    starts every arm at the same seed SMILES.  ``False`` draws the start
    from the RNG, which exists only so a test can prove the flag is read.
    """

    name = DOMAIN_NAME

    def __init__(self, *, max_atoms: int = 16,
                 seed_smiles: Sequence[str] = DEFAULT_SEED_SMILES,
                 same_initialisation: bool = True) -> None:
        self.max_atoms = int(max_atoms)
        self.seed_smiles = tuple(seed_smiles)
        self.same_initialisation = bool(same_initialisation)
        self.physical_evaluations = 0
        self._cache: dict[str, Optional[float]] = {}
        # One domain per (arm, seed) run, so the descriptor memo starts
        # empty here: otherwise the arm that runs second reads the first
        # arm's descriptors out of the memo and reports physical work it
        # never performed.
        self._ledger = reset_descriptor_memo()

    def initial(self, rng: random.Random) -> str:
        if self.same_initialisation:
            return self.seed_smiles[0]
        return rng.choice(self.seed_smiles)

    def evaluate(self, candidate: str) -> float:
        known = self._cached_measure(candidate)
        if known is None:
            raise EvaluationFailed(
                f"{candidate!r} is invalid: not a molecule or more than "
                f"{self.max_atoms} heavy atoms")
        return known

    def _measure(self, smiles: str) -> Optional[float]:
        """The one place the chemistry happens: number, or None for invalid.

        An unparseable SMILES and an overgrown molecule are the SAME answer
        here (the filter's rule, shared by every arm); which one it was is
        in the reason text, not a different outcome.
        """
        mol = _mol(smiles)
        if mol is None:
            return None
        if mol.GetNumHeavyAtoms() > self.max_atoms:
            return None
        return fitness(smiles, ledger=self._ledger)

    def _activate(self) -> None:
        """Make THIS domain the one the descriptor functions write to.

        fitness() and behaviour() are module-level -- the operators and
        the archive call them directly -- so the ledger they write to is
        module-level too, and it was whichever domain was built LAST.
        Measured with two domains alive: a = MoleculeDomain(), b =
        MoleculeDomain(), a.evaluate("CCO") reported one physical
        evaluation and zero descriptor computations for a, and zero
        physical evaluations and one descriptor computation for the
        untouched b. Every measurement this domain performs installs its
        own ledger first, so the two numbers describe the same run.
        """
        global _LEDGER
        _LEDGER = self._ledger

    def _cached_measure(self, smiles: str) -> Optional[float]:
        """The cache and the physical counter, for EVERY caller.

        valid() asked _measure directly, so a validity check computed the
        full fitness outside the cache and outside physical_evaluations.
        Measured at budget 3 (seed 1): the archive arm reported three
        physical evaluations while computing the descriptor eleven times,
        so the number meant to compare the arms' real work left out the
        work that differs most between them.
        """
        # Before the cache, not after: a cache HIT measures nothing, but
        # the archive's own behaviour() call follows it and would be
        # charged to whichever domain measured last.
        self._activate()
        if smiles in self._cache:
            return self._cache[smiles]
        self.physical_evaluations += 1
        value = self._measure(smiles)
        self._cache[smiles] = value
        return value

    @property
    def descriptor_computations(self) -> int:
        """How many times the descriptors were really computed in this run.

        physical_evaluations counts the molecules this domain measured
        for the first time; this counts the QED computations charged to
        it. NEITHER bounds the other: a SMILES that does not parse is a
        measurement that computes nothing, while the archive's own
        behaviour() call computes without a measurement of its own (and
        past the memo cap a molecule is computed again on every call).
        The two together say what "real work" means without either
        standing in for the other, and the arms report prints both.
        """
        return self._ledger.computed

    def valid(self, smiles: str) -> bool:
        """Whether *smiles* passes the shared validity filter.

        Used by the operators' proposals; kept on the domain so "the same
        validity filters" names ONE definition, not four copies. It goes
        through the same cache and the same counter as a scored
        evaluation: the chemistry a validity check computes is real work.
        """
        return self._cached_measure(smiles) is not None


# ---------------------------------------------------------------------------
# the reporting archive: every arm builds one; only arm 1 searches from one
# ---------------------------------------------------------------------------

class QDArchive:
    """A quality-diversity archive: one elite per behaviour cell, best fitness.

    ``add(smiles, fitness)`` keeps the better of the incumbent and the
    newcomer (ties keep the incumbent: the first arrival is not evicted by
    an identical later draw).  ``sample_parent`` draws uniformly over the
    OCCUPIED cells -- that is the archive-driven parent rule, and it is the
    only place an archive feeds a search.  ``coverage`` is occupied cells
    over :data:`N_CELLS`, which every arm reports through the
    reporting-archive half of :class:`ReportingArm`.

    A cell elite keeps the SMILES and its fitness; the whole archive is
    in-memory for the duration of one arm (one arm is one process of the
    driver loop, so there is no state file to create, clear or retry --
    a crash simply means the arm is re-run from its seed, which reproduces
    the row, see the seam's determinism note).
    """

    def __init__(self) -> None:
        #: cell -> (smiles, fitness)
        self.elites: dict[tuple[int, int], tuple[str, float]] = {}

    def cell_of(self, smiles: str) -> tuple[int, int]:
        return behaviour(smiles)

    def add(self, smiles: str, value: float,
            cell: Optional[tuple[int, int]] = None) -> bool:
        """Admit a candidate; True when it holds or takes the cell's elite.

        ``cell`` may be passed by a caller that already computed the
        behaviour (the arms do, from the same descriptor pass); computing
        it twice would be bookkeeping paying the chemistry twice.
        """
        key = self.cell_of(smiles) if cell is None else cell
        incumbent = self.elites.get(key)
        if incumbent is None or value > incumbent[1]:
            self.elites[key] = (smiles, float(value))
            return True
        return False

    @property
    def coverage(self) -> float:
        """Occupied cells / total cells, over the grid named at the top."""
        return len(self.elites) / N_CELLS

    def cells_filled(self) -> int:
        return len(self.elites)

    def best_fitness(self) -> Optional[float]:
        if not self.elites:
            return None
        return max(value for _, value in self.elites.values())

    def sample_parent(self, rng: random.Random) -> str:
        """Uniform over occupied cells -- the archive-driven parent rule.

        Empty archive: RuntimeError, not a silent fallback.  The driver
        calls ``begin_arm`` before the first ``observe`` of an arm, and a
        parent asked for before ANY measurement means the apparatus lost
        its start; failing loudly is what keeps that from reading as an
        arm that searched badly.
        """
        if not self.elites:
            raise RuntimeError(
                "sample_parent on an empty archive: the arm asked for a "
                "parent before its first measurement")
        cell = rng.choice(sorted(self.elites))
        return self.elites[cell][0]


# ---------------------------------------------------------------------------
# operators shared by arms 1, 2 and 4 (and 3's proposal shape): the SAME
# genetic operators, so the ablation differs ONLY in selection and survival
# ---------------------------------------------------------------------------

# The two shipped operators are instantiated lazily: building a reaction
# SMARTS is cheap but not free, and importing delfin.chemdarwin pulls RDKit
# at module scope there -- this module already imports RDKit only inside
# functions, so a `delfin-agent --help` never pays for it.
_OPS: dict[str, Any] = {}


def _shipped_operator(which: str):
    key = which
    if key not in _OPS:
        import delfin.chemdarwin.operators  # noqa: F401  registers the pair
        from delfin.chemdarwin.registry import get_operator
        _OPS[key] = get_operator(key)
    return _OPS[key]


SHIP_MUTATION = "mutation:oh_to_nh2"
SHIP_CROSSOVER = "crossover:biaryl"


class GraphEdit:
    """One graph edit from the GB_GA operator family, drawn with RNG only.

    Ported from ``jensengroup/GB_GA`` (Jan H. Jensen, 2018; MIT licence --
    full attribution in :class:`GraphGaStrategy`'s docstring).  Upstream
    draws with ``numpy.random.choice`` and module-level ``random``; this
    port draws everything from the caller's ``rng``, which is what makes
    the arm reproducible from its seed (the seam's determinism rule).

    The families upstream picked with probabilities: append, insert,
    change bond order, delete, change atom, ring bond ops, cyclisation --
    the same families and the same weights as upstream's mutate.py table,
    recomposed here (no upstream line is copied; the SMARTS strings are
    reaction definitions, and their set is cited).  A draw whose template
    needs an atom type the molecule lacks degrades to append.
    """

    ELEMENTS = ("C", "N", "O", "F", "S", "Cl", "Br")

    def propose(self, smiles: str, rng: random.Random,
                domain: MoleculeDomain) -> Optional[str]:
        from rdkit import Chem, rdBase
        from rdkit.Chem import AllChem
        mol = _mol(smiles)
        if mol is None:
            return None
        families = (self._append, self._insert, self._bond_order,
                    self._delete, self._change_atom, self._cyclise)
        weights = (0.25, 0.20, 0.15, 0.15, 0.10, 0.15)
        for _ in range(12):
            family = rng.choices(families, weights=weights, k=1)[0]
            smarts = family(mol, rng)
            if not smarts:
                continue
            try:
                rxn = AllChem.ReactionFromSmarts(smarts)
                rxn.Initialize()
                with rdBase.BlockLogs():
                    products = rxn.RunReactants((mol,))
            except Exception:               # noqa: BLE001 - RDKit refuses a bad template
                continue
            for product_tuple in products:
                for product in product_tuple:
                    try:
                        with rdBase.BlockLogs():
                            Chem.SanitizeMol(product)
                            child = Chem.MolToSmiles(product)
                    except Exception:       # noqa: BLE001 - unsanitisable product
                        continue
                    if child and child != smiles and domain.valid(child):
                        return child
        return None

    # -- the families, as upstream's mutate.py defines them (probabilities
    #    of WHICH bond/atom are replaced left uniform, as upstream's
    #    random.choice over substructure matches does) ---------------------
    def _append(self, mol, rng):
        element = rng.choice(self.ELEMENTS)
        return f"[*;!H0:1]>>[*:1]-{element}"

    def _insert(self, mol, rng):
        element = rng.choice(self.ELEMENTS[:4])
        return f"[*:1]~[*:2]>>[*:1]{element}[*:2]"

    def _bond_order(self, mol, rng):
        return rng.choice([
            "[*:1]!-[*:2]>>[*:1]-[*:2]",
            "[*;!H0:1]-[*;!H0:2]>>[*:1]=[*:2]",
            "[*:1]#[*:2]>>[*:1]=[*:2]",
        ])

    def _delete(self, mol, rng):
        return rng.choice([
            "[*:1]~[D1]>>[*:1]",
            "[*:1]~[D2]~[*:2]>>[*:1]-[*:2]",
        ])

    def _change_atom(self, mol, rng):
        present = [e for e in ("C", "N", "O", "F", "S", "Cl", "Br")
                   if mol.HasSubstructMatch(_mol_smarts(e))]
        if len(present) < 2:
            return ""
        src, dst = rng.sample(present, 2)
        return f"[{src}:1]>>[{dst}:1]"

    def _cyclise(self, mol, rng):
        return rng.choice([
            "[*;!r;!H0:1]~[*;!r:2]~[*;!r;!H0:3]>>[*:1]1~[*:2]~[*:3]1",
            "[*;!r;!H0:1]~[*!r:2]~[*!r:3]~[*;!r;!H0:4]>>"
            "[*:1]1~[*:2]~[*:3]~[*:4]1",
        ])


def _mol_smarts(element: str):
    from rdkit import Chem
    return Chem.MolFromSmarts(f"[{element}]")


def _crossover_graph(a_smiles: str, b_smiles: str, rng: random.Random,
                     domain: MoleculeDomain) -> Optional[str]:
    """Fragment both parents at one non-ring bond and stitch a pair.

    Ported from GB_GA ``crossover.py`` (same MIT attribution as
    :class:`GraphEdit`): upstream cuts ``[*]-;!@[*]`` in each parent,
    joins fragments with ``[*:1]-[1*].[1*]-[*:2]>>[*:1]-[*:2]`` and keeps
    a sanitisable product.  This port adds DELFIN's canonicalisation and
    the shared validity filter (upstream filters with its own mol_OK), and
    draws from the caller's rng.
    """
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    for parent_smiles in (a_smiles, b_smiles):
        if _mol(parent_smiles) is None:
            return None
    fragments_a = _cut(a_smiles, rng)
    fragments_b = _cut(b_smiles, rng)
    if not fragments_a or not fragments_b:
        return None
    rxn = AllChem.ReactionFromSmarts("[*:1]-[1*].[1*]-[*:2]>>[*:1]-[*:2]")
    rxn.Initialize()
    fa = rng.choice(fragments_a)
    fb = rng.choice(fragments_b)
    try:
        with rdBase.BlockLogs():
            products = rxn.RunReactants((fa, fb))
    except Exception:                       # noqa: BLE001 - RDKit refuses the pair
        return None
    children = []
    for product_tuple in products:
        for product in product_tuple:
            try:
                with rdBase.BlockLogs():
                    Chem.SanitizeMol(product)
                    child = Chem.MolToSmiles(product)
            except Exception:               # noqa: BLE001 - unsanitisable product
                continue
            if (child and child not in (a_smiles, b_smiles)
                    and domain.valid(child)):
                children.append(child)
    if not children:
        return None
    return rng.choice(children)


def _cut(smiles: str, rng: random.Random):
    """Fragment at one randomly chosen acyclic single bond, dummy-capped."""
    from rdkit import Chem
    mol = _mol(smiles)
    if mol is None:
        return None
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[*]-;!@[*]"))
    if not matches:
        return None
    pair = rng.choice(matches)
    bond = mol.GetBondBetweenAtoms(pair[0], pair[1])
    if bond is None:
        return None
    try:
        cut_mol = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=True,
                                       dummyLabels=[(1, 1)])
        frags = Chem.GetMolFrags(cut_mol, asMols=True)
    except Exception:                       # noqa: BLE001 - RDKit refuses the cut
        return None
    return list(frags) if frags else None


def _propose_child(population: Sequence[str], rng: random.Random,
                   domain: MoleculeDomain, *, crossover_rate: float,
                   operators: Sequence[str]) -> Optional[str]:
    """One child from the pool, drawn from the arm's declared operator families.

    ``operators`` names the families the arm was BUILT with -- "shipped"
    (DELFIN's registered pair), "graph" (the GB_GA edits), or both, which
    is what arms 1, 2 and 4 use so the ablation holds the operator set
    fixed.  A family that yields nothing lets the other try; a pool with
    one member degenerates honestly to the mutation path, the same in both
    archive arms, so the ablation stays matched.  None when nothing valid
    came out -- an honest failure the caller counts, never a disguised
    zero score.
    """
    from delfin.chemdarwin.types import Candidate
    parents = list(population)

    def from_shipped() -> Optional[str]:
        mutator = _shipped_operator(SHIP_MUTATION)
        crosser = _shipped_operator(SHIP_CROSSOVER)
        if len(parents) >= 2 and rng.random() < crossover_rate:
            a, b = rng.sample(parents, 2)
            outcome = crosser.apply((Candidate(a), Candidate(b)), rng)
            if outcome.candidates:
                child = rng.choice(outcome.candidates).smiles
                if domain.valid(child):
                    return child
        a = rng.choice(parents)
        outcome = mutator.apply((Candidate(a),), rng)
        if outcome.candidates:
            child = rng.choice(outcome.candidates).smiles
            if domain.valid(child):
                return child
        return None

    def from_graph() -> Optional[str]:
        if len(parents) >= 2 and rng.random() < crossover_rate:
            a, b = rng.sample(parents, 2)
            child = _crossover_graph(a, b, rng, domain)
            if child:
                return child
        return GraphEdit().propose(rng.choice(parents), rng, domain)

    builders = {"shipped": from_shipped, "graph": from_graph}
    chosen = [builders[name] for name in operators]
    rng.shuffle(chosen)
    for build in chosen:
        child = build()
        if child:
            return child
    return None


# ---------------------------------------------------------------------------
# the four strategies (the Strategy contract: begin_arm / observe / mutate)
# ---------------------------------------------------------------------------

class _PoolStrategy:
    """Shared skeleton: a reporting archive every arm builds, per-arm state.

    The reporting half is identical for every arm, by construction and not
    by convention: ``observe`` puts every measurement the driver paid for
    into ``self.reporting``, and ``mutate`` NEVER reads it -- an arm that
    searches from an archive says so by reading ``self.search_archive``,
    which only :class:`ArchiveDrivenStrategy` ever populates and reads.
    """

    def __init__(self, domain: MoleculeDomain, *, pool: int) -> None:
        self.domain = domain
        self.pool = int(pool)
        #: What this arm measured, in the cells it landed in: the reporting
        #: archive.  Read by the REPORT, never by the search.
        self.reporting = QDArchive()
        self._values: dict[str, float] = {}

    def begin_arm(self) -> None:
        """Per-arm state: nothing carries between seeds (seam rule).

        Prior art: ``benchmark.GaStrategy.begin_arm`` is the benchmark
        seam's own protocol hook -- two implementers of one interface,
        with different bodies (this one resets the reporting archive and
        the measured pool; the benchmark's resets its flat-vector pool).
        The seam contract, not a duplicate: both implement
        ``begin_arm`` so the runner can drive any strategy identically.
        """
        self.reporting = QDArchive()
        self._values = {}

    def observe(self, candidate: str, fitness_value: float) -> None:
        self._values[candidate] = float(fitness_value)
        self.reporting.add(candidate, float(fitness_value))

    def _measured_pool(self, cap: int) -> list[str]:
        """The measured candidates, best fitness first, capped (ties by SMILES
        so the order is a function of the data, not of insertion order)."""
        return [s for s, _ in sorted(
            self._values.items(), key=lambda kv: (-kv[1], kv[0]))[:cap]]


class ArchiveDrivenStrategy(_PoolStrategy):
    """Arm 1: parents drawn from the quality-diversity archive.

    Selection: ``sample_parent`` -- uniform over occupied cells, so an
    empty niche pulls exploration toward itself.  Survival: the archive's
    own rule (a candidate survives when it holds or takes its cell), which
    is deliberately NOT the global best-``pool``.  The reporting archive
    and the search archive are the SAME object here -- arm 1's search is a
    function of its measurements by definition -- and that is exactly why
    the ablation arm, not this one, carries the "identical reporting"
    burden in the proof.
    """

    name = ARCHIVE_DRIVEN

    def __init__(self, domain: MoleculeDomain, *, pool: int = 16,
                 crossover_rate: float = 0.6,
                 operators: Sequence[str] = ("shipped", "graph")) -> None:
        super().__init__(domain, pool=pool)
        self.crossover_rate = float(crossover_rate)
        self.operators = tuple(operators)
        #: The archive the SEARCH reads. Arm 1's, filled by its own
        #: observations; distinct attribute from ``reporting`` so a test
        #: can tell "reports from it" and "searches from it" apart.
        self.search_archive = QDArchive()

    def begin_arm(self) -> None:
        super().begin_arm()
        self.search_archive = QDArchive()

    def observe(self, candidate: str, fitness_value: float) -> None:
        super().observe(candidate, fitness_value)
        cell = self.reporting.cell_of(candidate)
        self.search_archive.add(candidate, fitness_value, cell=cell)

    def mutate(self, parent: str, *, rng: random.Random,
               problem: Any) -> str:
        # The parent comes from the ARCHIVE, not from the driver's current
        # best: uniform over occupied cells.  If the archive is empty the
        # apparatus has lost its start -- RuntimeError, see sample_parent.
        chosen = self.search_archive.sample_parent(rng)
        partners = [chosen] + [
            elite[0] for elite in self.search_archive.elites.values()
            if elite[0] != chosen][:self.pool - 1]
        child = _propose_child(partners, rng, self.domain,
                               crossover_rate=self.crossover_rate,
                               operators=self.operators)
        if child is None:
            raise EvaluationFailed("no valid child from the archive parents")
        return child


class ArchiveAblationStrategy(_PoolStrategy):
    """Arm 2: the matched ablation -- archive selection/survival removed.

    Everything arm 1 has EXCEPT how parents are chosen and who survives:
    same domain, same operators, same initialisation, same pool scale.
    Selection is a fixed global population kept objective-ranked (the top
    ``pool`` measurements by fitness, ties by SMILES -- a deterministic
    total order), and survival is exactly that population's rule: better
    global fitness stays, the rest is discarded, no niche anywhere.  The
    reporting archive is still built -- and NEVER READ: ``mutate`` below
    has no path to ``self.reporting``.  That one-way property is what
    makes this the ablation and not a third archive arm; a mutation that
    let it read its archive must die in the paired-difference test.
    """

    name = ARCHIVE_ABLATION

    def __init__(self, domain: MoleculeDomain, *, pool: int = 16,
                 crossover_rate: float = 0.6,
                 operators: Sequence[str] = ("shipped", "graph")) -> None:
        super().__init__(domain, pool=pool)
        self.crossover_rate = float(crossover_rate)
        self.operators = tuple(operators)

    def mutate(self, parent: str, *, rng: random.Random,
               problem: Any) -> str:
        # Global, objective-ranked: the best ``pool`` measurements, full
        # stop.  The driver's elitist ``parent`` (the arm's best) is
        # always among them, so it anchors the pool as it does in arm 1 --
        # the difference is that NOTHING below the global cut survives
        # here, while arm 1 keeps a first arrival in an empty niche even
        # against much better scores elsewhere.
        partners = self._measured_pool(self.pool) or [parent]
        child = _propose_child(partners, rng, self.domain,
                               crossover_rate=self.crossover_rate,
                               operators=self.operators)
        if child is None:
            raise EvaluationFailed("no valid child from the global population")
        return child


class RandomNeighbourhoodStrategy:
    """Arm 3: frozen sampling distribution, no search at all.

    The same domain and validity filters; a candidate is drawn by making
    ONE graph edit (the GB_GA family, the same neighbourhood the GA arms
    mutate in) to a uniformly random member of a fixed-size random pool of
    previously seen candidates -- and the pool, the edit choice and the
    fallback are all frozen: seeded RNG only, no selection, no elitism, no
    memory of what scored well.  This is what enumerate-and-score costs:
    the budget buys samples, not search.  The reporting archive is built
    from observe, exactly like every other arm.

    Prior art: ``benchmark.RandomMutationStrategy`` is the benchmark's
    hill-climb control (one bit of the current best, then measure); this
    arm has no current best and no selection at all -- a frozen
    distribution over a fixed pool.  Different mechanism, different
    question, not a duplicate and not a candidate for reuse here.
    """

    name = RANDOM_NEIGHBOURHOOD

    def __init__(self, domain: MoleculeDomain, *, pool: int = 16) -> None:
        self.domain = domain
        self.pool = int(pool)
        self.reporting = QDArchive()
        self._seen: list[str] = []
        self._frozen = False

    def begin_arm(self) -> None:
        self.reporting = QDArchive()
        self._seen = []
        self._frozen = False

    def observe(self, candidate: str, fitness_value: float) -> None:
        """Report the candidate; grow the prior only before it is used.

        The sampling population is the molecules this arm was given
        BEFORE it started sampling, at most ``pool`` of them. Measured
        before this: observe() appended every candidate the arm ever saw,
        including its own discoveries, so the "frozen" control drifted
        with the search it was supposed to be compared against, and
        ``pool`` had no reader at all.
        """
        self.reporting.add(candidate, float(fitness_value))
        if self._frozen or len(self._seen) >= self.pool:
            return
        if candidate not in self._seen:
            self._seen.append(candidate)

    def mutate(self, parent: str, *, rng: random.Random,
               problem: Any) -> str:
        # Uniform over everything seen (a frozen uniform prior over the
        # visited set -- NOT over the best or the niches), one edit, and
        # if even that fails, resample from the prior unchanged.  The
        # distribution never adapts: that is the frozen part.
        # From the first draw on, the prior is fixed: a discovery made
        # after sampling began does not enter the distribution.
        self._frozen = True
        base = rng.choice(self._seen) if self._seen else parent
        child = GraphEdit().propose(base, rng, self.domain)
        if child is None:
            raise EvaluationFailed("no valid neighbour in the frozen sampler")
        return child


class GraphGaStrategy(_PoolStrategy):
    """Arm 4: the graph GA, ported from jensengroup/GB_GA.

    Port source and licence
    ----------------------
    ``jensengroup/GB_GA`` (github.com/jensengroup/GB_GA), Jan H. Jensen,
    2018, **MIT licence** (verified from the repository's LICENSE file,
    "Copyright (c) 2018 Jensen Group"; the audit trail is in
    ``docs/design/chemdarwin-licence-audit.md`` and the notice in
    ``THIRD_PARTY_NOTICES.md``).  The operator families and their
    weights, and the fragment-and-stitch crossover, follow upstream's
    ``mutate.py`` and ``crossover.py`` (Jensen, *Chem. Sci.* 2019, **10**,
    3567); the driver, the budget meter and the reporting archive are
    DELFIN's, and the RNG handling is rewritten so every draw comes from
    the arm's seeded ``rng`` (upstream mixes module-level ``random`` and
    ``numpy.random``).

    As an arm it keeps a population of ``pool`` measured candidates, does
    fragment-crossover with probability ``crossover_rate`` else a graph
    mutation, and admits the child to the population when measured
    (elitist, like upstream keeps its best).  It builds the same reporting
    archive and never searches from it.

    Prior art: ``benchmark.GaStrategy`` is the benchmark's flat bit-vector
    steady-state GA -- a different operator family (linear vs graph
    crossover), a different domain, and a different archive contract.  It
    is the benchmark's control arm, not a duplicate of this one and not
    a candidate for reuse here.
    """

    name = GRAPH_GA

    def __init__(self, domain: MoleculeDomain, *, pool: int = 16,
                 crossover_rate: float = 0.5) -> None:
        super().__init__(domain, pool=pool)
        self.crossover_rate = float(crossover_rate)

    def mutate(self, parent: str, *, rng: random.Random,
               problem: Any) -> str:
        # Upstream's loop: with p the fragment crossover of two random
        # members, else a random mutation of one random member.  "random
        # member" is over the measured population -- the same
        # selection-free-of-merit rule upstream applies within its
        # generation.
        members = self._measured_pool(self.pool) or [parent]
        if len(members) >= 2 and rng.random() < self.crossover_rate:
            a, b = rng.sample(members, 2)
            child = _crossover_graph(a, b, rng, self.domain)
            if child:
                return child
        child = GraphEdit().propose(rng.choice(members), rng, self.domain)
        if child is None:
            raise EvaluationFailed("GB_GA port found no valid child")
        return child


# ---------------------------------------------------------------------------
# the declared four-arm setup, the interleaved runner, the report
# ---------------------------------------------------------------------------

def four_arm_strategies(domain_factory) -> list:
    """The four arms on one domain, freshly built in :data:`ARM_ORDER`.

    ``domain_factory()`` is called once per arm so each arm gets its OWN
    :class:`MoleculeDomain` (its own cache: a shared cache would make an
    arm's physical count depend on which arms ran before it -- a host
    effect, which is precisely what the interleaving exists to avoid).
    Pool scales match across arms 1, 2 and 4 (:data:`ARM_POOL`); arm 3's
    pool is the size of its frozen prior.
    """
    return [
        ArchiveDrivenStrategy(domain_factory(), pool=ARM_POOL),
        ArchiveAblationStrategy(domain_factory(), pool=ARM_POOL),
        RandomNeighbourhoodStrategy(domain_factory(), pool=ARM_POOL),
        GraphGaStrategy(domain_factory(), pool=ARM_POOL),
    ]


#: The shared pool scale for the arms that keep a population.
ARM_POOL = 16


def run_arms(*, budget: int, seeds: Sequence[int] = SeedList,
             domain_factory=None, order_note: str = ""):
    """Run the four arms INTERLEAVED at equal budget and return the report.

    Interleaving is at (arm, seed) job granularity, seed-major round-robin
    over the arms: s0-arm1, s0-arm2, s0-arm3, s0-arm4, s1-arm1, ...  The
    order actually executed is in the report's ``run_order`` -- a reader
    can check the arms shared time, not that the runner claimed to.
    (Finer interleave -- yielding the host between evaluations of
    different arms -- is NOT built here and is named as not done in
    PR.md: with the fake/descriptor oracle an arm-job is milliseconds, so
    job granularity is what a shared host can even schedule; a later
    campaign behind the xTB seam may want per-evaluation interleaving.)

    Paired seeds: the SAME ``seeds`` for every arm (one declared list --
    the caller cannot give an arm its own).  A fresh problem per
    (arm, seed) via ``domain_factory`` so no cache carries between rows.
    """
    if seeds is None or len(tuple(seeds)) == 0:
        raise ValueError("run_arms needs a declared seed list, got none")
    seeds = tuple(int(s) for s in seeds)
    if domain_factory is None:
        def domain_factory():
            return MoleculeDomain()

    report = ArmsReport(budget=int(budget), seeds=seeds,
                        order_note=order_note)
    # Build the arms once per (arm, seed) job: construction is cheap, and
    # building inside the loop keeps every row's strategy state-free.
    for seed in seeds:
        for arm_index in range(4):
            strategy = four_arm_strategies(domain_factory)[arm_index]
            problem = strategy.domain
            record = run_arm(problem, strategy, budget=budget, seed=seed)
            report.records.append(record)
            report.coverage.append(strategy.reporting.coverage)
            report.cells.append(strategy.reporting.cells_filled())
            report.run_order.append((record.strategy, seed))
    report.check_equal_spend()
    return report


class ArmsReport:
    """The records of one four-arm campaign, plus what a claim needs read off.

    ``coverage`` / ``cells`` are per record IN RUN ORDER (the paired lists
    of ``records``): the reporting archive of every arm, because every arm
    builds one.  ``paired_differences`` is the quantity the claim is made
    of; ``check_equal_spend`` is the acceptance gate the existing bench
    records already assert, re-checked over four arms.
    """

    def __init__(self, *, budget: int, seeds: Sequence[int],
                 order_note: str = "") -> None:
        self.budget = int(budget)
        self.seeds = tuple(seeds)
        self.order_note = order_note
        self.records: list = []
        self.coverage: list[float] = []
        self.cells: list[int] = []
        self.run_order: list[tuple[str, int]] = []

    def rows_for(self, strategy: str):
        return [r for r in self.records if r.strategy == strategy]

    def check_equal_spend(self) -> None:
        """Prove equal spend FROM THE METER, or refuse to call it a comparison.

        Every record: budget (the meter's spend) equals the declared
        budget, and zero over-budget calls -- the same assertion the
        existing bench records make, now over four arms.  A shortfall (an
        arm that stopped early) fails too: equal declared is not equal
        SPENT, and the wave's acceptance is spent == budget.
        """
        if not self.records:
            raise ValueError("empty report: nothing to prove equal")
        bad = [
            (r.strategy, r.seed, r.budget, r.over_budget_calls)
            for r in self.records
            if r.over_budget_calls != 0 or r.budget != self.budget
        ]
        if bad:
            raise RuntimeError(
                "arms did not spend equal budget from the meter "
                f"(strategy, seed, spent, over-budget calls): {bad[:6]}")

    def as_dict(self) -> dict:
        return {
            "budget": self.budget,
            "seeds": list(self.seeds),
            "reference": ARCHIVE_ABLATION,
            "coverage": self.coverage,
            "cells": self.cells,
            "run_order": [{"strategy": s, "seed": x}
                          for s, x in self.run_order],
            "records": [r.as_dict() for r in self.records],
            "paired_differences": [d.as_dict()
                                   for d in paired_differences(self)],
        }


class PairedDelta:
    """One (arm, seed) paired difference against the ablation.

    Plain attributes on purpose: the report prints these, and a reader
    checks ``delta`` by hand against two rows of the table above it.
    """

    __slots__ = ("arm", "seed", "value", "reference", "delta",
                 "cells", "reference_cells", "cells_delta")

    def __init__(self, *, arm, seed, value, reference, delta,
                 cells, reference_cells, cells_delta) -> None:
        self.arm = arm
        self.seed = seed
        self.value = value
        self.reference = reference
        self.delta = delta
        self.cells = cells
        self.reference_cells = reference_cells
        self.cells_delta = cells_delta

    def as_dict(self) -> dict:
        return {name: getattr(self, name) for name in self.__slots__}


def paired_differences(report: ArmsReport) -> list:
    """Per seed: every arm minus the ablation (arm 2), same seed paired.

    Returns one :class:`PairedDelta` per (arm, seed) with the seed, the
    two best_of_run values, their difference, and each arm's niche count.
    The reference is always :data:`ARCHIVE_ABLATION` -- the claim is
    "archive > its matched ablation", and that is the comparison this
    reports, arm 1's own means notwithstanding.  A missing pair (an arm
    that has no row for a seed) is an error here, not a skipped row: a
    means can hide a missing seed, a paired list cannot.
    """
    by_key = {(r.strategy, r.seed): r for r in report.records}
    cover = {(r.strategy, r.seed): c for r, c in
             zip(report.records, report.cells)}
    out = []
    for seed in report.seeds:
        if (ARCHIVE_ABLATION, seed) not in by_key:
            raise RuntimeError(
                f"paired differences need an ablation row for seed {seed}")
        ref = by_key[(ARCHIVE_ABLATION, seed)]
        for arm in ARM_ORDER:
            if arm == ARCHIVE_ABLATION:
                continue
            key = (arm, seed)
            if key not in by_key:
                raise RuntimeError(f"missing row for {arm} on seed {seed}")
            rec = by_key[key]
            out.append(PairedDelta(
                arm=arm, seed=seed, value=rec.best_of_run,
                reference=ref.best_of_run,
                delta=rec.best_of_run - ref.best_of_run,
                cells=cover.get(key, 0),
                reference_cells=cover.get((ARCHIVE_ABLATION, seed), 0),
                cells_delta=cover.get(key, 0) - cover.get(
                    (ARCHIVE_ABLATION, seed), 0),
            ))
    return out


def format_arms_report(report: ArmsReport) -> str:
    """The table a person reads: every row, then paired deltas, then means.

    Every seed and every arm is printed -- same rule as the seam's
    ``format_report``: a top-5-of-12 display would let a dropped seed read
    as the whole comparison.  The paired block comes BEFORE the means,
    because the means are the weaker claim.
    """
    lines = [
        f"ChemDarwin four arms: {DOMAIN_NAME}",
        f"budget {report.budget} evaluations per arm per seed; "
        f"seeds {list(report.seeds)}",
        f"reference arm (paired against): {ARCHIVE_ABLATION}",
        "",
        f"{'strategy':<22}{'seed':>5}{'spent':>7}{'best':>9}{'top10':>9}"
        f"{'cells':>7}{'fail':>6}{'phys':>6}{'desc':>6}{'over':>6}",
    ]
    for record, cells in zip(report.records, report.cells):
        top10 = ("n/a" if record.top10_mean is None
                 else f"{record.top10_mean:.3f}")
        phys = ("n/a" if record.physical_evaluations is None
                else str(record.physical_evaluations))
        desc = ("n/a" if record.descriptor_computations is None
                else str(record.descriptor_computations))
        lines.append(
            f"{record.strategy:<22}{record.seed:>5}{record.budget:>7}"
            f"{record.best_of_run:>9.3f}{top10:>9}{cells:>7}"
            f"{record.n_failed_evaluations:>6}{phys:>6}{desc:>6}"
            f"{record.over_budget_calls:>6}"
        )
    lines.append("")
    lines.append(f"{'paired vs ablation':<22}{'seed':>5}{'delta':>9}"
                 f"{'cells_delta':>13}")
    for delta in paired_differences(report):
        lines.append(
            f"{delta.arm:<22}{delta.seed:>5}{delta.delta:>+9.3f}"
            f"{delta.cells_delta:>+13}"
        )
    lines.append("")
    lines.append(f"{'summary':<22}{'rows':>5}{'best_mean':>11}"
                 f"{'cells_mean':>11}{'vs ablation':>13}")
    ref_mean = _mean([r.best_of_run for r in
                      report.rows_for(ARCHIVE_ABLATION)])
    for arm in ARM_ORDER:
        rows = report.rows_for(arm)
        cells_mean = _mean([c for r, c in zip(report.records, report.cells)
                            if r.strategy == arm])
        arm_mean = _mean([r.best_of_run for r in rows])
        versus = ("reference" if arm == ARCHIVE_ABLATION else
                  f"{arm_mean - ref_mean:+.3f}")
        lines.append(
            f"{arm:<22}{len(rows):>5}{arm_mean:>11.3f}{cells_mean:>11.1f}"
            f"{versus:>13}"
        )
    return "\n".join(lines)


def _mean(values: Sequence[float]) -> float:
    if not values:
        return float("nan")
    return sum(values) / len(values)

