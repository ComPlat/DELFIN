"""Oracles: a cheap RDKit score, and the wrapper that enforces the budget.

Two shipped oracles, both RDKit descriptors and both cheap, so the minimal
path needs no compute:

``qed``
    RDKit's quantitative estimate of drug-likeness, 0..1, higher is better.
``penalised_logp``
    ``-|logP - 2.0|``: a Lipinski-shaped target, higher (closer to zero) is
    better. Registered because a second oracle is what shows the registry
    is a registry and not a switch statement.

The budget, the cache and the failure rule are NOT implemented by either.
They are implemented once, in :class:`BudgetedOracle`, which the run wraps
around whatever oracle it was given. That is the seam an xTB or DFT oracle
uses later: register the scoring function, inherit the guarantees.

What the wrapper guarantees, in the terms the conformance tests check:

* ``score`` never makes more than ``budget`` real oracle calls; the
  (``budget + 1``)-th raises :class:`~delfin.chemdarwin.types.BudgetExhausted`
  instead of evaluating.
* A canonical SMILES that was already evaluated is answered from the cache:
  ``calls`` does not move, ``hits`` does.
* An oracle that raises, or returns something that is not a finite float,
  is recorded as a FAILURE: ``score`` raises
  :class:`~delfin.chemdarwin.types.OracleFailure` and the failure is
  neither cached as a number nor counted as a score. A failed evaluation is
  never a number, which is the difference between a GA that reports a
  molecule as bad and one that reports it as unmeasured.
* The calls are recorded with provenance -- the canonical SMILES, the
  oracle name, whether it was a cache hit, and (on failure) the reason -- so
  a run record says what was actually computed.
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, QED

from .conformers import (COMBINATIONS, DEFAULT_PRUNE_RMS, combine,
                         embed_conformers, xyz_block)
from .molecule import canonical, mol_from_smiles
from .registry import check_registrations, register_oracle
from .types import BudgetExhausted, Candidate, OracleFailure, OracleUnavailable

from delfin.tools._types import StepStatus

__all__ = ["BetaHrsOracle", "BudgetedOracle", "DomainGuardedOracle",
           "OracleCall", "PenalisedLogP", "QEDOracle",
           "XtbGapOracle"]


class OracleCall:
    """One recorded call of the wrapper, for the run record."""

    __slots__ = ("smiles", "oracle", "cached", "value", "reason")

    def __init__(self, smiles: str, oracle: str, *, cached: bool,
                 value: float | None = None, reason: str = "") -> None:
        self.smiles = smiles
        self.oracle = oracle
        self.cached = cached
        self.value = value
        self.reason = reason

    def as_dict(self) -> dict:
        out = {"smiles": self.smiles, "oracle": self.oracle,
               "cached": self.cached}
        if self.reason:
            out["reason"] = self.reason
        else:
            out["value"] = self.value
        return out


@register_oracle
class QEDOracle:
    """RDKit QED, higher is better. Cheap: no quantum chemistry at all."""

    name = "qed"
    #: The words a manifest's objective.formula must name for this
    #: oracle, and the words that may name the METHOD instead.
    #: Declared by the oracle because reading them off its NAME is a
    #: guess: the last word is the quantity for "qed" and "xtb_gap" and
    #: not for a name spelled the other way round. "rdkit" is required
    #: of one of the two fields because this measurement IS RDKit's: a
    #: manifest whose method_version names another instrument describes
    #: a different run.
    quantity_words = ("qed",)
    method_words = ("rdkit",)

    def score(self, candidate: Candidate) -> float:
        mol = mol_from_smiles(candidate.smiles)
        if mol is None:
            raise OracleFailure(f"{candidate.smiles!r} is not a molecule")
        return float(QED.qed(mol))


@register_oracle
class PenalisedLogP:
    """``-|crippen logP - 2.0|``: zero at the Lipinski optimum, negative away.

    The second oracle exists so the registry is exercised with two entries of
    genuinely different shape (absolute vs. distance to a target); a
    contributor adding an xTB energy lands in the same slot.
    """

    name = "penalised_logp"
    #: The formula must name the logP, and the method must name RDKit,
    #: whose Crippen implementation this is.
    quantity_words = ("logp",)
    method_words = ("rdkit",)
    #: This oracle returns the DISTANCE to its target, not the quantity:
    #: a manifest declaring "maximize logp" declares an objective the
    #: run never had, so a bare signed quantity is refused for it.
    objective_is_a_distance = True
    target = 2.0

    def score(self, candidate: Candidate) -> float:
        mol = mol_from_smiles(candidate.smiles)
        if mol is None:
            raise OracleFailure(f"{candidate.smiles!r} is not a molecule")
        return -abs(float(Crippen.MolLogP(mol)) - self.target)


def _measured_on_a_geometry(candidate: Candidate, *, seam, geometry_of, gate,
                            decisions: dict, launch: str,
                            nothing: str) -> float:
    """The number *seam* measures on *candidate*'s embedded geometry.

    The one path both geometry-based oracles take, named once instead of
    twice: canonicalise, ask the seam whether it can measure here at all,
    embed, let the calculation policy judge the launch (its answer kept in
    *decisions*, keyed by the canonical SMILES), then measure.

    Args:
        seam: the adapter in :mod:`delfin.agent.chemdarwin.oracle` that runs
            the programs; it offers ``unavailable()`` and ``measure()``.
        geometry_of: the oracle's own embedder, which keeps its cache.
        gate: the calculation policy, or ``None`` for no policy.
        decisions: where the policy's answer per structure is recorded.
        launch: what a refusal calls this run ("xTB run").
        nothing: the message for a seam that measured nothing.

    SKIPPED and FAILED are both "no number" to a search loop, and they are
    still told apart: SKIPPED means the measurement could not happen
    (``OracleUnavailable``), FAILED that it happened and gave nothing
    (``OracleFailure``). The seam's own reason is kept either way, so the
    run's failures list says which of the two it was.
    """
    key = canonical(candidate.smiles)
    if key is None:
        raise OracleFailure(
            f"{candidate.smiles!r} is not a molecule, so there is nothing "
            f"to measure")
    why = seam.unavailable()
    if why:
        # Nothing is written for a measurement that cannot happen here.
        raise OracleUnavailable(why)
    geometry = geometry_of(key)
    if gate is not None:
        refused = gate(geometry, geometry.parent)
        decisions[key] = {
            "admitted": not refused,
            "reason": (str(refused) if refused
                       else "admitted by the calculation policy"),
        }
        if refused:
            raise OracleUnavailable(
                f"the calculation policy refused the {launch}: {refused}")
    result = seam.measure(geometry.parent, geometry=geometry)
    if result.status is StepStatus.SKIPPED:
        raise OracleUnavailable(result.error or nothing)
    if result.status is not StepStatus.SUCCESS or result.value is None:
        raise OracleFailure(result.error or nothing)
    return float(result.value)


def _ensemble_settings(conformers, combination: str, prune_rms):
    """The validated ensemble settings an oracle was constructed with.

    Checked in the constructor, not at the first measurement: a run that
    asked for an impossible ensemble should fail before it spends an hour
    measuring with the wrong one.
    """
    count = int(conformers)
    if count < 1:
        raise ValueError(
            "an oracle needs at least one conformer per candidate")
    if combination not in COMBINATIONS:
        offered = ", ".join(sorted(COMBINATIONS))
        raise ValueError(
            f"unknown conformer combination {combination!r}; choose from "
            f"{offered}")
    prune = float(prune_rms)
    if not math.isfinite(prune) or prune < 0:
        raise ValueError(
            "the conformer pruning threshold is an RMSD in angstrom and "
            "must be finite and not negative")
    return count, str(combination), prune


def _measured_over_an_ensemble(candidate: Candidate, *, seam, geometries_of,
                               gate, decisions: dict, launch: str,
                               nothing: str, combination: str,
                               values: dict, failures: dict) -> float:
    """The ensemble measurement: every conformer measured, one number out.

    The single-geometry path above stays exactly as it was, because an
    ensemble of one must not be a different measurement from no ensemble at
    all. This path runs when a caller asked for more than one conformer.

    What it keeps, per canonical SMILES: every conformer value in *values*,
    so the record can state the spread the combination hid, and every
    conformer that gave no number in *failures*. A molecule whose
    conformers partly failed is still scored on the ones that succeeded --
    and the record says how many did not, so nobody has to guess whether a
    number came from five conformers or from one.

    An ensemble where EVERY conformer failed is an OracleFailure, and one
    where nothing could be measured at all -- the seam SKIPPED, or the
    calculation policy refused the very first launch -- stays
    OracleUnavailable: the distinction the single-geometry path makes is
    the same here. An ensemble STOPPED partway, by a refusal or a skip
    after some conformers answered, is scored on the ones that answered,
    because their programs ran and their numbers are real; what stopped it
    is in *failures* beside them.
    """
    key = canonical(candidate.smiles)
    if key is None:
        raise OracleFailure(
            f"{candidate.smiles!r} is not a molecule, so there is nothing "
            f"to measure")
    why = seam.unavailable()
    if why:
        raise OracleUnavailable(why)
    geometries = geometries_of(key)
    measured: list[float] = []
    reasons: list[str] = []
    stopped = ""
    for position, geometry in enumerate(geometries, start=1):
        if gate is not None:
            refused = gate(geometry, geometry.parent)
            if refused:
                decisions[key] = {
                    "admitted": False,
                    "reason": str(refused),
                    "conformer": position,
                    "launches_admitted": position - 1,
                }
                stopped = (
                    f"the calculation policy refused the {launch} for "
                    f"conformer {position} of {len(geometries)}: {refused}")
                break
        result = seam.measure(geometry.parent, geometry=geometry)
        if result.status is StepStatus.SKIPPED:
            stopped = result.error or nothing
            break
        if result.status is not StepStatus.SUCCESS or result.value is None:
            reasons.append(f"conformer {position}: {result.error or nothing}")
            continue
        measured.append(float(result.value))
    else:
        if gate is not None and geometries:
            decisions[key] = {
                "admitted": True,
                "reason": "admitted by the calculation policy",
                "launches": len(geometries),
            }
    # Written BEFORE any raise: the programs that already ran did run, and
    # an exception that threw their numbers away left the run with no
    # record of them and the budget uncharged -- so a repeat launched them
    # again for free (measured on a policy that refused conformer 2 of 3:
    # one launch, budget_used 0, no cached answer, and the same launch on
    # the next call).
    if measured:
        values[key] = list(measured)
    if reasons or stopped:
        failures[key] = list(reasons) + ([stopped] if stopped else [])
    if measured:
        # Scored on the conformers that answered. A truncated ensemble is a
        # measurement of fewer geometries, not of nothing: the record says
        # how many answered, which conformer stopped it and why.
        return combine(measured, combination)
    if stopped:
        raise OracleUnavailable(stopped)
    raise OracleFailure("; ".join(reasons) or nothing)


class _GeometryMeasured:
    """What both binary-backed oracles share: geometries and the ensemble.

    The gap oracle and the hyperpolarisability oracle differ in which
    programs they run, not in how a SMILES becomes something to run them
    on. That part -- the per-structure cache, the conformer ensemble and
    the choice between the two measurement paths -- is named here once
    instead of twice, so a change to it cannot be made to one oracle and
    forgotten on the other.
    """

    def _start_geometries(self, work_root, *, conformers, combination,
                          prune_rms, gate) -> None:
        """Set up the geometry side of an oracle. Called by __init__."""
        self.work_root = Path(work_root)
        (self.conformers, self.conformer_combine,
         self.conformer_prune_rms) = _ensemble_settings(
            conformers, combination, prune_rms)
        # ``gate(geometry, work_dir) -> str``: "" admits the measurement,
        # anything else is the refusal. The CLI passes the calculation
        # policy here, so every launch is judged like any other.
        self._gate = gate
        self._geometries: dict[str, Path] = {}
        self._ensembles: dict[str, list[Path]] = {}
        #: Per canonical SMILES, every conformer value the ensemble
        #: measured, in the order the conformers were measured. Empty for a
        #: single-conformer oracle, which has no spread to report.
        self.conformer_values: dict[str, list[float]] = {}
        #: Per canonical SMILES, the conformers that gave no number, with
        #: the seam's reason. A score built from three of five conformers
        #: says so here.
        self.conformer_failures: dict[str, list[str]] = {}
        #: Per canonical SMILES, what the calculation policy answered about
        #: that launch: {"admitted": bool, "reason": str}. Empty while no
        #: policy was given, so a reader can tell "admitted" from "never
        #: asked" -- measured before this existed, the evidence record
        #: reported admitted: true for a run no policy had seen.
        self.policy_decisions: dict[str, dict] = {}

    def _geometry(self, key: str) -> Path:
        """The xyz for canonical *key*, embedded once and reused."""
        known = self._geometries.get(key)
        if known is not None:
            return known
        path = _embed_geometry(key, self.work_root)
        self._geometries[key] = path
        return path

    def _ensemble(self, key: str) -> list[Path]:
        """The conformer geometries for canonical *key*, embedded once."""
        known = self._ensembles.get(key)
        if known is not None:
            return known
        stem = _safe_name(key)
        paths = embed_conformers(
            key, self.work_root / stem, stem, count=self.conformers,
            prune_rms=self.conformer_prune_rms)
        self._ensembles[key] = paths
        return paths

    def _measure(self, candidate: Candidate, *, seam, launch: str,
                 nothing: str) -> float:
        """One number for *candidate*: one conformer, or the ensemble.

        An oracle asked for one conformer takes exactly the path it took
        before conformers existed, down to the geometry file it writes, so
        the default behaviour is unchanged and every number measured with
        it stays comparable.
        """
        if self.conformers == 1:
            return _measured_on_a_geometry(
                candidate, seam=seam, geometry_of=self._geometry,
                gate=self._gate, decisions=self.policy_decisions,
                launch=launch, nothing=nothing)
        return _measured_over_an_ensemble(
            candidate, seam=seam, geometries_of=self._ensemble,
            gate=self._gate, decisions=self.policy_decisions,
            launch=launch, nothing=nothing,
            combination=self.conformer_combine,
            values=self.conformer_values,
            failures=self.conformer_failures)

@register_oracle
class XtbGapOracle(_GeometryMeasured):
    """An xTB measurement behind the same seam as the two cheap descriptors.

    This is the glue the two packages needed and did not have. The GA hands an
    oracle a :class:`Candidate` -- a SMILES string -- while
    :class:`delfin.agent.chemdarwin.oracle.XtbOracle` measures an xyz file, so
    the missing piece was the SMILES -> geometry step, named here and nowhere
    else:

    1. canonicalise the candidate and embed it to a 3D xyz with RDKit;
    2. hand that file to ``XtbOracle.measure``;
    3. map its three-outcome answer onto the GA's contract -- SUCCESS becomes
       the number, SKIPPED and FAILED both become an :class:`OracleFailure`,
       because a candidate that was not measured must never be scored.

    The budget and the cache are NOT implemented here: ``Run`` wraps this
    oracle in :class:`BudgetedOracle` like any other, which is what
    "register the scoring function, inherit the guarantees" means. A repeat
    therefore costs no measurement and writes no second geometry.

    Args:
        runner: the measurement callable, forwarded to ``XtbOracle``. Tests
            pass a fake; ``None`` means the registered ``xtb_sp`` adapter.
        work_root: where the embedded geometry is written. One file per
            canonical SMILES, so a re-run can inspect what was measured.
        charge, mult, method, property_name, cores: forwarded unchanged.

    Conformers: one by default -- the measurement every number in the design
    doc was made with -- and an ensemble on request (conformers,
    conformer_combine, conformer_prune_rms), which is still one oracle call
    and one budget unit per molecule. NOT built here: a thermal average,
    which needs each conformer's energy from this same method.
    """

    name = "xtb_gap"
    #: The formula names the gap; "xtb" names the method and belongs in
    #: measurement.method_version (xtb-6.7.1/gfn2).
    quantity_words = ("gap",)
    method_words = ("xtb",)

    def __init__(self, *, runner=None, work_root, charge: int = 0,
                 mult: int = 1, method: str = "gfn2",
                 property_name: str = "homo_lumo_gap_eV",
                 cores: int = 1, timeout_s: int | None = None,
                 conformers: int = 1, conformer_combine: str = "max",
                 conformer_prune_rms: float = DEFAULT_PRUNE_RMS,
                 gate=None) -> None:
        # Imported here, not at module scope: the agent package is heavier
        # than this one and a run of the RDKit oracles must not pay for it.
        from delfin.agent.chemdarwin.oracle import XtbOracle

        # Required, with no cwd default. Measured: with a cwd default, the
        # conformance suite's "every registered oracle scores CCO" case drove
        # a real xTB run and wrote CCO.xyz, xtb_sp.out and five more files
        # into the checkout. An oracle that measures with a binary must be
        # told where to write, so a caller that did not think about it cannot
        # scatter a run into whatever directory it happened to be in.
        if work_root is None:
            raise ValueError(
                "work_root is required: the embedded geometry and the xTB run "
                "go there, and defaulting to the current directory scattered "
                "them into the caller's checkout")
        # Stored so the run record can name which property the score is a
        # measurement of (``Run.record`` reads it back for the evidence).
        self.property_name = property_name
        self._xtb = XtbOracle(runner=runner, charge=charge, mult=mult,
                              method=method, property_name=property_name,
                              cores=cores, timeout_s=timeout_s)
        self._start_geometries(
            work_root, conformers=conformers, combination=conformer_combine,
            prune_rms=conformer_prune_rms, gate=gate)

    def score(self, candidate: Candidate) -> float:
        """The declared property for *candidate*, or ``OracleFailure``."""
        return self._measure(candidate, seam=self._xtb, launch="xTB run",
                             nothing="no xTB measurement")


def _embed_geometry(key: str, work_root: Path) -> Path:
    """Embed canonical *key* to an xyz under *work_root*, once.

    Shared by every oracle that measures with a binary: both of them hand an
    xyz file to the seam in :mod:`delfin.agent.chemdarwin.oracle`, and the
    SMILES -> geometry step is the same step for both. The per-oracle part is
    only the cache, which each keeps so a repeat costs no second embedding.

    One directory per structure, because the programs write their restart and
    output files into the directory they run in.
    """
    mol = mol_from_smiles(key)
    if mol is None:
        raise OracleFailure(f"{key!r} is not a molecule")
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
        raise OracleFailure(f"{key!r} could not be embedded in 3D")
    # One directory per structure: xTB writes its restart and output files
    # into the directory it runs in, and in a shared one each candidate
    # started from the previous molecule's restart (measured: CC(C)O after
    # CCCO 12.432272 eV, fresh 12.432251 eV) and overwrote its output.
    stem = _safe_name(key)
    root = work_root / stem
    root.mkdir(parents=True, exist_ok=True)
    path = root / f"{stem}.xyz"
    path.write_text(xyz_block(mol), encoding="utf-8")
    return path


def _safe_name(key: str) -> str:
    """A filesystem-safe stem for a canonical SMILES.

    Truncating at 80 characters made two long molecules share one stem --
    and so one directory: C*81 and C*82 both became the same name, and the
    second record written there replaced the first. A truncated stem
    therefore carries a digest of the WHOLE key, which keeps the name
    inside 80 characters and distinct per molecule. Short names (every
    molecule of a normal run) are unchanged.
    """
    out = []
    for char in key:
        if char.isalnum():
            out.append(char)
        else:
            out.append(f"_{ord(char):x}")
    text = "".join(out)
    if len(text) > 80:
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()[:10]
        text = f"{text[:69]}_{digest}"
    return text or "molecule"


def _legacy_safe_name(key: str) -> str:
    """The stem rule as it was before long keys carried a digest.

    Evidence written by an earlier version of this package sits under the
    truncated name, and a reader that only knows the new rule raises
    FileNotFoundError on a tree it should be able to open. Readers try
    the current name first and fall back to this one.
    """
    out = []
    for char in key:
        if char.isalnum():
            out.append(char)
        else:
            out.append(f"_{ord(char):x}")
    return "".join(out)[:80] or "molecule"


class BudgetedOracle:
    """The run's view of an oracle: budget, cache, failure discipline.

    Constructed by :class:`delfin.chemdarwin.run.Run` around the registered
    oracle, so an oracle author writes only ``score``.
    """

    def __init__(self, oracle, budget: int) -> None:
        if budget < 0:
            raise ValueError("an oracle budget cannot be negative")
        self.oracle = oracle
        self.name = getattr(oracle, "name", type(oracle).__name__)
        self.budget = int(budget)
        self.calls: list[OracleCall] = []
        self._cache: dict[str, float] = {}
        self._failures: dict[str, str] = {}

    # -- what the run and the tests read -------------------------------
    @property
    def used(self) -> int:
        """Real (uncached) evaluations made so far."""
        return sum(1 for call in self.calls if not call.cached)

    @property
    def hits(self) -> int:
        """Answers served from the cache."""
        return sum(1 for call in self.calls if call.cached)

    @property
    def remaining(self) -> int:
        return max(0, self.budget - self.used)

    @property
    def exhausted(self) -> bool:
        return self.used >= self.budget

    def score(self, candidate: Candidate) -> float:
        """The score for *candidate*, from the cache when it was seen.

        Raises :class:`OracleFailure` when the evaluation produced no number
        (including on a repeat of a candidate that failed before -- the
        failure is remembered, not retried, so a broken input cannot eat the
        budget), and :class:`BudgetExhausted` when there is no budget left.
        """
        key = canonical(candidate.smiles) or candidate.smiles
        if key in self._cache:
            value = self._cache[key]
            self.calls.append(OracleCall(key, self.name, cached=True,
                                         value=value))
            return value
        if key in self._failures:
            reason = self._failures[key]
            self.calls.append(OracleCall(key, self.name, cached=True,
                                         reason=reason))
            raise OracleFailure(reason)
        if self.used >= self.budget:
            raise BudgetExhausted(
                f"the {self.name} oracle had a budget of {self.budget} "
                f"evaluations and all of them are spent"
            )
        try:
            value = self.oracle.score(candidate)
        except OracleUnavailable:
            # Not this candidate's failure and not a spent evaluation: the run
            # stops on it (Run.execute), and nothing is remembered against the
            # candidate, which may well measure on a machine that can.
            raise
        except OracleFailure as exc:
            return self._failed(key, str(exc))
        except Exception as exc:
            return self._failed(key, f"{type(exc).__name__}: {exc}")
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            return self._failed(
                key, f"the oracle returned {value!r}, which is not a number")
        as_float = float(value)
        if not math.isfinite(as_float):
            return self._failed(
                key, f"the oracle returned {as_float!r}, which is not finite")
        self._cache[key] = as_float
        self.calls.append(OracleCall(key, self.name, cached=False,
                                     value=as_float))
        return as_float

    def _failed(self, key: str, reason: str) -> float:
        self._failures[key] = reason
        self.calls.append(OracleCall(key, self.name, cached=False,
                                     reason=reason))
        raise OracleFailure(reason)

@register_oracle
class BetaHrsOracle(_GeometryMeasured):
    """The first hyperpolarisability behind the same seam as the gap.

    This is the oracle the whole mutation space was built for: the pipeline
    enumerates realistic changes to a chromophore, this measures what they
    did to beta, and the selector keeps the highest. It is the same three
    steps as :class:`XtbGapOracle` -- canonicalise, embed once, hand the xyz
    to the seam in :mod:`delfin.agent.chemdarwin.oracle` -- over the
    xtb -> xtb4stda -> std2 chain instead of a single point.

    MEASURED 2026-12-26 on this chain (preopt xtb, std2, 1064 nm, beta_HRS
    in 1e-30 esu), as the anchor that says the number means something:

        benzene                                     0.00
        p-nitroaniline                             16.50
        4-dimethylamino-4'-nitrostilbene (DANS)   232.16

    Benzene is centrosymmetric and must answer zero, and it does. For
    p-nitroaniline the EFISH value in dioxane is about 16.9e-30 esu. For DANS
    the reported EFISH beta_vec is 450-500e-30 esu: beta_HRS is a different
    average of the same tensor, so what is checked there is the ORDER, and
    DANS over p-nitroaniline by a factor of 14 is the published ordering.

    And the same seed's own mutants, from the fragment library in this
    package (the measurement that says the space is worth searching):

        DANS, acceptor -> dicyanovinyl           358.78   (+55%)
        DANS, acceptor -> TCF                    252.37   (+9%)
        DANS, donor -> julolidine                251.10   (+8%)

    all three above the seed, and each a change a synthetic chemist would
    recognise -- which is what "survival of the highest beta" needs if the
    survivor is to be a molecule anyone would make.

    Args:
        runner: forwarded to :class:`HyperpolOracle`; tests pass a fake.
        work_root: where the embedded geometry and the three programs' files
            are written. Required for the same reason as on the gap oracle:
            with a current-directory default, the conformance suite's "every
            registered oracle scores CCO" case scattered a real run into the
            checkout.
        wavelength_nm: the laser wavelength, or `None` for the static limit.
        gate: `gate(geometry, work_dir) -> str`; "" admits the measurement,
            anything else is the refusal the run records. The CLI passes the
            calculation policy here, so a response is judged like any other
            launch.
        charge, mult, engine, preopt, energy_window_ev, cores,
        property_name: forwarded unchanged.

    Conformers: one by default, several on request. MEASURED over the
    ensemble (beta_HRS, 1e-30 esu, twelve requested, pruned at 0.5 A): the
    seed DANS keeps ONE conformer at every threshold tried, a thiobarbituric
    acceptor spreads 0.6 % over two, a dibutylamino donor 9.5 % over ten --
    so the conformer moves beta by per cent where a conjugated change moves
    it by a factor, and the spread sits in the saturated chains. NOT built here: a thermal average (it needs each
    conformer's energy from this same chain), a solvent model, and
    vibrational contributions. All three move a measured beta, and a
    foundation that claimed them without running them would be claiming more
    than it measures.
    """

    name = "beta_hrs"
    #: beta is the quantity; the chain that measures it belongs in
    #: measurement.method_version (xtb4stda + std2, sTDA response).
    quantity_words = ("beta", "hyperpolarisability", "hyperpolarizability")
    method_words = ("std2", "stda", "xtb")

    def __init__(self, *, runner=None, work_root, charge: int = 0,
                 mult: int = 1, engine: str = "std2", preopt: str = "xtb",
                 wavelength_nm: float | None = 1064.0,
                 energy_window_ev: float = 10.0, cores: int = 1,
                 property_name: str = "beta_hrs_esu_30",
                 conformers: int = 1, conformer_combine: str = "max",
                 conformer_prune_rms: float = DEFAULT_PRUNE_RMS,
                 gate=None) -> None:
        # Imported here, not at module scope: the agent package is heavier
        # than this one and a run of the RDKit oracles must not pay for it.
        from delfin.agent.chemdarwin.oracle import HyperpolOracle

        if work_root is None:
            raise ValueError(
                "work_root is required: the embedded geometry and the "
                "xtb/xtb4stda/std2 run go there, and defaulting to the "
                "current directory scattered them into the caller's checkout")
        self.property_name = property_name
        self.wavelength_nm = wavelength_nm
        self._hyperpol = HyperpolOracle(
            runner=runner, charge=charge, mult=mult, engine=engine,
            preopt=preopt, wavelength_nm=wavelength_nm,
            energy_window_ev=energy_window_ev, cores=cores,
            property_name=property_name)
        self._start_geometries(
            work_root, conformers=conformers, combination=conformer_combine,
            prune_rms=conformer_prune_rms, gate=gate)

    def score(self, candidate: Candidate) -> float:
        """beta for *candidate*, or `OracleFailure` / `OracleUnavailable`."""
        return self._measure(
            candidate, seam=self._hyperpol, launch="response run",
            nothing="no hyperpolarisability measurement")


class DomainGuardedOracle:
    """A measuring oracle that refuses what its own method cannot describe.

    The response chain of this package is a perturbative estimate on a
    semi-empirical ground state: it is defined where the frontier gap is open
    and it diverges by construction as that gap closes. So the molecule with
    the largest number is not always the best chromophore -- it can be the one
    where the method stopped applying. Measured on the mutation space of DANS
    (docs/design/chemdarwin.md): the cis imine with its nitrogen on the donor
    ring answers beta_HRS 1824.01, eight times the seed, at a HOMO-LUMO gap of
    0.151 eV, while the seed sits at 0.983 eV and the best real improvement of
    that campaign at 0.708 eV. One rule and one bond assignment from the seed,
    an objective that maximises the response alone has a reachable maximum
    that is an artefact of the method rather than a chromophore.

    This wrapper puts the cheap question before the expensive one. The guard
    is scored first (one xTB single point), and only a candidate that passes
    reaches the property (a pre-optimisation and an excited-state chain,
    measured at 1.4 to 8.9 s a molecule against 0.2 s for the gap), so the
    guard pays for itself on every candidate it refuses.

    A refusal is an :class:`OracleFailure`, which is the package's word for
    UNMEASURED and not for bad: ``Run._evaluate`` counts it as a rejection
    class and the archive boundary keeps it out of the population, so an
    out-of-domain candidate can never become an elite or a parent. The reason
    names the measured value and the floor it fell under.

    There is NO default floor. The measured cases above separate at about
    0.25 eV -- the artefact at 0.151 eV below it, a plausible azo product at
    0.322 eV above it -- but that is a judgement on seven molecules of one
    chemistry, and a floor the caller did not choose is a floor nobody
    reviewed. The caller states it; the record carries it.

    ``name``, ``quantity_words`` and ``method_words`` are delegated to the
    measuring oracle, because the quantity the run reports is still that
    oracle's: a campaign manifest that names the measurement still matches a
    guarded run, and the guard shows up in the record and in the refusals.
    """

    def __init__(self, oracle, *, guard, floor: float,
                 quantity: str = "HOMO-LUMO gap", unit: str = "eV") -> None:
        floor = float(floor)
        if not math.isfinite(floor):
            raise ValueError(
                f"a domain floor must be a finite number (got {floor!r}): a "
                f"guard that cannot be compared against refuses everything "
                f"or nothing, and neither is a guard")
        self.oracle = oracle
        self.guard = guard
        self.floor = floor
        self.quantity = quantity
        self.unit = unit
        #: The guard value of every candidate that passed, by canonical
        #: SMILES. The run record reads it to say what the guard measured,
        #: not only what it refused: a campaign that reports its champion
        #: can state the gap that champion was accepted at.
        self.passed: dict[str, float] = {}

    @property
    def name(self) -> str:
        """The measuring oracle's name: the quantity reported is still its."""
        return getattr(self.oracle, "name", type(self.oracle).__name__)

    @property
    def quantity_words(self) -> tuple[str, ...]:
        return tuple(getattr(self.oracle, "quantity_words", ()))

    @property
    def method_words(self) -> tuple[str, ...]:
        return tuple(getattr(self.oracle, "method_words", ()))

    def __getattr__(self, attribute: str):
        """Everything else about this oracle is the measurement's own.

        ``Run.record`` reads ``property_name`` and ``policy_decisions`` off
        the oracle the budget wrapper holds, which is this wrapper once a
        floor is given. Answering only this class's own attributes made a
        guarded run report a null property and no policy decision at all:
        the same measurement, a poorer record. Only an attribute this class
        does not define reaches here, so the guard's own state is never
        shadowed by the measurement's.
        """
        oracle = self.__dict__.get("oracle")
        if oracle is None or attribute.startswith("__"):
            raise AttributeError(attribute)
        return getattr(oracle, attribute)

    def score(self, candidate: Candidate) -> float:
        """The property, once the guard says the method still applies.

        Raises :class:`OracleFailure` when the guard value is under the floor,
        naming both numbers. A guard that itself fails or is unavailable
        raises in its own words -- this wrapper invents no number for a
        candidate whose guard could not be measured either.
        """
        measured = self.guard.score(candidate)
        if (isinstance(measured, bool)
                or not isinstance(measured, (int, float))
                or not math.isfinite(float(measured))):
            raise OracleFailure(
                f"the {self.quantity} guard answered {measured!r} for "
                f"{candidate.smiles!r}, which is not a number to compare "
                f"against the floor of {self.floor} {self.unit}")
        measured = float(measured)
        if measured < self.floor:
            raise OracleFailure(
                f"{candidate.smiles}: {self.quantity} {measured:.3f} "
                f"{self.unit} is under the floor of {self.floor:.3f} "
                f"{self.unit}, where the {self.name} measurement is outside "
                f"the range its method describes -- this candidate is "
                f"unmeasured, not bad")
        key = canonical(candidate.smiles) or candidate.smiles
        self.passed[key] = measured
        if self.guard is self.oracle:
            # The objective IS the quantity the guard measures, so one
            # measurement answers both questions. Measuring it twice ran the
            # same binary over its own restart files and the two answers
            # straddled the floor (measured on CCO: 12.310325982426 passed
            # the guard, 12.310315975556 was reported as the best, under a
            # floor of 12.31032), so the record said the champion had
            # cleared a floor it had not.
            return measured
        return self.oracle.score(candidate)
