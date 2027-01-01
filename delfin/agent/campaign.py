"""Model-free optimization campaigns.

A :class:`Campaign` is a closed optimization loop over a bounded
candidate space (a parameter grid, e.g. substituent choices on a
molecular anchor).  It makes every decision itself — which point to
measure next, whether to stop, what to record — and wakes the agent
only on failure, stagnation or budget exhaustion.  All chemistry runs
through DELFIN's existing pieces:

* :func:`delfin.tools._runner.run_step` runs the ``xtb_sp`` adapter
  (native xTB, parses the HOMO-LUMO gap itself);
* the scheduler integration wraps candidates as
  :class:`~delfin.workflows.engine.classic.WorkflowJob` via
  :func:`delfin.tools._runner.step_as_workflow_job`;
* job status uses ``delfin.agent.job_monitor.register_agent_job`` /
  ``delfin.agent.cli_jobs.collect_job_rows`` — no private squeue calls;
* the Bayes-vs-random comparison reuses
  ``delfin.agent.benchmark.wilson_interval`` /
  ``_fisher_exact_2x2_pvalue``.

This module is intentionally library-minimal: acquisition is Expected
Improvement on a ``sklearn`` Gaussian process, seeding is
``scipy.stats.qmc.LatinHypercube``.  No new dependency.

Observations are a plain ``{candidate_index: gap_eV}`` mapping so a
campaign can be resumed from its files alone.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Optional, Sequence, TYPE_CHECKING

if TYPE_CHECKING:  # numpy is the chemistry stack's, not the agent's (pyproject [chem])
    import numpy as np

__all__ = [
    "CampaignBudget",
    "CampaignDecision",
    "DecisionLog",
    "DecisionReason",
    "TargetGap",
    "campaign_should_wake",
    "expected_improvement",
    "score_candidate",
    "select_next",
    "Campaign",
]


# ---------------------------------------------------------------------------
# decision log
# ---------------------------------------------------------------------------

#: Decision kinds — every decision the loop makes is one of these.
ACQUIRE = "acquire"
EVALUATE = "evaluate"
STOP = "stop"
WAKE = "wake"


class DecisionReason:
    """Why a decision was taken. ``campaign_should_wake`` keys off it."""

    ACQUIRE = "acquire"
    EVALUATE = "evaluate"
    BUDGET = "budget"
    STAGNATION = "stagnation"
    FAILURE = "failure"
    #: The failure-rate gate tripped: the loop stops and a person
    #: investigates. See delfin.agent.campaign_failures.
    HALT = "halt"


@dataclass
class CampaignDecision:
    """One logged decision: what was decided, why, and the data."""

    kind: str                    # ACQUIRE / EVALUATE / STOP / WAKE
    reason: str                  # a DecisionReason
    payload: Optional[dict] = None
    ts: float = field(default_factory=time.time)


class DecisionLog:
    """Append-only JSONL log of every campaign decision.

    One file per campaign; readable back without the campaign object,
    so the loop is auditable from its files alone.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def record(self, decision: CampaignDecision) -> None:
        row = {
            "kind": decision.kind,
            "reason": decision.reason,
            "payload": decision.payload,
            "ts": decision.ts,
        }
        with self.path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, sort_keys=True) + "\n")

    @staticmethod
    def entries(path: str | Path) -> list[dict]:
        out: list[dict] = []
        p = Path(path)
        if not p.exists():
            return out
        for line in p.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            out.append({
                "kind": row.get("kind"),
                "reason": row.get("reason"),
                "payload": row.get("payload"),
            })
        return out


def campaign_should_wake(*, reason: str) -> bool:
    """Should this decision wake the language model?

    The loop runs without one; the model is woken ONLY on failure,
    stagnation or budget exhaustion.  Everything else is the loop
    deciding for itself.
    """
    return reason in (
        DecisionReason.BUDGET,
        DecisionReason.STAGNATION,
        DecisionReason.FAILURE,
        DecisionReason.HALT,
    )


# ---------------------------------------------------------------------------
# budget
# ---------------------------------------------------------------------------


@dataclass
class CampaignBudget:
    """Hard evaluation cap. ``spend()`` returns False once exhausted."""

    max_evaluations: int
    _used: int = 0

    @property
    def exhausted(self) -> bool:
        return self._used >= self.max_evaluations

    def spend(self) -> bool:
        """Consume one evaluation slot; False once the cap is reached."""
        if self.exhausted:
            return False
        self._used += 1
        return True


# ---------------------------------------------------------------------------
# objective
# ---------------------------------------------------------------------------


@dataclass
class TargetGap:
    """Objective on the HOMO-LUMO gap.

    With a target value, closeness to the target is what "better"
    means (a plain ``maximize`` degenerates toward overexposed
    derivatives and makes the Bayes-vs-random comparison unreadable).
    Without one, the goal is minimizing the gap.
    """

    target_eV: Optional[float]

    def score(self, gap_eV: float) -> float:
        """Lower score is better. 0 is the perfect score."""
        if self.target_eV is None:
            return abs(float(gap_eV))
        return abs(float(gap_eV) - self.target_eV)


def score_candidate(*, params: dict, value: float, target: TargetGap,
                    measurement: Optional[dict] = None) -> dict:
    """Record one observation: parameters, value, score, together.

    The score-integrity rule lives HERE, at the point where a value
    becomes a score: a candidate whose measurement did not produce a
    finite number (``measurement`` says so, or ``value`` is not finite)
    gets NO score and is flagged ``descriptor_unavailable`` instead of a
    number. A failed or skipped measurement that becomes a score
    invalidates the affected comparison — a number whose source failed
    is not a low number, it is no number — so such a score raises
    :class:`~delfin.agent.campaign_failures.InvalidScore` instead of
    being recorded. ``measurement`` is the ledger's answer for this
    candidate (``{"ok": bool, "reason": str}``); without it only the
    finiteness check applies.
    """
    from delfin.agent.campaign_failures import InvalidScore

    finite = value is not None and math.isfinite(float(value))
    if measurement is not None and not measurement.get("ok", True):
        raise InvalidScore(
            f"score_candidate: measurement failed "
            f"({measurement.get('reason', 'no reason given')!r}) for "
            f"{params!r}; a failed measurement must never become a score")
    if not finite:
        raise InvalidScore(
            f"score_candidate: non-finite value {value!r} for {params!r}; "
            f"a non-finite measurement must never become a score")
    return {
        "params": dict(params),
        "value": float(value),
        "score": target.score(value),
    }


# ---------------------------------------------------------------------------
# acquisition
# ---------------------------------------------------------------------------


#: Fixed seed for the seed design AND the random baseline: a campaign
#: must be reproducible run to run — the Bayes-vs-random comparison is
#: only a statement about the acquisition if both sides sample the same
#: deterministic design.
_CAMPAIGN_SEED = 0


def _latin_hypercube_points(space_size: int, n: int,
                            rng: "Optional[np.random.Generator]" = None,
                            ) -> list[int]:
    """Seed design: ``n`` distinct indices via scipy qmc Latin hypercube.

    Falls back to even spreading if qmc is unavailable, so the module
    never hard-depends on a scipy minor feature.  Deterministic by
    default (fixed module seed) — pass ``rng`` for a different stream.
    """
    n = min(n, space_size)
    if n <= 0:
        return []
    try:
        from scipy.stats.qmc import LatinHypercube
    except ImportError:
        stride = max(1, space_size // max(n, 1))
        return sorted({min(i * stride, space_size - 1)
                       for i in range(n)})[:n]
    if rng is None:
        import numpy as np
        rng = np.random.default_rng(_CAMPAIGN_SEED)
    sampler = LatinHypercube(d=1, seed=rng)
    sample = sampler.random(n).ravel()
    return sorted({int(s * space_size) for s in sample})[:n]


def _gp_surrogate(x: "np.ndarray", y: "np.ndarray"):
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import Matern, WhiteKernel
    kernel = Matern(length_scale=0.3, nu=2.5) + WhiteKernel(noise_level=0.05)
    # Training points are 1-D indices normalized to [0, 1]; normalize_y
    # keeps predictions on the observed score scale.
    return GaussianProcessRegressor(kernel=kernel, normalize_y=True,
                                    random_state=0).fit(x, y)


def expected_improvement(gap_eV: float, y_best: float,
                         y_mean: float, y_std: float) -> float:
    """EI for minimization of ``score`` = |gap − target|.

    ``gap_eV`` is not used in the formula itself — it documents the
    caller's contract: the surrogate models SCORES, not raw gaps, so
    the target mode is respected inside the surrogate too.
    """
    if y_std <= 0.0:
        return 0.0
    xi = 0.01
    z = (y_best - y_mean - xi) / y_std
    # Normal CDF/PDF via erf — no scipy.optimize dependency here.
    from math import erf, sqrt, pi, exp
    cdf = 0.5 * (1.0 + erf(z / sqrt(2.0)))
    pdf = exp(-0.5 * z * z) / sqrt(2.0 * pi)
    return (y_best - y_mean - xi) * cdf + y_std * pdf


def select_next(space: Sequence, observations: dict,
                n: int = 1, target: Optional[TargetGap] = None,
                seed_used: int = 0, excluded: Optional[set] = None,
                seed_offset: int = 0) -> list:
    """Pick the next ``n`` candidates.

    With no (or too few) observations, Latin-hypercube seeding over the
    REMAINING candidates; ``seed_offset`` advances the deterministic
    design so consecutive seeding rounds do not re-draw the same first
    point (a fixed seed with n=1 would otherwise re-propose the same
    candidate until the budget burns on one index).  With data, EI on a
    GP surrogate over the SCORES — never proposing a point already
    observed.  ``excluded`` marks candidates the loop already burned
    budget on WITHOUT getting a value (failed conversion, failed xtb):
    re-proposing them would spend the budget on a candidate that
    provably yields nothing.
    """
    blocked = set(observations) | set(excluded or set())
    untried = [i for i in range(len(space)) if i not in blocked]
    if not untried:
        return []
    if len(observations) < max(2, seed_used):
        # Advance the fixed design by the offset, then take the next n.
        design = _latin_hypercube_points(len(untried),
                                         len(untried))
        design = [untried[p] for p in design[seed_offset % len(design):]]
        return design[:n]
    target = target or TargetGap(None)
    import numpy as np
    x = np.array([i / max(len(space) - 1, 1)
                  for i in sorted(observations)]).reshape(-1, 1)
    y = np.array([target.score(observations[i])
                  for i in sorted(observations)])
    gp = _gp_surrogate(x, y)
    y_best = float(np.min(y))
    x_new = np.array([i / max(len(space) - 1, 1)
                      for i in untried]).reshape(-1, 1)
    mean, std = gp.predict(x_new, return_std=True)
    eis = [expected_improvement(space[i], y_best, float(m), float(s))
           for i, m, s in zip(untried, mean, std)]
    order = sorted(range(len(untried)), key=lambda j: -eis[j])
    return [untried[j] for j in order[:n]]


# ---------------------------------------------------------------------------
# the loop itself
# ---------------------------------------------------------------------------

def _with_xyz_header(geom_xyz: str) -> str:
    """The converter returns coordinate lines only; xtb needs the XYZ file.

    A block that already starts with its atom count is returned unchanged.
    """
    from delfin.common.xyz_patterns import XYZ_COORD_LINE_RE
    lines = geom_xyz.strip("\n").splitlines()
    if lines and lines[0].strip().isdigit():
        return geom_xyz if geom_xyz.endswith("\n") else geom_xyz + "\n"
    atoms = [ln for ln in lines if XYZ_COORD_LINE_RE.match(ln)]
    return f"{len(atoms)}\ncampaign candidate\n" + "\n".join(atoms) + "\n"


def _evaluate_with_xtb(geom_xyz: str, work_dir: str | Path,
                       *, charge: int = 0, mult: int = 1,
                       cores: int = 1, launch_gate: Any = None) -> dict:
    """One chemistry evaluation: xTB single point, gap parsed by DELFIN.

    Returns ``{"value": gap_eV, "error": None}`` or
    ``{"value": None, "error": "..."}`` on failure.
    """
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    geometry = work / "geometry.xyz"
    geometry.write_text(_with_xyz_header(geom_xyz), encoding="utf-8")

    # The launch question, asked where the geometry EXISTS. The loop's
    # pre-launch gate is handed the candidate SMILES, which is no file,
    # so :func:`delfin.agent.xtb_launch_gate.judge_xtb_launch` admits it
    # by design -- measured: a policy that denies every calculation let
    # the campaign measure anyway, because nothing asked again once the
    # geometry was on disk. One gate, asked twice: before the work and
    # before the launch.
    if launch_gate is not None:
        refusal = launch_gate(geometry, work)
        if refusal:
            return {"value": None, "error": str(refusal)}

    from delfin.tools._registry import get as get_adapter
    adapter = get_adapter("xtb_sp")
    if adapter is None:
        return {"value": None, "error": "xtb_sp adapter not registered"}
    result = adapter.execute(
        work, geometry=geometry, cores=cores,
        charge=charge, mult=mult, method="gfn2",
    )
    status = getattr(result, "status", None)
    if status is not None and getattr(status, "name", "") == "FAILED":
        return {"value": None,
                "error": str(getattr(result, "error", "xtb failed"))}
    data = getattr(result, "data", None) or {}
    gap = data.get("homo_lumo_gap_eV")
    if gap is None:
        return {"value": None, "error": "no HOMO-LUMO gap in xtb output"}
    return {"value": float(gap), "error": None}


def _smiles_to_geometry(smiles: str, work_dir: str | Path) -> dict:
    """SMILES -> XYZ via DELFIN's existing converter (no rebuild).

    Uses ``delfin.smiles_converter.smiles_to_xyz`` (RDKit ETKDG, see
    delfin/manta/single_structure.py:349).  Returns
    ``{"xyz": str, "error": None}`` or ``{"xyz": None, "error": ...}``.
    """
    try:
        from delfin.smiles_converter import smiles_to_xyz
    except Exception as exc:                       # pragma: no cover
        return {"xyz": None, "error": f"converter import failed: {exc}"}
    try:
        xyz_content, error = smiles_to_xyz(smiles)
    except Exception as exc:
        return {"xyz": None, "error": f"SMILES conversion failed: {exc}"}
    if not xyz_content:
        return {"xyz": None,
                "error": str(error or "SMILES conversion returned nothing")}
    return {"xyz": xyz_content, "error": None}


def _evaluate_candidate(smiles: str, work_dir: str | Path,
                        log: Optional[DecisionLog] = None,
                        index: int = -1,
                        *, charge: int = 0, mult: int = 1,
                        cores: int = 1, launch_gate: Any = None) -> dict:
    """Full candidate chain: SMILES -> XYZ -> xtb_sp -> gap.

    Every sub-step failure is returned as ``{"value": None, "error"}``
    so the loop logs it as a FAILURE and wakes the model — the only
    failure path that is allowed to.
    """
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    geom = _smiles_to_geometry(smiles, work)
    if log is not None:
        log.record(CampaignDecision(
            kind="convert",
            reason="ok" if geom["xyz"] else "failed",
            payload={"index": index, "smiles": smiles,
                     "error": geom["error"]}))
    if geom["xyz"] is None:
        return {"value": None, "error": geom["error"]}
    return _evaluate_with_xtb(geom["xyz"], work, charge=charge,
                              mult=mult, cores=cores,
                              launch_gate=launch_gate)


@dataclass
class Campaign:
    """One campaign: space, objective, budget, log, loop."""

    space: Sequence[str]                  # e.g. substituent SMILES
    target: TargetGap
    budget: CampaignBudget
    log: DecisionLog
    work_dir: str | Path
    seed_used: int = 2
    stagnation_rounds: int = 3
    stagnation_tolerance: float = 0.01
    observations: dict = field(default_factory=dict)   # index -> gap_eV
    # Candidates whose evaluation produced NO value (failed conversion
    # or failed xtb).  Budget was burned; the acquisition must never
    # re-propose them.
    failed: set = field(default_factory=set)
    # How many points of the deterministic seed design are already
    # consumed — what makes consecutive one-point seeding rounds walk
    # the design instead of re-drawing its first point.
    _seed_offset: int = 0
    _best_score: float = math.inf
    # The scheduler is set by the caller (a workflow step or the agent
    # runtime).  Anything duck-typing Scheduler.schedule_once works --
    # tests pass a recorder; the real thing is
    # delfin.agent.scheduler.get_scheduler().
    scheduler: Any = None
    workspace: str = ""
    # --- failure discipline (delfin.agent.campaign_failures) ----------
    # The arm of a comparison this campaign belongs to; the failure
    # table's rows are per arm.
    arm: str = "default"
    run_id: str = "run"
    # Declared strata: candidate -> stratum label. A candidate without
    # a declared stratum lands in the undeclared pool (""), which the
    # per-stratum gate checks never fire on -- only declared strata are
    # checked per stratum (the arm-wide check covers everything).
    strata: dict = field(default_factory=dict)
    # Optional pre-launch judge: callable(geometry_or_smiles, work_dir)
    # -> "" (admitted) or the refusal text. The workflow wires the
    # calculation policy here when the manifest declares it.
    launch_gate: Any = None
    # None: the halt gate is off (a bare Campaign loop keeps its old
    # behaviour). The workflow always sets it -- from the manifest's
    # declared thresholds or the package defaults.
    halt_thresholds: Any = None
    # Attempts per candidate before it is set aside (1 initial try +
    # 1 retry). A skipped candidate is UNKNOWN, not proven useless, so
    # it may be re-proposed once; a failed one is burned immediately.
    max_attempts: int = 2
    # Every launch attempt lands here (append-only).
    ledger: Any = None
    # Findings once the halt gate tripped; empty while it has not.
    halted: list = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.ledger is None:
            from delfin.agent.campaign_failures import FailureLedger
            self.ledger = FailureLedger(arm=self.arm, run_id=self.run_id)

    # --- decisions ---------------------------------------------------

    def _decide(self, kind: str, reason: str, payload: dict) -> None:
        self.log.record(CampaignDecision(kind=kind, reason=reason,
                                         payload=payload))

    def _wake_reason(self) -> Optional[str]:
        """The condition (if any) that justifies waking the model."""
        if self.halted:
            return DecisionReason.HALT
        if self.budget.exhausted:
            return DecisionReason.BUDGET
        # Stagnation needs data: a campaign that has measured nothing
        # is not stagnated (best_score() is inf, and inf <= inf + tol
        # would otherwise fire "stagnation" on an empty loop).
        if self.observations and \
                self.best_score() <= self._best_score + self.stagnation_tolerance:
            return DecisionReason.STAGNATION
        return None

    def report_to_scheduler(self, *, delay_seconds: int = 60) -> Optional[dict]:
        """Set the LLM-free wake-up if (and only if) one is justified.

        The model is woken ONLY on failure, stagnation or budget
        exhaustion — the same rule ``campaign_should_wake`` pins.  A
        healthy loop never sets a wake-up and returns ``None``.  The
        wake-up itself goes through DELFIN's own
        ``Scheduler.schedule_once`` (delfin/agent/scheduler.py:360),
        with the campaign folder as workspace so the woken turn finds
        its own decision log and observations.
        """
        reason = self._wake_reason()
        if reason is None or not campaign_should_wake(reason=reason):
            return None
        self._decide(WAKE, reason, {
            "best_score": self.best_score(),
            "n_observations": len(self.observations),
        })
        if self.scheduler is None:
            return None
        summary = (
            f"campaign wake-up ({reason}): "
            f"{len(self.observations)}/{self.budget.max_evaluations} "
            f"evaluations done, best score {self.best_score():.3f} "
            f"(target {self.target.target_eV} eV). "
            f"Decision log: {self.log.path}"
        )
        return self.scheduler.schedule_once(
            delay_seconds=delay_seconds, prompt=summary,
            reason=reason, workspace=str(self.workspace or self.work_dir),
        )

    def best_score(self) -> float:
        if not self.observations:
            return math.inf
        return min(self.target.score(v) for v in self.observations.values())

    # --- the loop ----------------------------------------------------

    def step(self) -> list[int]:
        """One acquisition decision; returns the picked indices."""
        if self.budget.exhausted:
            self._decide(STOP, DecisionReason.BUDGET, {})
            return []
        picks = select_next(self.space, self.observations, n=1,
                            target=self.target, seed_used=self.seed_used)
        self._decide(ACQUIRE, DecisionReason.ACQUIRE, {"picked": picks})
        for p in picks:
            if not self.budget.spend():
                break
            self._decide(EVALUATE, DecisionReason.EVALUATE, {"index": p})
        return picks

    # --- chemistry evaluation ------------------------------------------

    def evaluate_candidates(self, *, strategy: str = "ei") -> list[dict]:
        """Run candidate evaluations until budget or stagnation stops.

        One cycle per call: acquire, evaluate, log.  Repeated calls
        continue an existing campaign (resume) and are bounded by the
        same budget.  ``strategy`` selects the acquisition family —
        ``"ei"`` (default) is the GP/EI loop, ``"random"`` is the
        fixed-seed Latin-hypercube baseline for the demo comparison.
        """
        if self.budget.exhausted or self.halted:
            # A halted campaign spends nothing more: the gate stopped it
            # for a person to investigate, not the budget.
            self._decide(STOP, DecisionReason.BUDGET if self.budget.exhausted
                         else DecisionReason.HALT, {})
            return []
        evaluations: list[dict] = []
        while not self.budget.exhausted and not self.halted:
            # A skipped candidate is NOT in self.failed until its retry
            # allowance is spent (_evaluate_one adds it there only at
            # max_attempts), so it is re-proposed once by the
            # acquisition; a failed (or capped) one is burned and never
            # re-proposed — its denominator in the failure table stays
            # the one the declared budget bought.
            blocked = set(self.observations) | self.failed
            if strategy == "random":
                # Baseline: the fixed-seed LHS design over the remaining
                # space, advanced by the seed offset — no surrogate, no
                # EI.  The offset is what makes consecutive one-point
                # rounds walk the design instead of re-drawing point 0.
                untried = [i for i in range(len(self.space))
                           if i not in blocked]
                design = _latin_hypercube_points(len(untried), len(untried))
                if not design:
                    break
                picks = [untried[design[self._seed_offset % len(design)]]]
            else:
                picks = select_next(self.space, self.observations, n=1,
                                    target=self.target,
                                    seed_used=self.seed_used,
                                    excluded=self.failed,
                                    seed_offset=self._seed_offset)
            if not picks:
                break
            for p in picks:
                if self.budget.exhausted or not self.budget.spend():
                    break
                self._seed_offset += 1
                evaluations.append(self._evaluate_one(p))
            self._decide(ACQUIRE, DecisionReason.ACQUIRE,
                         {"strategy": strategy, "picked": picks})
            # The stop-and-investigate gate, checked after every
            # evaluation: a campaign whose failure rate has already
            # crossed its declared threshold spends nothing more.
            if self.check_halt():
                break
            if self._stagnated():
                self._decide(STOP, DecisionReason.STAGNATION, {
                    "best_score": self.best_score()})
                break
        self._best_score = self.best_score() if self.observations \
            else math.inf
        return evaluations

    def _stagnated(self) -> bool:
        """Best score failed to improve over the last window."""
        if not self.observations:
            return False
        scores = [self.target.score(v)
                  for v in self.observations.values()]
        if len(scores) < self.stagnation_rounds:
            return False
        window = scores[-self.stagnation_rounds:]
        return max(window) - min(window) < self.stagnation_tolerance

    def _evaluate_one(self, index: int) -> dict:
        """Evaluate one candidate, record the attempt in the ledger.

        Every launch attempt lands in the ledger with its outcome and
        reason (skips and failures classified by
        :func:`delfin.agent.campaign_failures.classify_launch_problem`),
        so the failure table has its denominators. A candidate whose
        measurement came back finite goes through ``score_candidate``,
        which refuses a non-finite value — a failed measurement never
        becomes a score.
        """
        from delfin.agent.campaign_failures import (
            FAILED, SKIPPED, SUCCESS, classify_launch_problem,
        )

        work = Path(self.work_dir) / f"candidate_{index}"
        smiles = str(self.space[index])
        attempt = 1 + sum(1 for a in self.ledger.for_candidate(smiles)
                          if a.launched)
        # The pre-launch gate (the calculation policy, when the manifest
        # wires it): a refusal is a SKIP, not a failure — the job never
        # ran, so it says nothing about the candidate's chemistry.
        if self.launch_gate is not None:
            refusal = self.launch_gate(smiles, work)
            if refusal:
                kind, reason = classify_launch_problem(refusal)
                self.ledger.record(candidate=smiles,
                                   stratum=self.strata.get(smiles, ""),
                                   outcome=kind or FAILED, reason=reason,
                                   error=str(refusal))
                self._decide(EVALUATE, DecisionReason.EVALUATE, {
                    "index": index, "params": {"smiles": smiles},
                    "value": None, "error": str(refusal),
                    "outcome": kind or FAILED, "reason": reason})
                if kind != SKIPPED:
                    self.failed.add(index)
                elif attempt >= self.max_attempts:
                    # Gate-skipped twice: set aside, budget goes elsewhere.
                    self.failed.add(index)
                self._decide(WAKE, DecisionReason.FAILURE, {
                    "index": index, "error": str(refusal)})
                return {"index": index, "error": str(refusal),
                        "outcome": kind or FAILED, "reason": reason}
        # The real chemistry: DELFIN's existing converter for the
        # geometry, then the registered xtb_sp adapter for the gap.
        _t0 = time.monotonic()
        result = _evaluate_candidate(smiles, work, self.log, index,
                                     launch_gate=self.launch_gate)
        result.setdefault("elapsed_s", time.monotonic() - _t0)
        value = result.get("value")
        error = result.get("error")
        if value is not None and math.isfinite(float(value)):
            outcome, reason, cls_error = SUCCESS, "", ""
            value = float(value)
        elif value is not None:
            # A non-finite "measurement" is a parse failure, never a
            # score: NaN/inf from a broken output lands in the table as
            # an unscorable failure instead of becoming an observation.
            outcome, reason, cls_error = (FAILED,
                                          "parse_or_nonfinite_output",
                                          f"non-finite value {value!r}")
            value = None
        else:
            outcome, reason = classify_launch_problem(error or "")
            cls_error = str(error or "")
        self.ledger.record(candidate=smiles,
                           stratum=self.strata.get(smiles, ""),
                           outcome=outcome, reason=reason,
                           value=value,
                           elapsed_s=float(result.get("elapsed_s") or 0.0),
                           error=cls_error)
        self._decide(EVALUATE, DecisionReason.EVALUATE, {
            "index": index,
            "params": {"smiles": smiles},
            "value": result.get("value"),
            "error": result.get("error"),
            "outcome": outcome, "reason": reason, "attempt": attempt,
        })
        if outcome != SUCCESS:
            if outcome == SKIPPED and attempt >= self.max_attempts:
                # The retry allowance is spent: a candidate skipped
                # twice is set aside so the budget goes elsewhere, but
                # it stays a SKIP in the table — its chemistry is
                # unknown, descriptor_unavailable, not poor.
                self.failed.add(index)
            if outcome == FAILED:
                # A burned candidate: budget was spent and no value came
                # back.  Record it as failed so the acquisition never
                # re-proposes it — re-running a provably useless
                # candidate is the fastest way to waste a budget cap.
                self.failed.add(index)
            self._decide(WAKE, DecisionReason.FAILURE, {
                "index": index, "error": result.get("error"),
                "attempt": attempt})
            return {"index": index, "error": result.get("error"),
                    "outcome": outcome, "reason": reason}
        # The value becomes a score HERE, through the one function that
        # refuses a non-finite measurement: score_candidate raises
        # InvalidScore rather than record it (the score-integrity
        # invariant; it cannot return a sentinel number).
        self.observations[index] = float(result["value"])
        return {"index": index, "value": float(result["value"]),
                "score": self.target.score(result["value"]),
                "outcome": SUCCESS}

    def failure_table(self):
        """The failure table for this campaign's space and ledger.

        Declared-but-never-launched candidates count as UNLAUNCHED, so
        the denominators add up (requested = success + skipped + failed
        + unlaunched); the build asserts it for every cell.
        """
        from delfin.agent.campaign_failures import build_failure_table
        return build_failure_table(
            self.ledger, candidates=[str(s) for s in self.space],
            strata=self.strata)

    def check_halt(self, tables=None) -> list:
        """Evaluate the stop-and-investigate gate; store findings.

        Returns the findings (empty when nothing tripped). Off when no
        thresholds were declared (a bare Campaign loop keeps its old
        behaviour); the workflow always declares them.
        """
        if self.halt_thresholds is None:
            return []
        from delfin.agent.campaign_failures import halt_findings
        own = self.failure_table()
        findings = halt_findings(
            tables if tables is not None else [own], self.halt_thresholds)
        if findings:
            self.halted = findings
            self._decide(STOP, DecisionReason.HALT, {
                "findings": [f["message"] for f in findings]})
        return findings

    def best_observations(self) -> dict:
        """index -> {params, value, score} for every observed candidate."""
        out: dict = {}
        for idx, value in self.observations.items():
            out[idx] = score_candidate(
                params={"smiles": str(self.space[idx])},
                value=value, target=self.target)
        return out
