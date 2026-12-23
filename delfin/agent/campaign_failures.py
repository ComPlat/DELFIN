"""The failure ledger, the failure table, and the stop-and-investigate gate.

A campaign that loses a fifth of its measurements to infrastructure
failures is not "a campaign whose molecules are bad" — it is a broken
run, and a map drawn from the survivors is a map of the failures. This
module makes that visible and makes it stop the run.

Three pieces, in the order a caller meets them:

``FailureLedger``
    One record per launch attempt: which arm, which run, which declared
    stratum, what happened (SUCCESS / SKIPPED / FAILED) and, on a skip or
    failure, WHY — the skip reasons (policy denial, executable
    unavailable, resource refusal) and the failure reasons (timeout,
    electronic or geometry non-convergence, invalid geometry or
    connectivity, parsing or non-finite output) are counted SEPARATELY,
    because they point at different repairs. A retry of a candidate is a
    second attempt record; a candidate whose retry then succeeded is a
    RECOVERED measurement, which is counted too — quietly re-running
    until something passes hides the same failure.

``FailureTable``
    The per-arm, per-run, per-declared-stratum rollup with DENOMINATORS:
    molecules requested, jobs launched, success, skipped, failed, plus
    the reason breakdowns, partial-ensemble flags, retries, recovered
    measurements, final unscorable candidates and consumed compute. The
    construction enforces the bookkeeping identity
    ``requested == success + skipped + failed + unlaunched`` — a table
    whose parts do not add up is refused, not reported.

``halt_findings`` + ``HaltThresholds``
    The stop-and-investigate gate. Pre-declared in the campaign manifest
    and enforced here: more than ``max_unscorable_fraction`` (default
    20 %) final unscorable candidates in any arm or in any sufficiently
    populated declared stratum, or more than ``max_arm_difference``
    (default 10 percentage points) difference of that rate BETWEEN arms,
    halts the campaign and names the threshold that tripped. THESE ARE
    OPERATIONAL THRESHOLDS, NOT SCIENTIFIC CONSTANTS: what they encode
    is "below this data density the comparison cannot be trusted", and
    the manifest carries the numbers so a person sets them per campaign.
    The gate FAILS CLOSED: thresholds that do not parse refuse the run
    instead of defaulting to "clean".

Descriptor unavailable
    A candidate whose measurement failed so that it cannot be binned in
    the descriptor space is recorded under ``DESCRIPTOR_UNAVAILABLE`` as
    its own outcome. It is NOT reported as a chemically poor cell: "not
    measured" and "measured and bad" are different answers, and silently
    dropping the first is how a broken instrument gets published as
    chemistry.

The score-integrity invariant
    ``check_score_trace`` asserts where the score enters the archive: a
    scored candidate must have a SUCCESS attempt in the ledger and a
    finite value. A failed or skipped measurement that became a score
    invalidates the affected comparison, so it raises rather than
    archiving.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping, Optional, Sequence

__all__ = [
    "DESCRIPTOR_UNAVAILABLE",
    "FAILURE_REASONS",
    "FAILURE_REASONS_BY_NAME",
    "HaltThresholds",
    "InvalidScore",
    "SKIP_REASONS",
    "SKIP_REASONS_BY_NAME",
    "SUCCESS", "SKIPPED", "FAILED", "UNLAUNCHED",
    "Attempt",
    "BookkeepingError",
    "FailureLedger",
    "FailureTable",
    "ThresholdError",
    "build_failure_table",
    "calc_policy_gate",
    "classify_launch_problem",
    "check_score_trace",
    "halt_findings",
    "table_from_dict",
]

# ---------------------------------------------------------------------------
# outcomes and reason vocabularies (closed sets, so a table cannot invent a
# bucket and an operator can state exactly what each column means)
# ---------------------------------------------------------------------------

#: A launch that produced a finite measurement.
SUCCESS = "success"
#: The launch never started because of why-we-could-not-run reasons.
SKIPPED = "skipped"
#: The launch ran and produced no measurement.
FAILED = "failed"
#: Declared in the manifest, never launched (the budget or the
#: acquisition never proposed it). Kept in its own bucket: these
#: candidates carry NO evidence about their chemistry at all.
UNLAUNCHED = "unlaunched"

#: Skip reasons — infrastructure refused to run the job.
POLICY_DENIAL = "policy_denial"
EXECUTABLE_UNAVAILABLE = "executable_unavailable"
RESOURCE_REFUSAL = "resource_refusal"
SKIP_REASONS: tuple[str, ...] = (
    POLICY_DENIAL, EXECUTABLE_UNAVAILABLE, RESOURCE_REFUSAL,
)

#: Failure reasons — the job ran and did not produce a measurement.
TIMEOUT = "timeout"
NON_CONVERGENCE = "non_convergence"          # electronic or geometry
INVALID_GEOMETRY = "invalid_geometry"        # geometry or connectivity
PARSE_NONFINITE = "parse_or_nonfinite_output"
FAILURE_REASONS: tuple[str, ...] = (
    TIMEOUT, NON_CONVERGENCE, INVALID_GEOMETRY, PARSE_NONFINITE,
)

#: The outcome a failed-to-measure candidate carries in the descriptor
#: space: its cell is unknown, NOT poor. Recorded per candidate in the
#: table; a table row never counts these under a quality ranking.
DESCRIPTOR_UNAVAILABLE = "descriptor_unavailable"

#: Names a reader of the table can bind each bucket to.
SKIP_REASONS_BY_NAME: Mapping[str, str] = {
    POLICY_DENIAL: "the calculation policy refused the launch",
    EXECUTABLE_UNAVAILABLE: "the measurement executable was not available",
    RESOURCE_REFUSAL: "the host refused the resources asked for",
}
FAILURE_REASONS_BY_NAME: Mapping[str, str] = {
    TIMEOUT: "the run hit its wall-time bound",
    NON_CONVERGENCE: "SCF or geometry optimization did not converge",
    INVALID_GEOMETRY: "geometry build or connectivity was invalid",
    PARSE_NONFINITE: "output could not be parsed or was non-finite",
}


def classify_launch_problem(text: str) -> tuple[str, str]:
    """Map an error message onto ``(kind, reason)``.

    ``kind`` is ``""`` when nothing matches — an unrecognised problem is
    counted as a FAILURE, never as a skip, and never dropped: an
    unclassified failure still halts a campaign that accumulates them,
    while an unclassified skip would hide it from the gate.
    """
    low = (text or "").lower()
    # Skips first: they mean the job did not run.
    if "not found on path" in low or "command not found" in low \
            or "not registered" in low or "not installed" in low:
        return SKIPPED, EXECUTABLE_UNAVAILABLE
    if "policy" in low or "not admitted" in low or "refused by" in low:
        if any(w in low for w in ("memory", "core", "cpu", "wall",
                                   "queue", "too large", "resources")):
            return SKIPPED, RESOURCE_REFUSAL
        return SKIPPED, POLICY_DENIAL
    if "resource" in low or "out of memory" in low or "oom" in low:
        return SKIPPED, RESOURCE_REFUSAL
    # Failures: the job ran.
    if "timeout" in low or "timed out" in low:
        return FAILED, TIMEOUT
    if "converg" in low or "scf" in low:
        return FAILED, NON_CONVERGENCE
    if "geometry" in low or "convert" in low or "smiles" in low \
            or "connect" in low or "embed" in low:
        return FAILED, INVALID_GEOMETRY
    if "parse" in low or "non-finite" in low or "nan" in low \
            or "inf" in low or "no homo-lumo" in low:
        return FAILED, PARSE_NONFINITE
    return FAILED, PARSE_NONFINITE   # fail closed: never silently a skip


# ---------------------------------------------------------------------------
# thresholds
# ---------------------------------------------------------------------------

class ThresholdError(ValueError):
    """The manifest's halt thresholds could not be read — the run refuses."""


@dataclass(frozen=True)
class HaltThresholds:
    """Pre-declared stop-and-investigate thresholds.

    OPERATIONAL, NOT SCIENTIFIC: ``max_unscorable_fraction`` says below
    what data density the campaign stops trusting itself; nothing about
    chemistry makes 0.20 the number, the manifest declares it. Defaults
    here are the package default, not a physical constant.
    """

    #: >20 % final unscorable candidates in any arm or populated stratum.
    max_unscorable_fraction: float = 0.20
    #: >10 percentage points difference of that rate BETWEEN arms.
    max_arm_difference: float = 0.10
    #: A stratum counts for the per-stratum / between-arm checks only at
    #: least this many launched candidates (an otherwise-empty stratum's
    #: 1-in-1 failure rate would halt every campaign).
    min_population: int = 10

    @classmethod
    def from_manifest(cls, data: Optional[Mapping]) -> "HaltThresholds":
        """Read the ``halt_thresholds`` block; refuse anything malformed.

        Fail closed: an unparseable threshold block is a
        :class:`ThresholdError` (the run refuses to start without a
        working gate), never a silent fall-back to the defaults.
        """
        if data is None:
            return cls()
        if not isinstance(data, Mapping):
            raise ThresholdError(
                "halt_thresholds must be a mapping of threshold -> number")
        known = {"max_unscorable_fraction", "max_arm_difference",
                 "min_population"}
        unknown = set(data) - known
        if unknown:
            raise ThresholdError(
                f"unknown halt threshold keys: {sorted(unknown)}; "
                f"choose from {sorted(known)}")
        try:
            t = cls(
                max_unscorable_fraction=float(
                    data.get("max_unscorable_fraction",
                             cls.max_unscorable_fraction)),
                max_arm_difference=float(
                    data.get("max_arm_difference",
                             cls.max_arm_difference)),
                min_population=int(data.get("min_population",
                                            cls.min_population)),
            )
        except (TypeError, ValueError) as exc:
            raise ThresholdError(f"halt_thresholds: {exc}") from exc
        for name in ("max_unscorable_fraction", "max_arm_difference"):
            v = getattr(t, name)
            if not math.isfinite(v) or not 0.0 < v <= 1.0:
                raise ThresholdError(
                    f"{name} must be a finite fraction in (0, 1], got {v!r}")
        if t.min_population < 1:
            raise ThresholdError(
                f"min_population must be >= 1, got {t.min_population}")
        return t


# ---------------------------------------------------------------------------
# the ledger
# ---------------------------------------------------------------------------

@dataclass
class Attempt:
    """One launch attempt of one candidate."""

    candidate: str
    arm: str
    run_id: str
    stratum: str
    launched: bool                    # False: declared, never launched
    outcome: str = UNLAUNCHED         # SUCCESS / SKIPPED / FAILED / UNLAUNCHED
    reason: str = ""                  # a skip or failure reason, or ""
    value: Optional[float] = None     # the measurement, on SUCCESS
    elapsed_s: float = 0.0
    error: str = ""

    def as_dict(self) -> dict:
        return {"candidate": self.candidate, "arm": self.arm,
                "run": self.run_id, "stratum": self.stratum,
                "launched": self.launched, "outcome": self.outcome,
                "reason": self.reason, "value": self.value,
                "elapsed_s": self.elapsed_s, "error": self.error}


class FailureLedger:
    """Append-only record of every attempt, keyed by candidate.

    The campaign loop writes one :class:`Attempt` per launch (and one
    ``UNLAUNCHED`` placeholder per declared-but-never-proposed candidate
    when the table is built); nothing else mutates it.
    """

    def __init__(self, *, arm: str = "default", run_id: str = "run") -> None:
        self.arm = arm
        self.run_id = run_id
        self.attempts: list[Attempt] = []

    # -- writing -------------------------------------------------------
    def record(self, *, candidate: str, stratum: str, outcome: str,
               launched: bool = True, reason: str = "",
               value: Optional[float] = None, elapsed_s: float = 0.0,
               error: str = "") -> Attempt:
        if outcome not in (SUCCESS, SKIPPED, FAILED):
            raise ValueError(
                f"attempt outcome must be success/skipped/failed, "
                f"got {outcome!r}")
        if outcome == SUCCESS and not (value is not None
                                       and math.isfinite(value)):
            # A SUCCESS with a non-finite value is the score-integrity
            # defect at its earliest point: refuse it HERE, where the
            # measurement is still raw, not at the archive.
            raise InvalidScore(
                f"candidate {candidate!r}: a SUCCESS attempt must carry a "
                f"finite value, got {value!r}")
        a = Attempt(candidate=candidate, arm=self.arm, run_id=self.run_id,
                    stratum=stratum, launched=launched, outcome=outcome,
                    reason=reason, value=value, elapsed_s=float(elapsed_s),
                    error=error)
        self.attempts.append(a)
        return a

    # -- reading -------------------------------------------------------
    def for_candidate(self, candidate: str) -> list[Attempt]:
        return [a for a in self.attempts if a.candidate == candidate]

    def final_outcome(self, candidate: str) -> str:
        """The candidate's evidence class: success > failed > skipped >
        unlaunched. A candidate that failed once and was skipped later is
        still a FAILURE — the failure is the stronger claim about the run.
        """
        attempts = self.for_candidate(candidate)
        if not attempts:
            return UNLAUNCHED
        outcomes = {a.outcome for a in attempts if a.launched}
        if SUCCESS in outcomes:
            return SUCCESS
        if FAILED in outcomes:
            return FAILED
        if SKIPPED in outcomes:
            return SKIPPED
        return UNLAUNCHED

    def succeeded(self, candidate: str) -> bool:
        return self.final_outcome(candidate) == SUCCESS

    def consumed_seconds(self) -> float:
        return sum(a.elapsed_s for a in self.attempts)


class InvalidScore(RuntimeError):
    """A score entered the archive without a successful measurement behind
    it — the affected comparison is invalid. Raised where the score is
    archived (see :func:`check_score_trace`), and by the ledger itself
    when a SUCCESS is recorded with a non-finite value."""


def check_score_trace(ledger: FailureLedger, candidate: str,
                      value: Optional[float]) -> None:
    """Assert the score-integrity invariant for one archived score.

    Called by the product path at the archive boundary, before the
    campaign summary is written: every entry of ``observations`` passes
    through here. A candidate that is scored must have a SUCCESS attempt
    and a finite value; anything else raises :class:`InvalidScore`,
    because a failed or skipped measurement that became a score
    invalidates the affected comparison — a number whose source failed
    is not a low number, it is no number.
    """
    if value is None or not math.isfinite(value):
        raise InvalidScore(
            f"candidate {candidate!r}: scored with non-finite value "
            f"{value!r}; a failed or skipped measurement became a score "
            f"and invalidates the affected comparison")
    if not any(a.launched and a.outcome == SUCCESS and a.value is not None
               and math.isfinite(a.value)
               for a in ledger.for_candidate(candidate)):
        raise InvalidScore(
            f"candidate {candidate!r}: scored but the ledger records no "
            f"successful measurement for it "
            f"(final outcome: {ledger.final_outcome(candidate)}); the "
            f"comparison it enters is invalid")


# ---------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------

class BookkeepingError(RuntimeError):
    """The table's denominators do not add up — refused, not reported."""


@dataclass
class Cell:
    """One (arm, run, stratum) cell of the failure table."""

    arm: str
    run_id: str
    stratum: str
    requested: int = 0
    launched: int = 0                 # jobs launched (attempt records)
    success: int = 0
    skipped: int = 0
    failed: int = 0
    unlaunched: int = 0
    skip_reasons: dict = field(default_factory=dict)
    failure_reasons: dict = field(default_factory=dict)
    retries: int = 0                  # attempts beyond the first
    recovered: int = 0                # failed/skipped first, success later
    descriptor_unavailable: int = 0   # final unscorable (failed+skipped)
    consumed_s: float = 0.0

    @property
    def attempted(self) -> int:
        return self.success + self.skipped + self.failed

    @property
    def unscorable_fraction(self) -> Optional[float]:
        """Final unscorable share OF ATTEMPTED candidates; None when
        nothing was attempted (no denominator, not a zero rate)."""
        if self.attempted == 0:
            return None
        return self.descriptor_unavailable / self.attempted

    @property
    def partial_ensemble(self) -> bool:
        """True when the cell did not fully measure what it requested —
        the ensemble behind this cell is partial, so anything computed
        from it covers a subset of the declared population."""
        return (self.descriptor_unavailable + self.unlaunched) > 0

    def as_dict(self) -> dict:
        return {
            "arm": self.arm, "run": self.run_id, "stratum": self.stratum,
            "requested": self.requested, "launched": self.launched,
            "success": self.success, "skipped": self.skipped,
            "failed": self.failed, "unlaunched": self.unlaunched,
            "skip_reasons": dict(self.skip_reasons),
            "failure_reasons": dict(self.failure_reasons),
            "retries": self.retries, "recovered": self.recovered,
            "descriptor_unavailable": self.descriptor_unavailable,
            "unscorable_fraction": self.unscorable_fraction,
            "partial_ensemble": self.partial_ensemble,
            "consumed_s": self.consumed_s,
        }


@dataclass
class FailureTable:
    """The per-arm, per-run, per-stratum rollup with denominators."""

    arm: str
    run_id: str
    requested: int
    cells: list  # list[Cell], incl. a cell per declared stratum
    overall: Cell
    consumed_s: float
    #: How many entries of the declared space named a candidate that was
    #: already declared. The rollup counts each candidate ONCE (the ledger
    #: is keyed by candidate, so a repeated entry has no evidence of its
    #: own), and this says how many entries were folded in -- a duplicate
    #: used to double that candidate's launches, successes and seconds
    #: while the bookkeeping identity still held.
    duplicate_candidates: int = 0

    def as_dict(self) -> dict:
        return {"arm": self.arm, "run": self.run_id,
                "requested": self.requested,
                "cells": [c.as_dict() for c in self.cells],
                "overall": self.overall.as_dict(),
                "consumed_s": self.consumed_s,
                "duplicate_candidates": self.duplicate_candidates}

    @property
    def unscorable_fraction(self) -> Optional[float]:
        return self.overall.unscorable_fraction


def _cell_from_dict(d: Mapping) -> Cell:
    known = {f for f in Cell.__dataclass_fields__}
    d = dict(d)
    if "run" in d and "run_id" not in d:
        d["run_id"] = d.pop("run")       # as_dict's short key
    unknown = set(d) - known - {"unscorable_fraction", "partial_ensemble"}
    if unknown:
        raise ThresholdError(f"failure table cell: unknown keys {sorted(unknown)}")
    return Cell(**{k: v for k, v in d.items() if k in known})


def table_from_dict(d: Mapping) -> FailureTable:
    """Rebuild a table from :meth:`FailureTable.as_dict` output.

    Used by the second arm of a comparison (the demo report) to re-read
    the first arm's table from its summary. Revalidates the bookkeeping
    identity on the way in: a stored table that no longer adds up is
    refused rather than trusted.
    """
    try:
        t = FailureTable(arm=str(d["arm"]), run_id=str(d["run"]),
                         requested=int(d["requested"]),
                         cells=[_cell_from_dict(c) for c in d["cells"]],
                         overall=_cell_from_dict(d["overall"]),
                         consumed_s=float(d["consumed_s"]),
                         duplicate_candidates=int(
                             d.get("duplicate_candidates", 0)))
    except (KeyError, TypeError, ValueError) as exc:
        raise ThresholdError(f"failure table could not be read back: {exc}"
                             ) from exc
    _assert_identity(t.overall)
    for c in t.cells:
        _assert_identity(c)
    return t


def _assert_identity(cell: Cell) -> None:
    if cell.requested != cell.success + cell.skipped + cell.failed \
            + cell.unlaunched:
        raise BookkeepingError(
            f"failure table cell arm={cell.arm!r} stratum={cell.stratum!r}"
            f": requested={cell.requested} != success+skipped+failed+"
            f"unlaunched={cell.success + cell.skipped + cell.failed}"
            f" + {cell.unlaunched}")


def build_failure_table(ledger: FailureLedger, *,
                        candidates: Sequence[str],
                        strata: Mapping[str, str],
                        ) -> FailureTable:
    """Roll the ledger up into the failure table for one arm and run.

    ``candidates`` is the DECLARED population (the campaign space): every
    candidate not in the ledger counts as UNLAUNCHED, which is what makes
    ``requested == success + skipped + failed + unlaunched`` hold by
    construction — and the construction asserts it for every cell.
    """
    by_stratum: dict[str, Cell] = {}
    overall = Cell(arm=ledger.arm, run_id=ledger.run_id, stratum="")
    consumed = 0.0

    def cell_for(s: str) -> Cell:
        if s not in by_stratum:
            by_stratum[s] = Cell(arm=ledger.arm, run_id=ledger.run_id,
                                 stratum=s)
        return by_stratum[s]

    # Per-candidate final class drives the bucket counts, so a retried
    # candidate is counted ONCE (by its final evidence), while attempts
    # drive launched/retries/consumed.
    attempted_candidates: set[str] = set()
    # Each DECLARED candidate once: the ledger is keyed by candidate, so a
    # space that names one twice handed the same attempts out twice and
    # doubled its launches, successes and seconds (the identity held, so
    # nothing caught it). The duplicates are counted and reported.
    declared: list[str] = []
    seen_declared: set[str] = set()
    duplicate_candidates = 0
    for entry in candidates:
        if entry in seen_declared:
            duplicate_candidates += 1
            continue
        seen_declared.add(entry)
        declared.append(entry)
    for cand in declared:
        attempts = ledger.for_candidate(cand)
        strat = str(strata.get(cand, ""))
        cell = cell_for(strat)
        cell.requested += 1
        overall.requested += 1
        launched = [a for a in attempts if a.launched]
        cell.launched += len(launched)
        overall.launched += len(launched)
        consumed += sum(a.elapsed_s for a in attempts)
        if len(launched) > 1:
            cell.retries += len(launched) - 1
            overall.retries += len(launched) - 1
        if any(a.outcome in (FAILED, SKIPPED) for a in launched) \
                and any(a.outcome == SUCCESS for a in launched):
            cell.recovered += 1
            overall.recovered += 1
        final = ledger.final_outcome(cand)
        if final == UNLAUNCHED:
            cell.unlaunched += 1
            overall.unlaunched += 1
            continue
        attempted_candidates.add(cand)
        # The reason breakdown counts each attempted candidate ONCE, under
        # the reason of the LAST attempt carrying its final class — a
        # candidate retried three times with the same cause is one
        # failure with that cause, not three.
        if final == SUCCESS:
            cell.success += 1
            overall.success += 1
        else:
            last = next(a for a in reversed(launched)
                        if a.outcome == final)
            if final == FAILED:
                cell.failed += 1
                overall.failed += 1
                cell.failure_reasons[last.reason] = \
                    cell.failure_reasons.get(last.reason, 0) + 1
                overall.failure_reasons[last.reason] = \
                    overall.failure_reasons.get(last.reason, 0) + 1
            else:
                cell.skipped += 1
                overall.skipped += 1
                cell.skip_reasons[last.reason] = \
                    cell.skip_reasons.get(last.reason, 0) + 1
                overall.skip_reasons[last.reason] = \
                    overall.skip_reasons.get(last.reason, 0) + 1
            cell.descriptor_unavailable += 1
            overall.descriptor_unavailable += 1

    overall.consumed_s = consumed
    for c in by_stratum.values():
        c.consumed_s = sum(a.elapsed_s for a in ledger.attempts
                           if a.stratum == c.stratum)
        _assert_identity(c)
    _assert_identity(overall)
    return FailureTable(arm=ledger.arm, run_id=ledger.run_id,
                        requested=len(declared),
                        cells=[by_stratum[s] for s in sorted(by_stratum)],
                        overall=overall, consumed_s=consumed,
                        duplicate_candidates=duplicate_candidates)


# ---------------------------------------------------------------------------
# the stop-and-investigate gate
# ---------------------------------------------------------------------------

def halt_findings(tables: Sequence[FailureTable],
                  thresholds: HaltThresholds) -> list[dict]:
    """Every threshold the tables trip, each naming itself.

    Checks, in order:
    1. any arm (table) whose overall unscorable fraction exceeds
       ``max_unscorable_fraction``;
    2. any declared stratum with at least ``min_population`` attempted
       candidates whose unscorable fraction exceeds it;
    3. any stratum (likewise populated in both arms) where the two arms'
       unscorable fractions differ by more than ``max_arm_difference``
       — a gap that wide between arms is not chemistry, it is one arm's
       instrument being broken, and it invalidates their comparison.

    An empty list means nothing tripped; it is never returned by a gate
    that could not run — a bad threshold raises :class:`ThresholdError`
    in :meth:`HaltThresholds.from_manifest`, and a malformed table
    raises in :func:`table_from_dict`.
    """
    findings: list[dict] = []
    if not isinstance(thresholds, HaltThresholds):
        raise ThresholdError("halt gate needs parsed HaltThresholds")

    for t in tables:
        rate = t.unscorable_fraction
        if (t.overall.attempted >= thresholds.min_population
                and rate is not None
                and rate > thresholds.max_unscorable_fraction):
            # min_population applies to the arm-wide check too: one
            # attempted candidate that failed is 100 % and 1/1, and 1/1
            # is not yet a measured fraction of an arm — checking it
            # would halt every campaign on its first bad luck, teaching
            # operators to turn the gate off. The archive-time check
            # over the completed table is the dependable halt.
            findings.append({
                "threshold": "max_unscorable_fraction",
                "scope": f"arm={t.arm} run={t.run_id} (overall)",
                "value": rate,
                "limit": thresholds.max_unscorable_fraction,
                "message": (f"unscorable fraction {rate:.3f} in arm "
                            f"{t.arm!r} exceeds the declared limit "
                            f"{thresholds.max_unscorable_fraction:.3f}"),
            })
        for cell in t.cells:
            if not cell.stratum or cell.attempted < thresholds.min_population:
                # Only DECLARED strata are checked per stratum (the
                # undeclared pool is covered by the arm-wide check).
                continue
            rate = cell.unscorable_fraction
            if rate is not None and rate > thresholds.max_unscorable_fraction:
                findings.append({
                    "threshold": "max_unscorable_fraction",
                    "scope": f"arm={cell.arm} stratum={cell.stratum!r}",
                    "value": rate, "limit": thresholds.max_unscorable_fraction,
                    "message": (f"unscorable fraction {rate:.3f} in stratum "
                                f"{cell.stratum!r} of arm {cell.arm!r} "
                                f"exceeds the declared limit "
                                f"{thresholds.max_unscorable_fraction:.3f} "
                                f"(population {cell.attempted})"),
                })

    # Between-arm difference, per stratum present in >=2 arms.
    by_stratum: dict[str, list[Cell]] = {}
    for t in tables:
        for cell in t.cells:
            by_stratum.setdefault(cell.stratum, []).append(cell)
    for strat, cells in sorted(by_stratum.items()):
        pop = [c for c in cells if c.attempted >= thresholds.min_population]
        for i in range(len(pop)):
            for j in range(i + 1, len(pop)):
                if pop[i].arm == pop[j].arm:
                    continue
                ri, rj = pop[i].unscorable_fraction, pop[j].unscorable_fraction
                if ri is None or rj is None:
                    continue
                diff = abs(ri - rj)
                if diff > thresholds.max_arm_difference:
                    findings.append({
                        "threshold": "max_arm_difference",
                        "scope": (f"stratum={strat!r} arms "
                                  f"{pop[i].arm!r}/{pop[j].arm!r}"),
                        "value": diff, "limit": thresholds.max_arm_difference,
                        "message": (f"unscorable fraction differs by "
                                    f"{diff * 100:.1f} percentage points "
                                    f"between arms {pop[i].arm!r} "
                                    f"({ri:.3f}) and {pop[j].arm!r} "
                                    f"({rj:.3f}) in stratum {strat!r}, "
                                    f"exceeding the declared "
                                    f"{thresholds.max_arm_difference * 100:.1f}"
                                    f"-point limit"),
                    })
    return findings


def calc_policy_gate(geometry_or_smiles: Any, work_dir: Any) -> str:
    """The campaign loop's launch gate: may this xTB run start?

    Returns "" when the launch is admitted, else the refusal text, which
    :func:`classify_launch_problem` reads as a skip (policy denial or
    resource refusal) because the text names the policy.

    The question itself lives once, in
    :func:`delfin.agent.xtb_launch_gate.judge_xtb_launch` (project rule
    2026-12-05); this wrapper is the campaign's name for it. The loop
    hands it a candidate SMILES, which is no geometry file, so the
    pre-check admits and the launch is judged where the geometry exists
    -- see that function for why a line with no input file is not
    judged here.
    """
    from delfin.agent.xtb_launch_gate import judge_xtb_launch
    return judge_xtb_launch(geometry_or_smiles, work_dir)