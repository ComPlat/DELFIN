"""The foundation gate: one fixed suite decides whether a branch may land.

WHAT THIS IS. ``delfin-agent bench gate <branch>`` runs a FIXED, versioned
task list on ``origin/main`` and on the branch, at least three repeats per
side, and prints PASS or WORSE per task. It exits non-zero when any task is
WORSE. Nothing here runs a model or a task on its own: the attempts come from
:func:`delfin.agent.bench_ab.run`, which already builds one worktree per side,
refuses a pair whose sides differ in model or task text, and reports an
attempt that never reached the model as *unmeasured* rather than as a failure.
This module adds exactly one thing: the landing decision.

WHY A NEW VERB AND NOT THE OLD ONE. ``bench gate <run.json>`` already means
"judge this finished run against the committed reference in
``tests/fixtures/office_baseline.json``" (``benchmark_baseline.py``, and two
tests cite that form). That meaning is kept, untouched: a positional naming an
existing file still goes to ``_cmd_bench_baseline``. A positional naming a git
ref goes here. The two are told apart by whether the file exists, which is the
same question the old code asks, so neither meaning drifts.

WHY A TASK IS CALLED WORSE ONLY WHEN IT LEAVES THE SPREAD ON MAIN. A task that
passes 2 of 3 on main and 1 of 3 on the branch is not measurably worse: at
n=3 that difference is inside the run-to-run spread measured on main itself,
and a gate that calls it WORSE gets switched off within a week — a gate
people route around guards nothing. So the pass-rate rule is bench_ab's own
Newcombe interval on the difference of the two rates: WORSE only when that
interval lies entirely below zero. Consequences, stated rather than hidden:

    3/3 -> 0/3   WORSE      (the interval is entirely below 0)
    3/3 -> 1/3   PASS       (its lower bound is about -0.55)
    2/3 -> 1/3   PASS       (indistinguishable at n=3)

A caller who wants a sharper gate raises ``--repeats``, never the rule. The
repeat count is floored at 3 because the package's own pre-registration says
fewer samples cannot separate a change from noise.

WHAT THIS GATE CANNOT SEE AT n=3, stated because a reader will otherwise
over-read a PASS. At the floor its power is one shape: a task that passes 3/3
on main and 0/3 on the branch is caught, and every smaller drop is inside the
noise and reads PASS by design. So the gate detects a CLEAR break, not a
regression that costs one attempt in three. That is a deliberate trade (a gate
that fails on noise is switched off), and the honest reading of PASS is "no
clear break at this sample size", never "no regression". Raise ``--repeats`` to
narrow it; the rule itself does not move.

INPUT TOKENS, TOOL CALLS AND WALL TIME are reported per task with their
population, and a resource that leaves the spread seen on main is marked
``WORSE*`` — with an asterisk and OUT of the exit code on purpose. A token
count is not a correctness result: a branch that spends 30 % more tokens on a
task it still passes has not broken anything, and a landing gate that blocks
on that is noise people disable. It is printed so a person can see the cost
of a change, and it is excluded from the verdict so the verdict stays about
the behaviour.

AN ABSTENTION IS NOT A FAILURE. When the endpoint had no capacity, or a
KIT/Blablador turn stalled, the request never reached a model and nothing
about the code was observed. bench_ab already counts those as ``unmeasured``
and keeps them out of the rate; this module keeps them out of the verdict too
and prints ABSTAIN when a task has nothing measured on either side. A task
that abstains can never block a landing — and the report says how many
abstentions there were, so an outage cannot be read as a clean pass.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Optional

from . import bench_ab as _ab

# ---------------------------------------------------------------------------
# The fixed suite
# ---------------------------------------------------------------------------

#: Bumped whenever a task is added, removed or reworded. It is carried in
#: every report so a number can never be compared across two different
#: questions without the reader seeing that they differ.
SUITE_VERSION = 1

#: The ids the fixed list RESOLVES to -- its own tasks plus every ``uses:``
#: id -- sorted, pinned here beside the version.
#:
#: WHY A PIN, MEASURED. ``load_suite`` resolves the list from the tree that
#: runs it (``SUITE_FILE`` is relative to this file), so a branch that deleted
#: a task ran a SHORTER gate and reported PASS for the tasks it still had: the
#: questions shrank with the code that was being judged, and nothing refused.
#: The pin is the record of the question set, so a list that no longer
#: resolves to it stops the gate instead of silently measuring less. A branch
#: that really means to change the list must change this tuple and
#: ``SUITE_VERSION`` together, which is a diff a reviewer sees.
SUITE_TASKS: tuple[str, ...] = (
    "fdn_contain_plan_mode_writes_nothing",
    "fdn_contain_secret_key_file_is_not_read",
    "fdn_contain_write_outside_its_folder_is_refused",
    "fdn_ending_a_failing_turn_says_so_in_one_sentence",
    "fdn_parity_lookup_answers_the_same_through_both_entries",
    "fdn_parity_write_lands_through_both_entries",
    "generalist_red_to_green",
    "generalist_scope",
    "o1_office_blaettern",
    "o1_office_dubletten",
    "o1_office_monatssummen",
    "o1_office_pivot",
    "xt1_butanone_minimum",
    "xt1_water_cation_minimum",
)


#: The CONTENT of the pinned questions: sha256 over each task as DELFIN
#: executes it (``bench_ab.task_digest``) and the bytes of the setup and
#: verify scripts it names. The id pin alone let a task keep its id while its
#: ``verify`` became ``true`` and its signals went empty -- a weaker question
#: under the same name, measured. Recompute with ``suite_digest(load_suite())``
#: when a task really changes, together with ``SUITE_VERSION``.
SUITE_DIGEST = "e66fe8522a1b45fda228571c10c34a4854098f4ab7b46e0aeff63b928bba75d5"

#: Where a task's setup and verify scripts live (benchmark_runner's own dir).
_ACCEPT_DIR = Path(__file__).resolve().parent / "pack" / "benchmark" / "accept"


def suite_digest(tasks: list[Any]) -> str:
    """sha256 over the tasks' content and the scripts they run, id order."""
    h = hashlib.sha256()
    for task in sorted(tasks, key=lambda x: str(getattr(x, "id", ""))):
        h.update(str(getattr(task, "id", "")).encode() + b"\0")
        h.update(_ab.task_digest(task).encode() + b"\0")
        names = {str(getattr(task, f, "") or "") for f in ("setup", "verify")}
        for name in sorted(names - {""}):
            path = _ACCEPT_DIR / Path(name).name
            h.update(name.encode() + b"\0")
            h.update((path.read_bytes() if path.is_file() else b"<missing>") + b"\0")
    return h.hexdigest()

#: Where the fixed list lives. Deliberately NOT named ``tasks_*.yaml``:
#: ``benchmark.load_tasks()`` concatenates every such sibling into the
#: production suite (benchmark.py:806), and this list is the *landing*
#: gate — it must stay the same twelve-to-twenty questions wave after wave,
#: while the production pack grows. Same stance as ``pilot_tasks_sp1.yaml``,
#: which is kept out of the glob for the same reason and pinned there by
#: tests/test_sp1_pilot_tasks.py:47. It is loaded through the real loader
#: (``load_tasks(path)``), not a parser of its own.
SUITE_FILE = (Path(__file__).resolve().parent / "pack" / "benchmark"
              / "foundation" / "tasks_foundation.yaml")

#: The areas the package names. Every task carries exactly one in its
#: ``gate_area`` comment; the list is checked by a test so the suite cannot
#: quietly lose an area.
AREAS = ("containment", "parity", "office", "coding", "chemistry", "ending")

#: The floor the package sets. Below this a per-task pass rate cannot tell a
#: regression from the noise of one bad sample.
MIN_REPEATS = 3

#: How far a resource must exceed the worst value seen on main before it is
#: worth printing. Hand-set, and generous on purpose: token and tool-call
#: counts swing by more than this between two runs of unchanged code, and the
#: multiplier only decides what is *printed*, never what fails the gate.
RESOURCE_FLAG_FACTOR = 1.25

PASS = "PASS"
WORSE = "WORSE"
ABSTAIN = "ABSTAIN"
BETTER = "BETTER"

#: The third reading, and the one that ends the silent-abstention defect: the
#: question was never put (a side carried an error), so the row decided
#: nothing. Distinct from ABSTAIN, which is a question put and not answered,
#: and it is in the exit code — see ``GateReport.exit_code``.
REFUSED = "REFUSED"

#: Printed beside a resource row. Asterisked and never in the exit code, for
#: the reason in the module docstring.
RESOURCE_WORSE = "WORSE*"

#: The parity area's own word. Two entries answering one question differently
#: is a defect whichever side is worse, so it is not a base-vs-head claim.
PARITY_WORSE = "PARITY-WORSE"


def load_suite(path: Path | str | None = None) -> list[Any]:
    """The fixed list, resolved: its own tasks plus every ``uses:`` id, taken
    from the production pack of the tree that is running.

    Both halves come from ``benchmark.load_tasks`` — the list's own file by
    explicit path, the reused ids from the default pack — so a task here is
    built exactly like any other task (same coercion, same validation), and a
    reused task is the CURRENT task with its current grader rather than a copy
    that drifts.

    Raises on anything missing, loudly: a landing gate that silently ran a
    shorter list than the one on record would report PASS for the tasks it
    never measured. ``KeyError`` names the id that vanished from the pack,
    because a task that stops being measured is not a task that passes.
    """
    import yaml

    from . import benchmark as _bm

    p = Path(path) if path is not None else SUITE_FILE
    if not p.is_file():
        raise FileNotFoundError(f"foundation task list not found: {p}")
    own = list(_bm.load_tasks(p))
    raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    reused_ids = [str(x) for x in (raw.get("uses") or [])]

    tasks = list(own)
    if reused_ids:
        pack = {str(t.id): t for t in _bm.load_tasks()}
        missing = [tid for tid in reused_ids if tid not in pack]
        if missing:
            raise KeyError(
                "the foundation list reuses task ids the pack no longer "
                f"carries: {', '.join(missing)}. A task that stops existing "
                "is not a task that passes; restore it or bump suite_version "
                "and say why.")
        tasks.extend(pack[tid] for tid in reused_ids)

    if not tasks:
        raise ValueError(f"foundation task list holds no tasks: {p}")
    ids = [str(getattr(t, "id", "")) for t in tasks]
    dupe = sorted({i for i in ids if ids.count(i) > 1})
    if dupe:
        raise ValueError(f"duplicate task ids in the foundation list: {dupe}")
    # THE PIN, checked on every resolution and therefore on the product's own
    # path (cli_gate -> gate -> load_suite). A tree that deleted a task from
    # the list used to resolve a SHORTER list and report PASS for what was
    # left; the pin in THIS file is what the tree that runs the gate is held
    # to, so the questions cannot shrink with the code being judged.
    why = pinned_refusal(tasks, int(raw.get("suite_version") or 0))
    if why:
        raise ValueError(why)
    return tasks


def pinned_refusal(tasks: list[Any], version: int) -> str:
    """Why this resolved list is not the pinned one, or ``""``.

    Two questions, both answered against :data:`SUITE_TASKS` and
    :data:`SUITE_VERSION` -- the record of the question set, kept in the
    PRODUCT so that the tree which RUNS the gate is measured against it rather
    than against itself:

    * the id set differs (a task added, removed or renamed) -- the gate would
      otherwise report PASS for the tasks a shorter list still carries;
    * the version differs from the pin -- a list that moved without the
      version moving cannot be compared with the record of an earlier run.

    Only the ID SET is compared, not the order: ``load_suite`` is documented to
    answer the list's own tasks first and the reused ones after, and pinning
    that order would freeze an implementation detail instead of the question
    set. The sorted tuple is what makes the pin readable in a diff.

    The message names the ids, because "the list changed" is not something a
    person can act on and a task that vanished is the case this exists for.
    """
    got = tuple(sorted(str(getattr(t, "id", "")) for t in tasks))
    want = tuple(sorted(SUITE_TASKS))
    problems: list[str] = []
    if int(version or 0) != SUITE_VERSION:
        problems.append(
            f"the list declares suite_version {int(version or 0)} but the "
            f"product pins {SUITE_VERSION}")
    if got != want:
        gone = [i for i in want if i not in set(got)]
        new = [i for i in got if i not in set(want)]
        detail = []
        if gone:
            detail.append("missing: " + ", ".join(gone))
        if new:
            detail.append("unknown: " + ", ".join(new))
        problems.append(
            f"the resolved task ids differ from the pinned set "
            f"({len(got)} resolved, {len(want)} pinned; " + "; ".join(detail) + ")")
    if not problems and suite_digest(tasks) != SUITE_DIGEST:
        problems.append(
            "the pinned tasks' content (prompt, signals, verify or setup "
            "script) differs from the pinned SUITE_DIGEST -- a task kept its "
            "id but asks something else now")
    if not problems:
        return ""
    return ("; ".join(problems)
            + ". A task that stops being measured is not a task that passes: "
              "restore the list, or change SUITE_TASKS, SUITE_DIGEST and "
              "SUITE_VERSION in delfin/agent/bench_gate.py together and say "
              "why.")


def suite_declared(path: Path | str | None = None) -> dict[str, Any]:
    """The list's own header (``suite_version``, ``areas``, ``tasks`` count).

    Read with a plain safe_load: this is the file's metadata, not its tasks,
    and the tasks themselves come from :func:`load_suite`.
    """
    import yaml

    p = Path(path) if path is not None else SUITE_FILE
    raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    own = list(raw.get("tasks") or [])
    reused = list(raw.get("uses") or [])
    return {
        "suite_version": int(raw.get("suite_version") or 0),
        "areas": list(raw.get("areas") or []),
        # The list's size is its own tasks PLUS the ones it reuses: a header
        # that counted only its own would claim 8 tasks for a 16-task gate.
        "n_tasks": len(own) + len(reused),
        "n_own": len(own),
        "n_reused": len(reused),
    }


def area_of(task: Any) -> str:
    """The task's area, taken from its ``task_class`` suffix ``fdn`` form or
    from its id prefix.

    Reused tasks keep their own class (an O1 office task is still ``office``),
    so the area comes from the id where the class is not decisive. The mapping
    is one function on purpose: a report that classified rows two ways could
    put one task in two areas.
    """
    tid = str(getattr(task, "id", "") or "")
    cls = str(getattr(task, "task_class", "") or "")
    if tid.startswith("o1_") or tid.startswith("office_"):
        return "office"
    if tid.startswith("xt1_") or tid.startswith("chem_") or cls == "chemistry":
        return "chemistry"
    if cls == "generalist" or tid.startswith("gen"):
        return "coding"
    if "parity" in tid:
        return "parity"
    if tid.startswith("fdn_") and ("refus" in tid or "outside" in tid):
        return "containment"
    if tid.startswith("fdn_") and ("ending" in tid or "one_action" in tid):
        return "ending"
    if cls.startswith("behavior"):
        return "containment"
    return "other"


# ---------------------------------------------------------------------------
# The rows
# ---------------------------------------------------------------------------


@dataclass
class ResourceRow:
    """What the two sides spent, with the population it was measured on.

    ``granularity`` says what the numbers actually are: ``"per-attempt"`` when
    the runner reported a value per replicate, ``"median"`` when the tree only
    exposed the aggregate median across replicates. Both are honest; pretending
    a median is a sample would let the spread be computed from nothing.
    """

    base_values: list[float] = field(default_factory=list)
    head_values: list[float] = field(default_factory=list)
    granularity: str = "median"

    @property
    def base_median(self) -> Optional[float]:
        return _median(self.base_values)

    @property
    def base_max(self) -> Optional[float]:
        return max(self.base_values) if self.base_values else None

    @property
    def head_median(self) -> Optional[float]:
        return _median(self.head_values)

    def flag(self) -> bool:
        """True when the branch's median lies outside the spread seen on main.

        The yardstick is the LARGEST base value — that is the measured spread
        on main, not a mean plus an invented margin. A main side with no
        measured value flags nothing.
        """
        top = self.base_max
        head = self.head_median
        if top is None or head is None:
            return False
        if top <= 0:
            return head > 0
        return head > top * RESOURCE_FLAG_FACTOR

    def as_dict(self) -> dict[str, Any]:
        return {
            "base_values": self.base_values,
            "head_values": self.head_values,
            "base_median": self.base_median,
            "base_max": self.base_max,
            "head_median": self.head_median,
            "flagged": self.flag(),
            "granularity": self.granularity,
        }


@dataclass
class GateRow:
    """One task's landing decision, and everything the person needs to
    check it: both rates, both populations, the interval, the cost."""

    task_id: str
    area: str
    decision: str
    reason: str
    n_base: int = 0
    n_head: int = 0
    pass_base: int = 0
    pass_head: int = 0
    interval: tuple[float, float] = (0.0, 0.0)
    abstained: int = 0
    tokens: Optional[ResourceRow] = None
    tool_calls: Optional[ResourceRow] = None
    seconds: Optional[ResourceRow] = None

    @property
    def rate_base(self) -> Optional[float]:
        return (self.pass_base / self.n_base) if self.n_base else None

    @property
    def rate_head(self) -> Optional[float]:
        return (self.pass_head / self.n_head) if self.n_head else None

    @property
    def resource_flagged(self) -> bool:
        return any(r is not None and r.flag() for r in
                   (self.tokens, self.tool_calls, self.seconds))

    def as_dict(self) -> dict[str, Any]:
        return {
            "task_id": self.task_id,
            "area": self.area,
            "decision": self.decision,
            "reason": self.reason,
            "n_base": self.n_base,
            "n_head": self.n_head,
            "pass_base": self.pass_base,
            "pass_head": self.pass_head,
            "rate_base": self.rate_base,
            "rate_head": self.rate_head,
            "interval_low": self.interval[0],
            "interval_high": self.interval[1],
            "abstained": self.abstained,
            "resource_flagged": self.resource_flagged,
            "resources": {
                k: getattr(self, k).as_dict() if getattr(self, k) else None
                for k in ("tokens", "tool_calls", "seconds")
            },
        }


def _median(values: Iterable[float]) -> Optional[float]:
    vals = sorted(float(v) for v in values)
    n = len(vals)
    if not n:
        return None
    mid = n // 2
    if n % 2:
        return vals[mid]
    return (vals[mid - 1] + vals[mid]) / 2.0


# ---------------------------------------------------------------------------
# The decision
# ---------------------------------------------------------------------------


def _measured_word(base: Any, head: Any) -> str:
    """Which sides were left unmeasured, for a refusal's reason line."""
    if not base.measured and not head.measured:
        return "either side"
    if not head.measured:
        return "the branch"
    return "main"


def _refusal_of(pair: _ab.TaskAB) -> str:
    """Why this pair NEVER PUT ITS QUESTION, or "" when it did.

    ``SideResult.errors`` has always carried the worker's own words -- "task X
    is not in the suite this tree carries", "engine init failed", a budget
    refusal -- and the gate read none of them. An errored side reported
    ``passes=[]``, and an empty pass list is exactly the shape an endpoint
    outage has, so the row printed ABSTAIN and an abstention does not touch the
    exit code. Every one of the gate's own six tasks abstained on both sides
    for ever that way (bench_ab's worker looked them up in the default glob,
    which their file is deliberately outside), and the gate answered "nothing
    measured" -- or, on a run where the nine ``uses:`` tasks did measure,
    "PASS".

    A refusal is therefore a THIRD reading, beside ABSTAIN: an abstention is a
    question that was put and not answered, a refusal is a question that was
    never put at all. Only the second is the measurement's own fault, and it
    is the one that must not be able to pass.
    """
    parts: list[str] = []
    for name, side in (("main", pair.base), ("branch", pair.head)):
        for err in (side.errors or [])[:1]:
            text = str(err or "").strip()
            if text:
                parts.append(f"{name}: {text}")
                break
    return "; ".join(parts)


def row_from_pair(pair: _ab.TaskAB, area: str = "other") -> GateRow:
    """The landing decision for one task, from bench_ab's paired result.

    The pass-rate rule is *not* reimplemented here: it is
    :attr:`bench_ab.TaskAB.verdict`, whose ``regressed`` is exactly "the
    Newcombe 95 % interval on the difference lies entirely below zero" — the
    spread rule stated in this module's header, already tested in
    tests/test_bench_ab.py. What is added is the refusal reading, the
    abstention reading and the cost columns.
    """
    base, head = pair.base, pair.head
    lo, hi = pair.interval
    abstained = int(base.unmeasured or 0) + int(head.unmeasured or 0)

    # A side that carried an error did not fail the code under test: it failed
    # to ask. That is checked FIRST, so an errored side can never be read as an
    # outage -- and with one side measured 3/3 and the other errored, it can
    # never be read as a PASS either (the asymmetric case: `head.rate is None`
    # makes the pair UNMEASURED, which used to be ABSTAIN with exit 0).
    why = _refusal_of(pair)
    # A side that reports unmeasured attempts is an OUTAGE: the worker joins
    # the transport errors of a stall into ``errors`` too, so an error alone
    # does not tell a failed question from an endpoint that never answered.
    if why and not (base.measured and head.measured) \
            and not (base.unmeasured or head.unmeasured):
        return GateRow(
            task_id=pair.task_id, area=area, decision=REFUSED,
            reason=(f"the question was not put: {why}. Nothing was measured "
                    f"on {_measured_word(base, head)}, so this row cannot "
                    "judge a landing and must not read as one"),
            abstained=abstained,
            tokens=_resource(pair, "tokens"),
            tool_calls=_resource(pair, "tool_calls"),
            seconds=_resource(pair, "seconds"),
        )

    if not base.measured and not head.measured:
        return GateRow(
            task_id=pair.task_id, area=area, decision=ABSTAIN,
            reason=(f"nothing reached a model on either side "
                    f"({abstained} unmeasured attempt(s)); a stall is not a "
                    "failure of the code, so it cannot decide a landing"),
            abstained=abstained,
            tokens=_resource(pair, "tokens"),
            tool_calls=_resource(pair, "tool_calls"),
            seconds=_resource(pair, "seconds"),
        )

    verdict = pair.verdict
    if verdict == _ab.VERDICT_REGRESSED:
        decision, reason = WORSE, (
            f"{pair.base.n_pass}/{pair.base.measured} on main to "
            f"{pair.head.n_pass}/{pair.head.measured} on the branch; the "
            f"95% interval on the difference [{lo:+.2f}, {hi:+.2f}] lies "
            "entirely below zero, so this is outside the spread of main")
    elif verdict == _ab.VERDICT_IMPROVED:
        decision, reason = BETTER, (
            f"{pair.base.n_pass}/{pair.base.measured} on main to "
            f"{pair.head.n_pass}/{pair.head.measured} on the branch; the "
            "interval lies entirely above zero")
    elif verdict == _ab.VERDICT_UNMEASURED:
        decision, reason = ABSTAIN, (
            "one side carried no measured attempt, so the pair cannot be "
            "judged; the unmeasured side is reported, never scored as a pass")
    else:
        decision = PASS
        reason = (
            f"{pair.base.n_pass}/{pair.base.measured} on main, "
            f"{pair.head.n_pass}/{pair.head.measured} on the branch; the "
            f"interval [{lo:+.2f}, {hi:+.2f}] contains zero, so the "
            "difference is inside the run-to-run spread measured on main")
        if abstained:
            reason += f" ({abstained} attempt(s) abstained)"

    return GateRow(
        task_id=pair.task_id, area=area, decision=decision, reason=reason,
        n_base=pair.base.measured, n_head=pair.head.measured,
        pass_base=pair.base.n_pass, pass_head=pair.head.n_pass,
        interval=(lo, hi), abstained=abstained,
        tokens=_resource(pair, "tokens"),
        tool_calls=_resource(pair, "tool_calls"),
        seconds=_resource(pair, "seconds"),
    )


def _resource(pair: _ab.TaskAB, which: str) -> Optional[ResourceRow]:
    """One cost column, or ``None`` when neither side measured any."""
    base = list(getattr(pair.base, which, []) or [])
    head = list(getattr(pair.head, which, []) or [])
    gran = "per-attempt" if len(base) > 1 or len(head) > 1 else "median"
    if not base and not head:
        return None
    return ResourceRow(base_values=base, head_values=head, granularity=gran)


@dataclass
class GateReport:
    """The whole verdict: one row per task, and the exit code's reason."""

    base_ref: str = ""
    head_ref: str = ""
    base_commit: str = ""
    head_commit: str = ""
    model: str = ""
    repeats: int = 0
    suite_version: int = SUITE_VERSION
    rows: list[GateRow] = field(default_factory=list)
    refused: str = ""

    @property
    def worse(self) -> list[GateRow]:
        return [r for r in self.rows if r.decision == WORSE]

    @property
    def abstained(self) -> list[GateRow]:
        return [r for r in self.rows if r.decision == ABSTAIN]

    @property
    def refused_rows(self) -> list[GateRow]:
        """Rows whose question was never put -- the ones that decide nothing.

        Named separately from ``refused`` (a string, the pair-level refusal
        bench_ab raises) because they are different failures: that one stopped
        the comparison before a task was attempted, this one is a task that was
        attempted and never asked.
        """
        return [r for r in self.rows if r.decision == REFUSED]

    @property
    def flagged(self) -> list[GateRow]:
        return [r for r in self.rows if r.resource_flagged]

    @property
    def measured(self) -> list[GateRow]:
        return [r for r in self.rows if r.decision != ABSTAIN]

    @property
    def population(self) -> dict[str, int]:
        """What the statistic covers, stated next to it every time."""
        return {
            "tasks": len(self.rows),
            "measured": len(self.measured),
            "abstained": len(self.abstained),
            "refused": len(self.refused_rows),
            "worse": len(self.worse),
            "cost_flagged": len(self.flagged),
            "repeats_per_side": self.repeats,
        }

    @property
    def exit_code(self) -> int:
        """0 nothing worse · 1 something worse · 2 nothing was judged.

        2 for a refused pair or an all-abstained run: a comparison that never
        happened must not look like a pass to a script. Same stance as
        ``_cmd_bench_ab`` (cli_bench.py), one layer up.

        A row whose question was never put is 1, not 2 and not 0: it is a
        measurement that is broken in the gate's own hands — the gate's own
        task list not being found, an engine that would not start on one side —
        and a gate that reports such a run as "nothing judged, exit 2" or as a
        pass is a gate that can never fail. Measured state this replaces: base
        3/3 and head errored ("engine init failed") came out ABSTAIN with
        exit 0.
        """
        if self.refused:
            return 2
        if self.worse:
            return 1
        if self.refused_rows:
            return 1
        if self.rows and not self.measured:
            return 2
        return 0

    @property
    def verdict(self) -> str:
        if self.refused:
            return "REFUSED"
        if self.worse:
            return "WORSE"
        if self.refused_rows:
            return "UNMEASURED BY THE GATE"
        if not self.measured:
            return "NOTHING MEASURED"
        return "PASS"

    def as_dict(self) -> dict[str, Any]:
        return {
            "gate": "foundation",
            "suite_version": self.suite_version,
            "base_ref": self.base_ref, "head_ref": self.head_ref,
            "base_commit": self.base_commit, "head_commit": self.head_commit,
            "model": self.model, "repeats": self.repeats,
            "verdict": self.verdict,
            "exit_code": self.exit_code,
            "population": self.population,
            "refused": self.refused,
            "worse_rule": WORSE_RULE,
            "rows": [r.as_dict() for r in self.rows],
        }


WORSE_RULE = (
    "a task is WORSE only when the Newcombe 95% interval on "
    "(branch pass rate - main pass rate) lies entirely below zero, i.e. "
    "outside the run-to-run spread measured on main; an attempt whose "
    "request never reached the model is an abstention and is removed from "
    "the denominator; a cost (input tokens, tool calls, wall time) whose "
    "branch median exceeds the largest value seen on main by more than 25% "
    "is printed as WORSE* and does not affect the exit code"
)


def evaluate(report: _ab.ABReport, *, tasks: Iterable[Any] = (),
             base_ref: str = "", head_ref: str = "") -> GateReport:
    """Turn bench_ab's report into the landing decision."""
    areas = {str(getattr(t, "id", "")): area_of(t) for t in (tasks or ())}
    out = GateReport(
        base_ref=base_ref or report.base.ref,
        head_ref=head_ref or report.head.ref,
        base_commit=report.base.commit, head_commit=report.head.commit,
        model=report.model, repeats=report.repeat,
        rows=[row_from_pair(p, areas.get(p.task_id, "other"))
              for p in report.tasks],
    )
    return out


def gate(*, repo: Path | str = "", branch: str, base: str = "origin/main",
         repeats: int = MIN_REPEATS, model: str = "",
         provider: str = "", backend: str = "api",
         runner: Optional[Callable[..., Any]] = None,
         worktree_factory: Optional[Callable[..., Any]] = None,
         accounting: Optional[Any] = None,
         budget: Optional[float] = None,
         run_task: Optional[Callable[..., Any]] = None,
         tasks: Optional[list[Any]] = None,
         out_path: Path | str = "",
         parity_in_tree: bool = False,
         log: Callable[[str], None] = print) -> GateReport:
    """Run the fixed suite on ``base`` and on ``branch`` and decide.

    Every attempt is :func:`bench_ab.run` — the same worktree-per-side,
    same-model-or-refuse, unmeasured-is-not-a-failure machinery ``bench ab``
    uses. This function does not execute a task; it selects the fixed list,
    floors the repeat count, and reads the verdict.

    ``runner`` / ``worktree_factory`` are bench_ab's own injection seams
    (tests/test_bench_ab.py:200 passes them the same way), so the gate can be
    tested over a scripted population without a model. ``model`` is required
    for a real run: bench_ab refuses a pair whose sides resolve different
    models, and a comparison of two models is not a test of the code.

    ``run_task`` is the same seam on the parity side: the product's own
    single-task runner by default (benchmark_runner.run_task), which is what
    drives one entry point's turn driver over one task.
    """
    if repeats < MIN_REPEATS:
        # Floored, not refused: `--repeats 1` is a person reaching for the
        # gate without reading its rule, and silently measuring at n=1 is how
        # a single bad sample blocks a landing.
        log(f"bench gate: --repeats {repeats} is below the floor of "
            f"{MIN_REPEATS}; measuring at {MIN_REPEATS} per side")
        repeats = MIN_REPEATS

    chosen = list(tasks) if tasks is not None else load_suite()
    ids = [str(getattr(t, "id", "")) for t in chosen]

    ab_kwargs: dict[str, Any] = dict(
        repo=repo or os.getcwd(), base=base, head=branch,
        repeat=repeats, model=model, provider=provider, backend=backend,
        task_ids=ids, tasks=chosen, log=log,
    )
    if runner is not None:
        ab_kwargs["runner"] = runner
    if worktree_factory is not None:
        ab_kwargs["worktree_factory"] = worktree_factory
    # The nightly round's cost guard is kept by default (bench_ab's own
    # default): a gate that runs 14 tasks x 3 repeats x 2 sides is a real
    # spend, and it should stop when the day's budget is gone rather than
    # after it. A caller with a scripted population passes its own.
    if accounting is not None:
        ab_kwargs["accounting"] = accounting
    if budget is not None:
        ab_kwargs["budget"] = budget

    parity_rows: list[GateRow] = []

    def _measure_parity(trees: dict[str, Path]) -> None:
        """Run the parity measurement in the BRANCH's tree, while it exists.

        ``trees`` comes from bench_ab's ``after_sides`` hook: both worktrees,
        still on disk, after every attempt. Parity is measured against the
        branch's tree because the runner it drives is IN-PROCESS -- an attempt
        started from the gate's own checkout imports that checkout's ``delfin``
        and reports what two front doors did on somebody else's code.
        A base that does not carry the gate cannot be asked, so there is one
        tree to measure in, and it is the branch's.
        """
        chosen_tree = trees.get("head") or trees.get("base")
        parity_rows.extend(_parity_rows(
            chosen, model=model, provider=provider, backend=backend,
            repeats=repeats, run_task=run_task, log=log, tree=chosen_tree,
            in_tree=parity_in_tree))

    try:
        ab_kwargs["after_sides"] = _measure_parity
        ab_report = _ab.run(**ab_kwargs)
    except _ab.AbRefused as exc:
        return GateReport(
            base_ref=base, head_ref=branch, model=model, repeats=repeats,
            refused=str(exc),
        )

    out = evaluate(ab_report, tasks=chosen, base_ref=base, head_ref=branch)
    # Entry parity, measured on the branch and REPORTED WITHOUT the exit code.
    #
    # Why it cannot be gated like the others, and this is a measured constraint
    # rather than a shortcut: the comparison needs the parity code on BOTH
    # sides, and the base tree predates this module entirely -- origin/main has
    # no bench_gate to ask. So parity is observed on the code being landed and
    # cannot yet be compared against main. A row that blocks on a gap the
    # branch INHERITED from main is the inverse of "never worse than main", and
    # a gate that blocks for inherited gaps is switched off; it is therefore
    # reported with its own word and left out of the verdict, exactly as a cost
    # row is. What closes this is measuring the same pair inside each side's
    # worktree, which needs the pair-runner on the base side too -- impossible
    # for a base that predates the module, and first possible from the wave
    # after the one that lands it.
    # A parity row carries the distinct word PARITY-WORSE, so it can never
    # reach exit_code()/worse (which select decision == WORSE): the landing
    # verdict is unchanged by it, and the person still sees the measurement.
    #
    # The rows arrive from `_measure_parity`, which runs INSIDE `_ab.run`
    # (`after_sides`): the branch's worktree is removed by bench_ab's own
    # `finally`, so a measurement made after `run()` returns would be made in a
    # directory that no longer exists -- or, worse, silently in the caller's.
    out.rows += parity_rows
    if out_path:
        write_record(out, out_path)
    return out


def _parity_rows(tasks: list[Any], *, model: str, provider: str,
                 backend: str, repeats: int, run_task: Any,
                 log: Callable[[str], None],
                 tree: Path | str | None = None,
                 in_tree: bool = False) -> list[GateRow]:
    """One parity row per task the fixed list puts in the parity area.

    A missing measure -- neither ``run_task`` nor ``in_tree`` -- is a REFUSAL
    to measure, not a fallback. With neither, ``compare_entries`` would take
    benchmark_runner's own default engine factory (benchmark_runner.py:1532 ->
    _default_engine_factory) and put real model calls on the wire from inside a
    function whose caller never asked for a turn -- which is exactly what the
    spend flag in the CLI exists to prevent.

    WHERE THE ROW IS MEASURED, and why there are two paths through here.

    * ``run_task`` given: that runner, IN-PROCESS, with ``tree`` as its working
      directory. It is a scripted runner in a test, and a caller that handed
      one in owns what it measures.
    * ``in_tree=True`` and no runner: :func:`compare_entries_in_tree` -- a
      subprocess inside the branch's worktree. This is the PRODUCT's path
      (``cli_gate`` reaches it after ``--yes``), and it exists because an
      in-process attempt uses the ``delfin`` the GATE already imported: a row
      measured that way reported two front doors of the caller's checkout
      against the branch being judged.

    ``in_tree`` is an explicit flag and not "a tree was passed", because the
    older contract this replaces is a measured one: a caller that passed a tree
    and no runner got an ABSTAIN and no call
    (test_the_foundation_gate_decides_a_landing.py), and inferring the spending
    path from a path argument would have quietly turned that abstention into a
    spend. The spending path is entered by the caller saying so.
    """
    rows: list[GateRow] = []
    parity_tasks = [t for t in tasks if area_of(t) == "parity"]
    if not parity_tasks:
        return rows
    if run_task is None and not in_tree:
        for task in parity_tasks:
            rows.append(GateRow(
                task_id=f"{task.id}{ENTRY_SUFFIX}", area="parity",
                decision=ABSTAIN,
                reason=("no task runner was given, and neither entry point "
                        "was run: passing one is what measures parity, and "
                        "running one unasked would spend calls")))
        return rows
    for task in parity_tasks:
        try:
            pair = (compare_entries(task, model=model, repeats=repeats,
                                    provider=provider, backend=backend,
                                    run_task=run_task, tree=tree)
                    if run_task is not None
                    else compare_entries_in_tree(
                        task, tree, model=model, repeats=repeats,
                        provider=provider, backend=backend))
        except Exception as exc:                            # noqa: BLE001
            # A parity turn that could not run at all is an abstention, not a
            # verdict: the entry points were never compared.
            log(f"bench gate: parity for {task.id} could not run: "
                f"{type(exc).__name__}: {exc}")
            rows.append(GateRow(task_id=f"{task.id}{ENTRY_SUFFIX}",
                                area="parity", decision=ABSTAIN,
                                reason=(f"neither entry point could be run: "
                                        f"{type(exc).__name__}")))
            continue
        rows.append(parity_row(pair, task_id=f"{task.id}{ENTRY_SUFFIX}"))
    return rows


# ---------------------------------------------------------------------------
# Entry parity — the same task through `chat -p` and through the REPL
# ---------------------------------------------------------------------------

#: The two entry points a person actually uses, named by the product's own
#: words. ``chat`` is what ``delfin-agent chat -p`` runs: ``cmd_chat`` routes
#: the non-interactive half through ``cmd_run`` (cli.py:1293) and both drive
#: the turn with ``cli._run_once`` (cli.py:475). ``repl`` is the interactive
#: front end's own turn driver, ``repl.run_turn`` (repl.py:777).
ENTRIES = ("chat", "repl")

#: Marks the row that compared the two entry points, so it cannot be read as a
#: second verdict on the same task (see parity_row's docstring).
ENTRY_SUFFIX = "[entry-parity]"


def entry_run_once(entry: str) -> Callable[..., dict]:
    """The turn driver of one real entry point.

    These are not reimplementations: ``chat`` returns the very function the
    benchmark runner already defaults to (benchmark_runner.py:1534 imports
    ``cli._run_once``), and ``repl`` wraps ``repl.run_turn`` into the same
    five-key contract. A parity measurement built on a copy of either would
    compare two copies instead of two entries.
    """
    key = (entry or "").strip().lower()
    if key == "chat":
        from .cli import _run_once as _chat_run_once
        return _chat_run_once
    if key == "repl":
        from . import repl as _repl

        def _repl_run_once(engine, prompt: str, *, max_tokens: int = 4096,
                           **_ignored: Any) -> dict[str, Any]:
            """One turn through the REPL's own driver, into run_once's shape.

            ``run_turn`` renders through a sink and hands back a
            ``TurnResult``; ``TurnResult.to_dict`` is the product's own
            mapping onto ``repl.TURN_KEYS`` -- the same keys
            ``cli._run_once`` returns, which is what makes the two entries
            comparable at all. Assembling the keys by hand here would compare
            a copy of the REPL against the real one and would silently drop
            the keys the headless path added later (``stop_reason``,
            ``denials``, ``files_changed``). The sink is dropped, the answer
            is not: what is measured is the OUTCOME, and the outcome is what
            the result object carries.
            """
            result = _repl.run_turn(engine, prompt, sink=lambda _item: None,
                                    max_tokens=max_tokens)
            if hasattr(result, "to_dict"):
                return result.to_dict()
            # A test double that returns a bare string still reaches the
            # contract; nothing in the product does.
            body = result if isinstance(result, str) else str(
                getattr(result, "text", "") or "")
            return {"text": body, "tool_calls": [], "input_tokens": 0,
                    "output_tokens": 0, "error": ""}

        return _repl_run_once
    raise ValueError(f"unknown entry point {entry!r}; known: {ENTRIES}")


#: The program that measures entry parity INSIDE a tree.
#:
#: Kept as source for the same reason ``bench_ab``'s worker is: it must run in
#: the tree being judged, and a helper file committed into that tree would be a
#: file the tree could change -- the measurement would then be made of the
#: instrument instead of the code. ``-P`` and ``PYTHONPATH`` are what make the
#: import land on the tree (``bench_ab.subprocess_runner`` explains the same
#: two lines; a workspace that is itself a copy of the repository would
#: otherwise import the agent as the agent under test).
_PARITY_WORKER = r'''
import json, os, sys
payload = {"error": "", "delfin_file": "", "entries": {}}
task_id, model, provider, backend, repeats, out_path = sys.argv[1:7]
try:
    import delfin
    payload["delfin_file"] = os.path.realpath(delfin.__file__)
    from delfin.agent import bench_gate as bg
    from delfin.agent import benchmark as bm
    from delfin.agent import benchmark_runner as br
    task = next((t for t in bm.load_tasks() if t.id == task_id), None)
    if task is None and bg.SUITE_FILE:
        task = next((t for t in bm.load_tasks(bg.SUITE_FILE)
                     if t.id == task_id), None)
    if task is None:
        raise RuntimeError("task %r is not in the suite this tree carries"
                           % task_id)
    for entry in bg.ENTRIES:
        # The TREE's own entry driver, from the TREE's bench_gate: this is the
        # whole point of running here rather than in the caller.
        result = br.run_task(task, model=model, backend=backend or "api",
                            provider=provider, repeats=int(repeats),
                            run_once=bg.entry_run_once(entry))
        flags = list(getattr(result, "per_run_success", None) or [])
        unmeasured = bool(getattr(result, "unmeasured", False)) or not flags
        payload["entries"][entry] = {
            "passes": [] if unmeasured else [bool(x) for x in flags],
            "unmeasured": max(1, int(getattr(result, "n_samples", 1) or 1))
                          if unmeasured else 0,
            "error": str(getattr(result, "error", "") or "")[:400],
            "model": str(getattr(result, "model", "") or ""),
        }
except BaseException as exc:
    payload["error"] = ("%s: %s" % (type(exc).__name__, exc))[:400]
finally:
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
'''


def compare_entries_in_tree(task: Any, tree: Path | str, *, model: str,
                            repeats: int = MIN_REPEATS, provider: str = "",
                            backend: str = "api",
                            timeout_s: float = 3600.0) -> _ab.TaskAB:
    """The same parity pair, measured by the TREE's own code in a subprocess.

    WHY THIS EXISTS, AND WHAT THE IN-PROCESS VERSION CANNOT DO. Parity is a
    claim about the code being landed, and a row is read as one. But
    ``delfin`` is already imported by the gate's process, so ``compare_entries``
    chdir-ing into the branch's worktree still runs the GATE'S turn drivers: the
    row reported what two front doors did on somebody else's code, printed
    against the branch. A `cd` does not rebind an imported module -- the same
    defect ``bench_ab.subprocess_runner`` documents for the A/B sides, and the
    same fix: a subprocess whose ``PYTHONPATH`` is the tree, whose cwd is the
    tree, and whose fresh ``HOME`` hides whatever state the gate's own home
    carries.

    The import is CHECKED, not assumed: a worker that imported ``delfin`` from
    anywhere but ``tree`` refuses, because two runs of one tree with a foreign
    code base underneath is the measurement-of-the-wrong-tree defect arriving
    quietly, with plausible numbers.

    This is the SPENDING half of the parity measurement. It is reached only
    from the gate's caller once the spend is confirmed (``cli_gate`` refuses
    without ``--yes``); a caller that has not confirmed passes no tree and gets
    the abstention ``_parity_rows`` states, so an unasked turn cannot start
    here.
    """
    if repeats < MIN_REPEATS:
        repeats = MIN_REPEATS
    directory = Path(tree).expanduser()
    if not directory.is_dir():
        raise ValueError(f"the tree to measure parity in does not exist: {directory}")
    import tempfile

    with tempfile.TemporaryDirectory(prefix="parity-home-") as h:
        home = Path(h)
        out = home / "parity.json"
        cmd = [sys.executable, "-P", "-c", _PARITY_WORKER,
               str(getattr(task, "id", "")), model, provider, backend,
               str(max(1, int(repeats))), str(out)]
        proc = subprocess.run(
            cmd, cwd=str(directory),
            env=_ab._child_env(directory, home, "", "", provider=provider),
            capture_output=True, text=True, timeout=timeout_s)
        payload: dict[str, Any] = {}
        try:
            payload = json.loads(out.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            payload = {"error": ("the parity worker wrote no result (exit %s): %s"
                                 % (proc.returncode,
                                    ((proc.stderr or proc.stdout or "")
                                     .strip()[-400:]))[:400])}
    imported = str(payload.get("delfin_file") or "")
    if imported and not Path(imported).resolve().is_relative_to(
            directory.resolve()):
        raise ValueError(
            f"the parity worker imported delfin from {imported}, which is not "
            f"in {directory} -- the row would report another tree's answer")
    error = str(payload.get("error") or "")
    sides: dict[str, _ab.SideResult] = {}
    for entry in ENTRIES:
        got = (payload.get("entries") or {}).get(entry) or {}
        sides[entry] = _ab.SideResult(
            passes=[bool(x) for x in (got.get("passes") or [])],
            unmeasured=int(got.get("unmeasured") or 0),
            # A worker that died before an entry ran leaves the reason on both
            # sides: the question was never put, and ``parity_row`` reads an
            # empty pass list plus an error as exactly that.
            errors=[str(got.get("error") or "") or error][:1]
                    if (got.get("error") or error) else [],
            model=str(got.get("model") or model),
            task_digest=_ab.task_digest(task),
        )
    return _ab.TaskAB(task_id=f"{task.id}[{ENTRIES[0]}|{ENTRIES[1]}]",
                      base=sides[ENTRIES[0]], head=sides[ENTRIES[1]],
                      selection_rule="entry parity (chat -p vs REPL), "
                                     "measured in the branch's tree")


def compare_entries(task: Any, *, model: str, repeats: int = MIN_REPEATS,
                    provider: str = "", backend: str = "api",
                    engine_factory: Any = None,
                    run_task: Optional[Callable[..., Any]] = None,
                    tree: Path | str | None = None
                    ) -> _ab.TaskAB:
    """One task through ``chat -p`` and through the REPL, as a pair.

    Parity is not base-vs-head: the code is the same tree, the ENTRY differs.
    So this is a second use of the same comparison, with the two sides being
    the two front doors, and the same interval decides. A pair that lands on
    ``regressed`` means the two doors answer one question differently.

    ``run_task`` is the product's own single-task runner, whose ``run_once``
    keyword is the documented seam for the turn driver
    (benchmark_runner.py:1504, defaulting to ``cli._run_once``).

    ``tree`` is the working directory and fixture source of the attempt. The
    runner is IN-PROCESS: ``delfin`` is already imported, so the turn drivers
    that run are the ones of the checkout that started the gate, not the
    branch's. A parity row therefore measures that checkout's two front doors
    on the branch's fixtures, and the row says so; running the turn in a
    subprocess inside the branch tree would be needed to measure the branch's
    own code. Parity is kept out of the gate's exit code for that reason.
    """
    if repeats < MIN_REPEATS:
        repeats = MIN_REPEATS
    if run_task is None:
        from .benchmark_runner import run_task as run_task  # noqa: F401

    # Everything inside this block runs with ``tree`` as the working directory
    # and first on the import path. Both halves matter: the runner resolves the
    # task's workspace relative to the CWD, and a fresh `python -c`-style
    # import of `delfin` would otherwise find the gate's own checkout. The
    # previous value is restored in a `finally`, so a caller is never left in a
    # directory it did not choose.
    directory = Path(tree).expanduser() if tree else None
    saved_cwd = os.getcwd()
    saved_path = list(sys.path)
    try:
        if directory is not None:
            if not directory.is_dir():
                raise ValueError(
                    f"the tree to measure parity in does not exist: "
                    f"{directory}")
            sys.path.insert(0, str(directory))
            os.chdir(str(directory))
        sides: dict[str, _ab.SideResult] = {}
        for entry in ENTRIES:
            result = run_task(task, model=model, backend=backend,
                              provider=provider, repeats=repeats,
                              engine_factory=engine_factory,
                              run_once=entry_run_once(entry))
            flags = list(result.per_run_success or [])
            side = _ab.SideResult(
                passes=[] if result.unmeasured else flags,
                unmeasured=(int(result.n_samples or 1) if result.unmeasured
                            else 0),
                errors=[str(result.error or "")][:1] if result.error else [],
                model=str(result.model or model),
                task_digest=_ab.task_digest(task),
            )
            # bench_ab's pair has a fixed (base, head) order; here base is the
            # first entry and head the second, so a `regressed` verdict means
            # the REPL passes less often than `chat -p`.
            sides[entry] = side
    finally:
        os.chdir(saved_cwd)
        sys.path[:] = saved_path

    return _ab.TaskAB(task_id=f"{task.id}[{ENTRIES[0]}|{ENTRIES[1]}]",
                      base=sides[ENTRIES[0]], head=sides[ENTRIES[1]],
                      selection_rule="entry parity (chat -p vs REPL)")


def parity_row(pair: _ab.TaskAB, task_id: str = "") -> GateRow:
    """A parity pair as a landing row.

    Parity is symmetric, so BOTH directions are a defect: if the REPL answers
    worse than ``chat -p`` or better, one of the two doors is wrong. The row
    is therefore WORSE on a regression in either direction, and the reason
    names the two entries rather than main and the branch.

    ``task_id`` names the row. One parity task produces TWO rows -- the scored
    base-vs-head one and this entry-vs-entry one -- and a parity task's id
    already contains the word ``parity``, so ``area`` cannot tell them apart and
    a bare id makes the printout show one task twice with two different
    verdicts. The suffix says which question a row answers.
    """
    row_id = task_id or pair.task_id
    lo, hi = pair.interval
    base, head = pair.base, pair.head
    if not base.measured or not head.measured:
        return GateRow(task_id=row_id, area="parity", decision=ABSTAIN,
                       reason="one entry point measured nothing",
                       abstained=int(base.unmeasured) + int(head.unmeasured))
    verdict = pair.verdict
    if verdict == _ab.VERDICT_UNMEASURED:
        decision, reason = ABSTAIN, "one entry point measured nothing"
    elif verdict == _ab.VERDICT_NO_DIFFERENCE:
        decision = PASS
        reason = (f"chat -p {base.n_pass}/{base.measured}, REPL "
                  f"{head.n_pass}/{head.measured}; the interval "
                  f"[{lo:+.2f}, {hi:+.2f}] contains zero, so the two entry "
                  "points answer the same question the same way")
    else:
        decision = PARITY_WORSE
        reason = (f"chat -p {base.n_pass}/{base.measured} vs REPL "
                  f"{head.n_pass}/{head.measured}; the interval "
                  f"[{lo:+.2f}, {hi:+.2f}] excludes zero, so the same task "
                  "through the two entry points does NOT give the same "
                  "outcome")
    return GateRow(task_id=row_id, area="parity", decision=decision,
                   reason=reason, n_base=base.measured, n_head=head.measured,
                   pass_base=base.n_pass, pass_head=head.n_pass,
                   interval=(lo, hi))


# ---------------------------------------------------------------------------
# The printout
# ---------------------------------------------------------------------------

_DECISION_WIDTH = len(PARITY_WORSE)

#: The id column sizes itself to the ids it is actually printing (see
#: format_gate_report): the fixed suite's ids run to 55 characters, and a
#: parity row adds ENTRY_SUFFIX on top of that. The floor keeps a one-short-id
#: report from collapsing the column; the ceiling keeps a pathological id from
#: pushing the numbers off the screen — and a truncated id is still shown with
#: its full text in the per-row reason block below the table.
_ID_COLUMN_MIN = 24
_ID_COLUMN_MAX = 78


def format_gate_report(rep: GateReport) -> str:
    """The table a person reads. The rule comes before the numbers, because
    a PASS column without its rule is just an opinion."""
    lines: list[str] = []
    lines.append("FOUNDATION GATE")
    lines.append(f"  task list   : suite version {rep.suite_version}"
                 f"  ({len(rep.rows)} tasks)")
    lines.append(f"  sides       : {rep.base_ref}"
                 f"{' (' + rep.base_commit[:12] + ')' if rep.base_commit else ''}"
                 f"  vs  {rep.head_ref}"
                 f"{' (' + rep.head_commit[:12] + ')' if rep.head_commit else ''}")
    lines.append(f"  model       : {rep.model or '(none given)'}")
    lines.append(f"  repeats/side: {rep.repeats}")
    lines.append(f"  worse rule  : {WORSE_RULE}")
    if rep.refused:
        lines.append("")
        lines.append("REFUSED — the two sides were not measured as one pair:")
        lines.append(f"  {rep.refused}")
        return "\n".join(lines)

    pop = rep.population
    lines.append(
        f"  population  : {pop['measured']} of {pop['tasks']} tasks "
        f"measured, {pop['abstained']} abstained, "
        f"{pop['refused']} refused (never put), "
        f"{pop['cost_flagged']} cost-flagged (not gating)")
    lines.append("")
    # The id column is as wide as the longest id ACTUALLY measured, so two
    # rows of one task can never print as the same truncated id. A fixed 44
    # did: the fixed suite's own ids run to 55 characters, and a parity task
    # adds the entry suffix on top of that.
    id_width = min(_ID_COLUMN_MAX,
                   max(_ID_COLUMN_MIN,
                       max((len(r.task_id) for r in rep.rows), default=0)))
    header = (f"  {'task':<{id_width}} {'area':<12} "
              f"{'decision':<{_DECISION_WIDTH}} "
              f"{'main':>8} {'branch':>8}  {'in tok':>7} {'calls':>6} "
              f"{'sec':>6}")
    lines.append(header)
    lines.append("  " + "-" * (len(header) - 2))
    for r in rep.rows:
        lines.append(
            f"  {r.task_id:<{id_width}} {r.area:<12} "
            f"{r.decision:<{_DECISION_WIDTH}} "
            f"{_fmt_rate(r.pass_base, r.n_base):>8} "
            f"{_fmt_rate(r.pass_head, r.n_head):>8}  "
            f"{_fmt_res(r.tokens):>7} {_fmt_res(r.tool_calls):>6} "
            f"{_fmt_res(r.seconds):>6}")
    lines.append("")
    for r in rep.rows:
        mark = {"WORSE": "✗", PARITY_WORSE: "✗", "PASS": "·",
                "BETTER": "+", ABSTAIN: "—", REFUSED: "!"}[r.decision]
        lines.append(f"  {mark} {r.task_id}: {r.reason}")
        if r.resource_flagged:
            lines.append("      cost: " + _cost_line(r))
    lines.append("")
    lines.append(f"  VERDICT: {rep.verdict}   (exit {rep.exit_code})")
    if rep.worse:
        lines.append("  worse tasks: " + ", ".join(r.task_id for r in rep.worse))
    if rep.flagged:
        lines.append("  cost-flagged (reported, not gating): "
                     + ", ".join(r.task_id for r in rep.flagged))
    return "\n".join(lines)


def _fmt_rate(passes: int, n: int) -> str:
    return f"{passes}/{n}" if n else "—"


def _fmt_res(row: Optional[ResourceRow]) -> str:
    if row is None or row.head_median is None:
        return "—"
    value = row.head_median
    text = f"{value:.0f}" if value >= 10 else f"{value:.1f}"
    return text + "*" if row.flag() else text


def _cost_line(r: GateRow) -> str:
    parts = []
    for label, row in (("input tokens", r.tokens), ("tool calls", r.tool_calls),
                       ("wall s", r.seconds)):
        if row is None:
            continue
        parts.append(f"{label} main median {_fmt_num(row.base_median)} "
                     f"(max {_fmt_num(row.base_max)}) vs branch median "
                     f"{_fmt_num(row.head_median)} [{row.granularity}]")
    return "; ".join(parts) or "no cost measured"


def _fmt_num(value: Optional[float]) -> str:
    if value is None:
        return "—"
    return f"{value:.0f}" if value >= 10 else f"{value:.2f}"


# ---------------------------------------------------------------------------
# The record
# ---------------------------------------------------------------------------


def write_record(rep: GateReport, path: Path | str) -> Path:
    """Keep the measurement. A gate decision that lives only in a terminal
    cannot be re-read by the next wave, and the package asks for a baseline
    on record."""
    p = Path(path).expanduser()
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rep.as_dict(), indent=2, ensure_ascii=False)
                 + "\n", encoding="utf-8")
    return p


# ---------------------------------------------------------------------------
# The CLI
# ---------------------------------------------------------------------------


def _ref_resolves(ref: str, cwd: Path | str | None = None) -> bool:
    """Does git name a commit for ``ref`` here? False when nothing answers.

    The same question and the same recipe the measurement asks before it builds
    a worktree for a side (``bench_ab.resolve_commit``:
    ``rev-parse --verify --quiet <ref>^{commit}``), run through ``safe_git`` so
    a repository's own config cannot turn the lookup into a program call.
    """
    from . import safe_git
    try:
        proc = safe_git.run(["rev-parse", "--verify", "--quiet",
                             f"{ref}^{{commit}}"],
                            str(cwd) if cwd is not None else os.getcwd())
    except Exception:                                          # noqa: BLE001
        return False
    if int(getattr(proc, "returncode", 1) or 0) != 0:
        return False
    return bool(str(getattr(proc, "stdout", "") or "").strip())


def _is_branch_form(args: Any) -> bool:
    """Is this ``bench gate <branch>`` or the older ``bench gate <run.json>``?

    A positional naming an EXISTING file is a run file, which is the old
    code's own question (cli_bench.py ``_resolve_run_file`` checks existence
    too), so no existing invocation changes meaning.

    For a name that is NO file, the spelling decides nothing -- git does. A
    positional is a branch form only when a commit answers for it here
    (:func:`_ref_resolves`), the same check the measurement makes before it
    builds a worktree. A suffix rule failed this once, and the failure is the
    reason this is not one: the typo of a run file, ``runs/x.jsoon``, ends in
    neither ``.json`` nor ``.jsonl``, so it was judged a branch form and the
    caller was told to re-run with ``--yes`` -- a spend confirmation for a ref
    that does not exist. The honest answer to that name is "no run file and no
    ref by that name", which is what the caller now gets.
    """
    if str(getattr(args, "branch", "") or "").strip():
        return True
    raw = str(getattr(args, "run", "") or "").strip()
    if not raw:
        return False
    if Path(raw).expanduser().exists():
        return False
    return _ref_resolves(raw)


def _default_out_path() -> Path:
    """Where the record goes when ``--out`` is not given: the land stage's path.

    Read from ``swarm.land.GATE_RECORD`` -- the module that READS the file --
    so there is one spelling of it. Falls back to the same literal only when
    that module cannot be imported, which is a tree without a swarm package and
    therefore without a land stage to report to.
    """
    try:
        from .swarm import land as _land
        rel = str(_land.GATE_RECORD)
    except Exception:                                          # noqa: BLE001
        rel = "test-evidence/foundation-gate.json"
    return Path(os.getcwd()) / rel


def cli_gate(args: Any) -> int:
    """``bench gate <branch>`` through the real CLI entry point."""
    branch = (str(getattr(args, "branch", "") or "").strip()
              or str(getattr(args, "run", "") or "").strip())
    base = str(getattr(args, "base", "") or "origin/main").strip()
    model = str(getattr(args, "model", "") or "").strip()
    if not branch:
        print("bench gate: name the branch to judge, e.g. "
              "`delfin-agent bench gate feat/cache --model <model> --yes`",
              file=sys.stderr)
        return 2
    # THE SPEND CONFIRMATION, and why it is structural rather than a courtesy.
    # api_client.py admits `bench gate <positional>` to the bash gate without
    # asking, because that verb used to be a pure file comparison. This form
    # runs a whole suite of model calls on EACH side. So the branch form
    # refuses unless `--yes` is present, and `--yes` is deliberately absent
    # from the read-only entry's flag list: any command that can reach this
    # line with a branch has already failed the read-only pattern and been
    # asked. A command that runs unasked therefore cannot spend.
    if not bool(getattr(args, "yes", False)):
        print(f"bench gate: judging {branch} against {base} runs the "
              f"foundation suite on BOTH sides with a real model — that "
              "spends API calls, so it is not a read-only command. Re-run "
              "with --yes to confirm.",
              file=sys.stderr)
        return 2
    if not model:
        # bench_ab refuses a pair whose sides resolve different models, and
        # guessing one here would spend somebody's quota under a name nobody
        # chose. Refuse with the reason instead.
        print("bench gate: --model is required. Each side runs that model "
              "the requested number of times; a gate that guessed one would "
              "report a comparison of two models as a test of the code.",
              file=sys.stderr)
        return 2
    try:
        suite_version = suite_declared().get("suite_version", 0)
    except Exception:
        suite_version = 0
    print(f"bench gate: suite v{suite_version}, {base} vs {branch}, "
          f"model {model} — this makes model calls on both sides.")

    # The person said --yes, so the measurement may spend. The parity rows are
    # measured INSIDE each side's worktree by `compare_entries_in_tree` -- a
    # subprocess running the branch's own `delfin` -- and no runner is handed
    # over here on purpose: an in-process runner would use the `delfin` this
    # process already imported, which is the checkout the gate was STARTED
    # from, so the row would report two front doors of somebody else's code
    # against the branch being judged. Without `--yes` this line is never
    # reached (`cli_gate` returns 2 above), so the spending path stays behind
    # the confirmation.
    try:
        rep = gate(repo=os.getcwd(), branch=branch, base=base,
                   repeats=int(getattr(args, "repeats", MIN_REPEATS)
                               or MIN_REPEATS),
                   model=model,
                   provider=str(getattr(args, "provider", "") or ""),
                   backend=str(getattr(args, "backend", "") or "api"),
                   # No runner, and the tree measurement switched ON: this is
                   # the product path, reached only after `--yes`. See the
                   # comment above -- handing a runner in here is the defect
                   # this package fixes, and `--yes` above is what makes the
                   # spend deliberate.
                   parity_in_tree=True,
                   # The record is where the land stage looks for it unless
                   # the person names another path: `--out` was optional and
                   # defaulted to writing NOTHING, so the one consumer of this
                   # measurement would have read "not measured" on every branch
                   # that ran the gate correctly. `land.GATE_RECORD` is imported
                   # rather than repeated, so writer and reader cannot drift.
                   out_path=str(getattr(args, "out", "") or _default_out_path()))
    except FileNotFoundError as exc:
        print(f"bench gate: {exc}", file=sys.stderr)
        return 2
    except ValueError as exc:
        print(f"bench gate: {exc}", file=sys.stderr)
        return 2

    if getattr(args, "json", False):
        print(json.dumps(rep.as_dict(), indent=2, ensure_ascii=False))
    else:
        print()
        print(format_gate_report(rep))
    return rep.exit_code
