"""A before/after benchmark measurement that states its own noise.

Input: two git refs, a task selection, a repeat count. Output: per task, the
pass rate on each side, the difference between them, and an INTERVAL on that
difference -- plus the interval's containment of zero, read out as
``no measurable difference`` when it holds.

WHY THIS EXISTS. The package apparatus could compare two persisted runs
(``benchmark.ab_compare``) and schedule a nightly round (``bench_watch``), but
nothing ran the SAME task N times on EACH side of a change. A comparison of one
run against one run cannot separate an improvement from noise: an agent that
passes 1 of 1 and an agent that passes 3 of 3 are the same measurement, and the
first would have been reported as the better one. Three times in one wave the
baseline was already right and a single probe said otherwise.

THE FOUR THINGS THAT MAKE A PAIR VALID, and are enforced here rather than
assumed:

* one change            -- the sides are the base and head commits, each its
                           own worktree, so the code differs by exactly the
                           branch and by nothing else;
* one instrument        -- same model, same sampling, same task set, same
                           repeats. A differing model or a differing task TEXT
                           is REFUSED, not averaged (see ``AbRefused``);
* one population        -- the same task ids on both sides, and a task that was
                           not measured on a side is reported as not measured,
                           never as a failure;
* a stated error bar    -- the interval below, printed with its method and the
                           reason it was chosen, because an interval whose
                           method is unstated is not evidence.

WHAT IS NOT CLAIMED. The sampling parameters are ASKED of the endpoint, and an
endpoint may refuse them (``sampling.REFUSED``); the report says so rather than
calling the pair deterministic. Repeats reduce noise, they do not remove it,
and at ``--repeat 3`` the interval is wide -- that width IS the finding.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Optional, Sequence

#: Two-sided interval, the same z ``benchmark.wilson_interval`` uses for
#: ``success_rate``. Kept here as a named constant so the report can state it.
Z = 1.96

#: How a difference of proportions gets its interval. Stated, not implied: the
#: whole point of the verb is that a reader can check the arithmetic.
INTERVAL_METHOD = (
    "Newcombe hybrid score interval (method 10) on the difference of two "
    "Wilson score intervals, z=1.96"
)
INTERVAL_WHY = (
    "Wilson per side because at --repeat 3 a normal-approximation interval "
    "runs outside [0,1] and collapses at 0/3 and 3/3; Newcombe on the "
    "difference because it is closed-form (no RNG, so the same counts give the "
    "same interval -- reproducible without a seed) and is built from the same "
    "Wilson intervals this repository already uses for success_rate. A "
    "bootstrap over three binary outcomes has four distinct values and would "
    "resample the grid, not the data. The price is slight conservatism at tiny "
    "N, which is the direction an under-powered comparison should err."
)

#: The words a covered zero is reported with. A constant because it is a
#: contract: a summary that says "improved" beside an interval containing 0 is
#: the defect this module was written against.
NO_DIFFERENCE = "no measurable difference"

# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------


def newcombe_interval(pass_a: int, n_a: int, pass_b: int, n_b: int,
                      z: float = Z) -> tuple[float, float]:
    """Interval on ``p_b - p_a`` from the two Wilson intervals (Newcombe 1998).

    ``pass_a``/``n_a`` is the base side, ``pass_b``/``n_b`` the head side, so a
    positive difference means the head passed more. Newcombe's construction
    (method 10 in the paper) is

        l = d - sqrt((p_a - l_a)^2 + (u_b - p_b)^2)
        u = d + sqrt((u_a - p_a)^2 + (p_b - l_b)^2)

    with ``d = p_b - p_a`` and ``[l_x, u_x]`` the Wilson interval of side x.

    An empty side carries no information: the answer is the whole possible
    range of a difference of proportions, ``(-1, 1)``, not a narrower one and
    not a crash. That interval contains 0, so an empty side can never be read
    as a change -- which is the correct statement about a side nobody measured.
    """
    if n_a <= 0 or n_b <= 0:
        return -1.0, 1.0
    from .benchmark import wilson_interval

    la, ua = wilson_interval(int(pass_a), int(n_a), z)
    lb, ub = wilson_interval(int(pass_b), int(n_b), z)
    pa = pass_a / n_a
    pb = pass_b / n_b
    d = pb - pa
    lo = d - math.sqrt((pb - lb) ** 2 + (ua - pa) ** 2)
    hi = d + math.sqrt((ub - pb) ** 2 + (pa - la) ** 2)
    return max(-1.0, lo), min(1.0, hi)


#: A verdict. ``no difference`` is its own word on purpose -- "the difference is
#: 0" and "the difference is not resolvable" are different claims and a run at
#: N=3 almost never supports the first.
VERDICT_IMPROVED = "improved"
VERDICT_REGRESSED = "regressed"
VERDICT_NO_DIFFERENCE = "no difference"
VERDICT_UNMEASURED = "not measured"

#: Per-task ledger categories (``TaskAB.ledger``). Totals alone hide what the
#: study of self-evolving loops measured: re-running an UNCHANGED version
#: flipped 3-10% of per-task outcomes, and most accepted "improvements" sat
#: inside that noise. A comparison therefore names WHAT happened to each task
#: -- repaired, regressed, stable, or flipped by noise -- before it is allowed
#: to call the pair better or worse (``ABReport.decision``).
LEDGER_REPAIRED = "repaired"
LEDGER_REGRESSED = "regressed"
LEDGER_STABLE_PASS = "stable-pass"
LEDGER_STABLE_FAIL = "stable-fail"
#: The noise bucket: measured on both sides, neither reliably passing nor
#: reliably failing, and not moved with an interval that excludes zero --
#: exactly the band where re-running unchanged code flips outcomes.
LEDGER_FLIPPED = "flipped"

#: Acceptance verdicts (``ABReport.decision``). "not shown" is its own word:
#: the change may still be better, but this measurement did not show it.
DECISION_BETTER = "better"
DECISION_WORSE = "worse"
DECISION_NOT_SHOWN = "not shown"

#: The level the paired sign test decides at. Stated, not implied: 0.05 is the
#: conventional two-word boundary between "shown" and "not shown", and a reader
#: who wants a stricter study can read ``decision["p_value"]`` and apply their
#: own. It is a module constant so the report and its tests name the same one.
DECISION_ALPHA = 0.05

#: The smallest number of MOVED tasks a one-sided sign test can call at
#: ``DECISION_ALPHA``: 5 moved tasks with 5 up is p = 1/32 = 0.031, 4 moved with
#: 4 up is p = 1/16 = 0.0625. Named so the refusal can tell a person their study
#: is too small to decide, rather than leaving them with a silent "not shown".
MIN_SIGNED_MOVES = 5

#: The smallest baseline this instrument accepts. One task's flip rate is 0 or
#: 1 -- one coin toss, not a rate -- so an ``--noise-from`` file measured on one
#: task says nothing about how much the instrument churns.
MIN_BASELINE_TASKS = 2


def exact_sign_p(n_up: int, n_moved: int) -> float:
    """One-sided exact sign-test p: this many (or more) upward moves out of n.

    The paired sign test's null is that a moved task is equally likely to move
    either way, so under it the number of upward moves is Binomial(n, 1/2) and
    ``P(X >= n_up) = sum_{k=n_up}^{n} C(n,k) / 2**n``. Exact, not asymptotic:
    at the sizes this instrument runs at a normal approximation is the thing
    that made the old rule miscalibrated. Closed form, no RNG -- the same counts
    always give the same p, so a report is reproducible without a seed.
    """
    n = int(n_moved)
    k = int(n_up)
    if n <= 0 or k <= 0:
        return 1.0
    if k > n:
        return 0.0
    tail = sum(math.comb(n, i) for i in range(k, n + 1))
    return min(1.0, tail / 2.0 ** n)



@dataclass
class SideResult:
    """What one side's attempts on one task came back with."""

    passes: list[bool] = field(default_factory=list)
    unmeasured: int = 0
    errors: list[str] = field(default_factory=list)
    model: str = ""
    task_digest: str = ""
    module_file: str = ""
    worktree: str = ""
    # What the attempts COST, one entry per attempt that ran: input tokens,
    # tool calls, wall seconds. Empty by default, so every existing
    # construction and every existing verdict is unchanged — the pass/fail
    # arithmetic above never reads them. They exist because a landing gate
    # reports cost alongside correctness (package b1: per task, pass rate,
    # input tokens, tool calls and wall time, with the population), and a
    # median-over-repeats alone cannot say what main's run-to-run spread was:
    # only the per-attempt values can, and the spread is what a cost flag is
    # measured against. ``bench_gate`` reads them; nothing here decides with
    # them.
    tokens: list[float] = field(default_factory=list)
    tool_calls: list[float] = field(default_factory=list)
    seconds: list[float] = field(default_factory=list)

    @property
    def measured(self) -> int:
        return len(self.passes)

    @property
    def n_pass(self) -> int:
        return sum(1 for p in self.passes if p)

    @property
    def rate(self) -> Optional[float]:
        return (self.n_pass / self.measured) if self.measured else None


@dataclass
class TaskAB:
    """One task's paired comparison, with everything the reader needs."""

    task_id: str
    base: SideResult
    head: SideResult
    selection_rule: str = ""

    @property
    def diff(self) -> Optional[float]:
        if self.base.rate is None or self.head.rate is None:
            return None
        return self.head.rate - self.base.rate

    @property
    def interval(self) -> tuple[float, float]:
        return newcombe_interval(self.base.n_pass, self.base.measured,
                                 self.head.n_pass, self.head.measured)

    @property
    def verdict(self) -> str:
        if self.base.rate is None or self.head.rate is None:
            return VERDICT_UNMEASURED
        lo, hi = self.interval
        if lo <= 0.0 <= hi:
            return VERDICT_NO_DIFFERENCE
        return VERDICT_IMPROVED if lo > 0.0 else VERDICT_REGRESSED

    @property
    def ledger(self) -> str:
        """What happened to THIS task, in one of five named states.

        ``repaired`` / ``regressed`` require the interval on this task's own
        difference to exclude zero -- a repair is shown, not guessed.
        ``stable-pass`` / ``stable-fail``: every attempt agreed on both sides.
        Everything else measured is ``flipped``: it lives in the band where
        an unchanged version still moves outcomes, so it counts toward the
        noise tolerance and toward neither repairs nor regressions.
        """
        if self.base.rate is None or self.head.rate is None:
            return VERDICT_UNMEASURED
        b, h = self.base.passes, self.head.passes
        if all(b) and all(h):
            return LEDGER_STABLE_PASS
        if not any(b) and not any(h):
            return LEDGER_STABLE_FAIL
        if self.verdict == VERDICT_IMPROVED:
            return LEDGER_REPAIRED
        if self.verdict == VERDICT_REGRESSED:
            return LEDGER_REGRESSED
        return LEDGER_FLIPPED

    @property
    def move(self) -> Optional[int]:
        """How many attempts this task gained the head side, or None.

        The signed difference in PASS COUNTS, not in rates: it is the quantity
        the paired sign test ranks, and it needs both sides measured over the
        SAME attempt count. A pair whose two sides ran a different number of
        attempts (one stalled) carries no comparable move -- returning None
        rather than a number computed across a shrinking denominator, because a
        stall in the environment is not evidence about the model.
        """
        if not self.base.measured or not self.head.measured:
            return None
        if self.base.measured != self.head.measured:
            return None
        return self.head.n_pass - self.base.n_pass

    def as_dict(self) -> dict[str, Any]:
        lo, hi = self.interval
        return {
            "task_id": self.task_id,
            "n_base": self.base.measured,
            "n_head": self.head.measured,
            "pass_base": self.base.n_pass,
            "pass_head": self.head.n_pass,
            "rate_base": self.base.rate,
            "rate_head": self.head.rate,
            "diff": self.diff,
            "interval_low": lo,
            "interval_high": hi,
            "contains_zero": lo <= 0.0 <= hi,
            "verdict": self.verdict,
            "ledger": self.ledger,
            "unmeasured_base": self.base.unmeasured,
            "unmeasured_head": self.head.unmeasured,
            "task_digest": self.base.task_digest,
            "selection_rule": self.selection_rule,
            "errors": (self.base.errors + self.head.errors)[:6],
        }


class AbRefused(RuntimeError):
    """The two sides are not a pair, so no difference is reported.

    Raised for a differing MODEL and for a differing TASK (same id, a different
    question). Each of those makes the difference between the sides the wrong
    difference: it would be read as the effect of the change when it is the
    effect of the instrument.

    NOT raised for a differing sampling seed. The seed is GIVEN to both sides
    through ``DELFIN_SAMPLING_SEED``, so the two are asked for the same sample;
    whether an endpoint honoured it is reported, not compared. The docstring
    used to list a seed mismatch as a refusal while no code checked one, which
    is a promise a reader would rely on.
    """


# ---------------------------------------------------------------------------
# Task selection: two routes, each one stated
# ---------------------------------------------------------------------------

#: Changed file -> the capability it touches. Ordered: the first matching rule
#: wins, so the specific patterns sit above the general ones. ``rule`` is the
#: capability name that appears in the report, and ``select`` is the strategy:
#: ``"suite"`` takes everything (the turn path is every task's path),
#: ``"skill:<name>"`` and ``"specialist"`` and ``"file:<path>"`` narrow.
_CHANGE_RULES: tuple[tuple[str, str, str], ...] = (
    # A packaged skill: the tasks that declare it are the ones that exercise it.
    (r"^delfin/agent/pack/skills/(?P<skill>[A-Za-z0-9_\-]+)\.md$",
     "skill", "skill"),
    # A specialist preset (or the registry that builds the presets): the tasks
    # whose prompt asks for a sub-agent are the ones that reach it.
    (r"^delfin/agent/pack/agents/", "specialist", "specialist"),
    (r"^delfin/agent/subagents\.py$", "specialist", "specialist"),
    # One benchmark suite file: exactly the tasks it defines.
    (r"^delfin/agent/pack/benchmark/(?P<file>[A-Za-z0-9_\-]+\.ya?ml)$",
     "task-pack", "file"),
    # The measurement code itself: every task is graded by it, so every task is
    # evidence about it.
    (r"^delfin/agent/bench", "bench", "suite"),
    (r"^delfin/agent/benchmark", "bench", "suite"),
    # The turn path: every task goes through it.
    (r"^delfin/agent/(api_client|engine|tool_catalog|prompt_loader)\.py$",
     "turn-path", "suite"),
    (r"^delfin/agent/cli\.py$", "turn-path", "suite"),
    # The evolving memory: every task's context may carry a memory note, so a
    # change here reaches the whole suite -- the conservative reading, said
    # as a named capability so the report shows the reach before acceptance.
    (r"^delfin/agent/(memory_store|memory_distill|memory_tidy|memory_nudge"
     r"|project_memory|swarm_memory|refusal_memory)\.py$",
     "memory", "suite"),
    # Shared prompt addenda (principles, playbooks) ride into every turn.
    (r"^delfin/agent/pack/shared/", "shared-prompt", "suite"),
)


def _pack_dir() -> Path:
    """The directory the packaged benchmark suites live in.

    Read from the loader's own constant so it moves when the loader moves; the
    derivation is the fallback for a build that renames it. Two rules for one
    location would be a defect, so the loader's answer is used when present.
    """
    from . import benchmark as bm
    default = getattr(bm, "_DEFAULT_TASKS_PATH", None)
    if default is not None:
        return Path(default).parent
    return Path(bm.__file__).resolve().parent / "pack" / "benchmark"


def task_metadata(pack_dir: Path | str | None = None) -> dict[str, dict[str, str]]:
    """``{task_id: {"file": <yaml name>, "skill": <skill name>}}``.

    Read from the suite files, not from :class:`~.benchmark.Task`: ``skill`` is
    a key the task file carries for a human and a selection rule, and
    ``_coerce_task`` deliberately drops it (it changes nothing about how the
    task runs). Reading it here keeps that drop and still lets ``--changes``
    find the tasks a skill change affects.

    ``pack_dir`` defaults to the INSTALLED pack. A caller comparing two refs of
    a checkout can pass that checkout's own ``pack/benchmark`` so the selection
    describes the trees being measured rather than the one running the command.

    Unreadable or malformed files are skipped: a selection route that crashes
    on one bad suite file would take the whole verb down.
    """
    out: dict[str, dict[str, str]] = {}
    try:
        import yaml as _yaml
    except ImportError:                                        # pragma: no cover
        return out
    base = Path(pack_dir) if pack_dir is not None else _pack_dir()
    for path in sorted(base.glob("tasks*.yaml")):
        try:
            raw = _yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        except (OSError, ValueError):
            continue
        items = raw.get("tasks") if isinstance(raw, dict) else raw
        if not isinstance(items, list):
            continue
        for item in items:
            if not isinstance(item, dict):
                continue
            tid = str(item.get("id") or "").strip()
            if not tid:
                continue
            out[tid] = {"file": path.name,
                        "skill": str(item.get("skill") or "").strip()}
    return out


def select_by_tags(tasks: Sequence[Any],
                   tags: Iterable[str]) -> tuple[list[Any], list[str]]:
    """Tasks whose ``behavior`` tag or ``task_class`` matches any of ``tags``.

    Both are capability words the suite already carries: ``behavior`` names the
    agent BEHAVIOUR a task measures (verify, plan, scout, ask, act -- see the
    ``tasks_auto_behavior.yaml`` family) and ``task_class`` names the work it
    belongs to (chemistry, office, generalist, ...). Matching is on the whole
    lowercased word, so ``plan`` does not select ``planning_notes``.

    Returns ``(selected, unmatched)``. The unmatched list is returned rather
    than dropped, for the reason ``benchmark.select_tasks`` gives: a typo that
    silently ran the rest reports a number for a question nobody asked.
    """
    wanted = {str(t).strip().lower() for t in tags if str(t).strip()}
    if not wanted:
        return [], []
    hit: set[str] = set()
    for task in tasks:
        words = {str(getattr(task, "behavior", "") or "").strip().lower(),
                 str(getattr(task, "task_class", "") or "").strip().lower()}
        matched = wanted & {w for w in words if w}
        if matched:
            hit.update(matched)
    selected = [
        t for t in tasks
        if ({str(getattr(t, "behavior", "") or "").strip().lower(),
             str(getattr(t, "task_class", "") or "").strip().lower()} & wanted)
    ]
    return selected, sorted(wanted - hit)


def select_by_changes(tasks: Sequence[Any],
                      changed: Iterable[str],
                      metadata: Optional[dict[str, dict[str, str]]] = None,
                      *,
                      pack_dir: Path | str | None = None,
                      ) -> tuple[list[tuple[Any, str]], list[str]]:
    """Tasks the changed files can be evidence about, each with its rule.

    ``changed`` is the list of files a branch changed, relative to the
    repository root. Each file is mapped through :data:`_CHANGE_RULES` to a
    capability and a selection strategy; the task then carries the capability
    and the file that selected it, so the report can say WHY a task ran.

    A changed file no rule covers selects the whole suite and says so: the
    conservative reading of "this change is somewhere under the agent" is that
    any task may be affected, and silently selecting nothing would report "no
    difference" over an empty population.

    Returns ``(selected, unmatched_files)``. ``unmatched_files`` is the
    fallback-triggered list -- named, because a rule table that quietly grows a
    catch-all is a rule table nobody has to maintain.
    """
    import re

    meta = (metadata if metadata is not None
            else task_metadata(pack_dir))
    by_id = {str(getattr(t, "id", "")): t for t in tasks}
    chosen: dict[str, str] = {}
    unmatched: list[str] = []
    for rel in changed:
        rel = str(rel or "").strip()
        if not rel:
            continue
        rule_name = ""
        for pattern, capability, strategy in _CHANGE_RULES:
            m = re.match(pattern, rel)
            if not m:
                continue
            rule_name = f"{capability} ({rel})"
            if strategy == "suite":
                for tid in by_id:
                    chosen.setdefault(tid, rule_name)
            elif strategy == "skill":
                skill = m.group("skill")
                for tid, info in meta.items():
                    if info.get("skill") == skill and tid in by_id:
                        chosen.setdefault(
                            tid, f"skill:{skill} ({rel})")
            elif strategy == "specialist":
                # A specialist change is reached by the tasks that DELEGATE:
                # the ones whose prompt names a sub-agent.
                for task in tasks:
                    prompt = str(getattr(task, "prompt", "") or "").lower()
                    if "subagent" in prompt or "sub-agent" in prompt:
                        chosen.setdefault(
                            str(task.id), f"specialist ({rel})")
            elif strategy == "file":
                name = m.group("file")
                for tid, info in meta.items():
                    if info.get("file") == name and tid in by_id:
                        chosen.setdefault(tid, f"task-pack:{name} ({rel})")
            break
        else:
            unmatched.append(rel)
            for tid in by_id:
                chosen.setdefault(tid, f"unmapped ({rel})")
    return [(by_id[tid], chosen[tid]) for tid in by_id if tid in chosen], unmatched


def changed_files(repo: Path | str, base: str, head: str) -> list[str]:
    """Files that differ between ``base`` and ``head``, via git.

    ``...`` (three dots) so the comparison is against the MERGE BASE: what the
    branch changed, not what the branch is behind by. A rebase onto a newer
    main otherwise reports every file main moved as if the branch had touched
    it.
    """
    from . import safe_git
    r = safe_git.run(["diff", "--name-only", f"{base}...{head}"], str(repo),
                     timeout=60)
    if r.returncode != 0:
        raise AbRefused(
            f"could not list the files between {base} and {head}: "
            f"{(r.stderr or '').strip()[:300]}")
    return [ln.strip() for ln in (r.stdout or "").splitlines() if ln.strip()]


# ---------------------------------------------------------------------------
# One side: its worktree and its attempts
# ---------------------------------------------------------------------------


@dataclass
class Side:
    """One side of the comparison: a ref, its commit, its worktree."""

    name: str
    ref: str
    commit: str
    path: Optional[Path] = None
    worktree: Any = None


def gate_refusal(opts: dict, repo: Path | str = ".") -> str:
    """Why ``bench ab --gate`` cannot decide with these options, or "".

    Asked BEFORE the run: each of these leaves the decision "not shown" by
    construction, so the gate could never fire and a collapse would exit 0
    after the whole budget was spent (measured: 8 of 8 tasks 3/3 -> 0/3,
    p_worse 0.0039, exit 0 without --noise-from, and again at --repeat 1).
    """
    try:
        base = resolve_commit(repo, str(opts.get("base") or ""))
        head = resolve_commit(repo, str(opts.get("head") or ""))
    except AbRefused as exc:
        return str(exc)
    if base == head and not opts.get("switch") and not opts.get("profile"):
        return ("--gate needs a comparison between two different commits; a "
                "same-commit run measures sampling noise and cannot decide "
                "acceptance either way")
    if not str(opts.get("noise_from") or "").strip():
        return ("--gate needs a measured noise baseline (--noise-from): "
                "without one every decision is 'not shown' and the gate "
                "could never refuse")
    if int(opts.get("repeat") or 0) < 2:
        return ("--gate needs --repeat 2 or more (3 is the smallest count "
                "that can label a realistic repair): at repeat 1 every "
                "decision is 'not shown'")
    return ""


def resolve_commit(repo: Path | str, ref: str) -> str:
    """The commit ``ref`` names, or :class:`AbRefused` naming the ref.

    Refused rather than defaulted: measuring a silent fallback (``HEAD`` when
    ``origin/main`` does not resolve) reports a difference against the wrong
    baseline, which is the failure this whole module exists to prevent.
    """
    from . import safe_git
    if not safe_git.is_repository(repo):
        # A copied tree has no refs and no remote, so "fetch it" is advice the
        # user cannot follow. Said separately, because the cause is different:
        # nothing is missing here, the comparison is simply not possible.
        raise AbRefused(
            f"{str(repo)!r} is not a git repository, so {ref!r} names no "
            f"commit. A comparison needs a checkout with both sides in it; a "
            f"copy of a tree has neither.")
    r = safe_git.run(["rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"],
                     str(repo), timeout=30)
    commit = (r.stdout or "").strip()
    if r.returncode != 0 or not commit:
        raise AbRefused(
            f"ref {ref!r} does not name a commit here. Fetch it, or name one "
            f"that exists; a comparison needs both sides.")
    return commit


def make_worktree(repo: Path | str, commit: str, *, parent: Path | str | None = None,
                  prefix: str = "ab"):
    """A fresh detached worktree at ``commit``. Returns the ``WorktreeInfo``.

    ``base_ref`` is the COMMIT, not the ref name: two sides of one change must
    be pinned to what was resolved, not to a name that could move under them
    between the two creations.
    """
    from . import worktree as _wt
    return _wt.enter_worktree(repo, branch_prefix=prefix, parent=parent,
                              base_ref=commit)


#: ``Task`` fields that annotate a task instead of asking it, and are
#: therefore outside its digest. Each side hashes its own task, so a field one
#: side's dataclass does not have would read as a changed question: every
#: comparison against a commit older than the field would be refused, and the
#: refusal would blame the task's text. Only fields that change nothing the
#: model is asked or judged on may be listed -- ``capability`` says which
#: product capability a task is meant to measure, which is bookkeeping about
#: the suite, not part of the question it puts to the model.
#:
#: The list is a deny-list on purpose. An allow-list would silently ignore a
#: field added later that DOES shape the question, and the refusal it guards
#: would stop firing exactly when it should.
#:
#: Defined above the worker source because the worker is standalone text that
#: cannot import this module; it is substituted into that text below, so there
#: is one list and no third place for the two copies of the rule to drift.
NOT_THE_QUESTION: tuple[str, ...] = ("capability",)

#: Where the landing gate's own fixed task list lives, as a string, so the
#: worker text can be told where to look a second time. Left EMPTY here and
#: filled from ``bench_gate`` when that module is importable — see
#: :func:`_suite_file_for_worker`. It is empty in the base worktree, whose tree
#: predates the gate entirely, and the worker then searches the default pack
#: only, exactly as before.
_GATE_SUITE_FILE = ""


def _suite_file_for_worker() -> str:
    """The foundation list's path, for the worker text: "" when there is none.

    Read from ``bench_gate`` rather than re-derived, because two rules for one
    location would drift the moment the gate moves the file. Imported lazily
    and guarded, because the base side of a comparison predates the module and
    a missing one is not an error — it is a tree with one place to look.
    """
    global _GATE_SUITE_FILE
    try:
        from . import bench_gate as _bg
        path = Path(_bg.SUITE_FILE)
    except Exception:                                          # noqa: BLE001
        _GATE_SUITE_FILE = ""
        return ""
    _GATE_SUITE_FILE = str(path) if path.is_file() else ""
    return _GATE_SUITE_FILE

#: The program run in a side's worktree. Kept as source, not as a file inside
#: the tree: the BASE side predates this module, so a helper file committed here
#: would not exist there -- and a helper that exists on one side only is an
#: instrument that differs between the arms.
#:
#: ``-P`` and ``PYTHONPATH`` are what make it measure the right tree; the
#: comment on the runner below says why, and the runner refuses the result when
#: the import came from somewhere else.
_WORKER_SOURCE = r'''
import json, sys
NOT_THE_QUESTION = __NOT_THE_QUESTION__
SUITE_FILE = __SUITE_FILE__
task_id, model, provider, backend, repeats, out_path = sys.argv[1:7]
payload = {"error": "", "delfin_file": "", "passes": [], "unmeasured": 0,
           "n_samples": 0, "task_digest": "", "success": None, "model": "",
           "tokens": [], "tool_calls": [], "seconds": []}


def digest(task):
    """sha256 over the task as THIS tree's code defines it.

    Duplicated from bench_ab.task_digest on purpose. The worker may be
    running against the BASE side, where bench_ab.py does not exist yet;
    importing the parent's copy would digest the parent's dataclass and
    compare a question against itself. What must be compared is what each
    side's own code would ask, so each side hashes its own.

    Fields named in ``NOT_THE_QUESTION`` are left out for the same reason in
    both copies: they annotate a task instead of asking it, and a side that
    predates one would otherwise report every task as a changed question.
    """
    import dataclasses, hashlib
    try:
        body = dataclasses.asdict(task)
    except TypeError:
        body = {"id": str(getattr(task, "id", "")),
                "prompt": str(getattr(task, "prompt", "") or "")}
    for field_name in NOT_THE_QUESTION:
        body.pop(field_name, None)
    return hashlib.sha256(
        json.dumps(body, sort_keys=True, default=str).encode("utf-8")
    ).hexdigest()


try:
    import delfin
    payload["delfin_file"] = getattr(delfin, "__file__", "") or ""
    from delfin.agent import benchmark as bm
    from delfin.agent import benchmark_runner as br
    # WHERE THE TASK IS LOOKED UP, and why it is not just `bm.load_tasks()`.
    #
    # `load_tasks()` with no argument reads the DEFAULT pack: the packaged
    # tasks.yaml plus every `tasks_*.yaml` SIBLING. The foundation gate's own
    # list lives in `pack/benchmark/foundation/tasks_foundation.yaml`, which is
    # deliberately outside that glob (bench_gate.py's SUITE_FILE comment says
    # why: the landing gate must stay the same short list while the production
    # pack grows). So for each of the gate's OWN tasks this worker raised
    # "is not in the suite this tree carries", reported passes=[] on BOTH
    # sides, and the gate printed ABSTAIN for its own questions for ever -- a
    # gate whose questions are never put cannot fail.
    #
    # Both places are searched, in a stated order, and the default pack stays
    # FIRST so a `uses:` id still resolves to the same task object it always
    # did; the foundation file is the second place, never the only one. The
    # path is carried in from above (SUITE_FILE) rather than named here,
    # because this text also runs in the BASE worktree: the base has no
    # bench_gate module to import, so the constant must arrive as a literal.
    # A side whose tree carries no such file simply has one place to look.
    task = next((t for t in bm.load_tasks() if t.id == task_id), None)
    if task is None and SUITE_FILE:
        try:
            task = next((t for t in bm.load_tasks(SUITE_FILE)
                         if t.id == task_id), None)
        except OSError:
            # A tree that does not carry the list is a tree that has nothing
            # to add here; the refusal below still names what was asked.
            task = None
    if task is None:
        raise RuntimeError(
            "task %r is not in the suite this tree carries" % task_id)
    payload["task_digest"] = digest(task)
    result = br.run_task(task, model=model, backend=backend or "api",
                         provider=provider, repeats=int(repeats))
    flags = list(result.per_run_success or [])
    payload["n_samples"] = int(result.n_samples or 0)
    payload["model"] = str(result.model or "")
    payload["success"] = bool(result.success)
    # `unmeasured` is the field that answers "did anything measure?", and it is
    # asked FIRST, because `per_run_success` cannot answer it on its own:
    # aggregate_replicates marks a result unmeasured only when EVERY replicate
    # was, and in that case it KEEPS them carrying success=False -- so
    # per_run_success is [False, False], not empty. Reading the flags alone
    # therefore scored an endpoint outage as two failures of the model: measured
    # 2026-11-25 with no provider key present, the verb printed "0/2 vs 0/2,
    # no measurable difference" and exited 0 for a comparison that called
    # nothing. An unmeasured attempt is not a failure of the model; it is an
    # attempt that never put the question.
    if getattr(result, "unmeasured", False) or not flags:
        payload["unmeasured"] = max(1, int(result.n_samples or 1))
        payload["passes"] = []
    else:
        payload["passes"] = [bool(x) for x in flags]
    # The cost of the attempts, per attempt where the tree reports it per
    # attempt. Read with getattr and defaulted: this source also runs in the
    # BASE worktree, whose BenchmarkResult may not carry the per-replicate
    # lists yet, and a side that cannot say what it cost reports nothing
    # rather than failing the whole comparison.
    for _key, _attr in (("tokens", "per_run_tokens_total"),
                        ("tool_calls", "per_run_tool_calls")):
        try:
            payload[_key] = [float(x) for x in
                             (getattr(result, _attr, None) or [])]
        except (TypeError, ValueError):
            payload[_key] = []
    try:
        # Wall time has no per-replicate list; the aggregate is a median over
        # the repeats, and it is reported as what it is (bench_gate labels the
        # column's granularity instead of pretending otherwise).
        payload["seconds"] = [float(getattr(result, "duration_s", 0.0) or 0.0)]
    except (TypeError, ValueError):
        payload["seconds"] = []
    payload["error"] = str(result.error or "")[:400]
except BaseException as exc:
    payload["error"] = ("%s: %s" % (type(exc).__name__, exc))[:400]
finally:
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
'''
# The worker is text, so the field list is carried into it literally: one
# definition, substituted where the worker is defined rather than kept in two.
_WORKER_SOURCE = _WORKER_SOURCE.replace(
    "__NOT_THE_QUESTION__", repr(tuple(NOT_THE_QUESTION)))
# The gate's task list is NOT baked in here: it is resolved per attempt
# (`subprocess_runner`), because whether that file exists is a property of the
# SIDE'S tree, not of the process that started the comparison. A base worktree
# that predates the gate has no such file, and the worker is told "" for it.
# Kept as a PLACEHOLDER so a caller cannot read the source and mistake one
# side's path for the rule; `worker_source()` is the one place that fills it.
_WORKER_SOURCE = _WORKER_SOURCE.replace("__SUITE_FILE__", "{__suite_file__}")


def worker_source(suite_file: str = "") -> str:
    """The worker program, with the gate's task list made ready to run.

    The counterpart of the substitution above, and the ONLY place the
    placeholder is filled — ``subprocess_runner`` runs what this returns, and a
    test that executes the worker verbatim goes through it too. Two fill sites
    would be two copies of the rule, and the copy that drifts is always the one
    the product does not use.

    ``suite_file`` is a path inside the SIDE'S tree; "" means that tree does
    not carry the gate's list and the worker searches the default pack alone,
    which is every tree from before the gate existed.
    """
    return _WORKER_SOURCE.replace("{__suite_file__}", repr(str(suite_file)))


@dataclass
class RunSpec:
    """Everything one attempt needs, resolved once."""

    repo: Path
    side: Side
    repeat: int
    model: str
    provider: str = ""
    backend: str = "api"
    max_tokens: int = 0
    seed: str = ""
    temperature: str = ""
    timeout_s: float = 3600.0
    #: The declared axis of a same-commit pair (``bench ab --switch``):
    #: environment keys the worker's env carries on BOTH sides, so the
    #: two arms differ in the switch and in nothing else. Empty on the
    #: default route, whose axis is the commit itself.
    switch: dict[str, str] = field(default_factory=dict)


def task_digest(task: Any) -> str:
    """sha256 over the task AS DELFIN EXECUTES IT.

    The fields that define the question -- prompt, mode, class, signals,
    expected figures, verify/setup scripts, budgets, permission mode, rubric --
    in a stable serialization. Two sides offering the same task id with
    different text are two questions, and a difference between their pass rates
    is not the effect of the change under test.

    ``skill:`` is deliberately outside the digest: it changes no field the
    runner reads, so a skill rename is not a new question. ``NOT_THE_QUESTION``
    names the fields left out for the same kind of reason.
    """
    try:
        payload = dataclasses.asdict(task)
    except TypeError:                                          # pragma: no cover
        payload = {"id": str(getattr(task, "id", "")),
                   "prompt": str(getattr(task, "prompt", "") or "")}
    for field_name in NOT_THE_QUESTION:
        payload.pop(field_name, None)
    blob = json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


#: Provider -> the environment variable the credential loader reads for it.
#: Mirrors ``api_client.build_client``'s per-provider ``key_env_var`` and
#: ``credentials._WELL_KNOWN_KEYS``, and a test keeps the three in step. Only
#: the provider under test crosses into a side's worker: see ``_child_env``.
PROVIDER_KEY_NAMES: dict[str, str] = {
    "kit": "KIT_TOOLBOX_API_KEY",
    "blablador": "BLABLADOR_API_KEY",
    "openai": "OPENAI_API_KEY",
    "claude": "ANTHROPIC_API_KEY",
    "anthropic": "ANTHROPIC_API_KEY",
}

#: The provider whose key crosses when the caller names none. ``build_client``
#: with ``backend="api"`` and no provider resolves ``APIClient``, which reads
#: ``ANTHROPIC_API_KEY`` -- so this is that default, named rather than assumed.
DEFAULT_KEY_PROVIDER = "claude"


#: The names ``bench ab --switch`` accepts: the behaviour switches a same-commit
#: pair may move, each one a key some product reader actually answers to.
#:
#: WHY A REGISTRY AND NOT "ANY DELFIN_ KEY". The switch dict is applied to the
#: side's worker environment LAST, after ``_child_env`` has built the isolation
#: -- so ``--switch DELFIN_STATE=/home/x/.delfin`` would hand the attempt the
#: real user state, and ``--switch PYTHONPATH=...`` would put another tree ahead
#: of the side's own code and measure the wrong tree while reporting a clean
#: pair. ``HOME`` does the same to the fresh home. A key is allowed only when
#: a product reader turns something on or off by it AND it is none of the
#: isolation's own keys; the tuple is checked against a real reader by
#: ``tests/test_a_switch_pair_is_one_commit_and_keeps_the_isolation.py``.
SWITCH_NAMES: tuple[str, ...] = (
    # working_state.CANDIDATE_SWITCH, read by working_state._candidate_on and
    # in_turn_compaction's candidate sections (dotted spelling: the bench arm
    # sets the key it is given, and the reader accepts exactly this one).
    "agent.compaction.candidate",
    # api_client._resolve_auto_verify / _resolve_verify_nudge /
    # _classifier_settings: the per-process behaviour overrides.
    "DELFIN_AUTO_VERIFY",
    "DELFIN_VERIFY_NUDGE",
    "DELFIN_CLASSIFIER",
    # context_window.capped_window: the operator's context ceiling.
    "DELFIN_CONTEXT_WINDOW_CAP",
)

#: Keys the pair's OWN isolation depends on. A switch may never name one of
#: them: each is either the fresh home, the side's import path, the process's
#: command path, a state root, or the credential of the provider under test,
#: and overriding any of them makes the attempt measure something other than
#: the side's code -- or write into the real user's state.
_SWITCH_FORBIDDEN_EXACT = frozenset({
    "HOME", "PATH", "PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP",
    "PYTHONDONTWRITEBYTECODE", "LANG", "LC_ALL", "SHELL", "TMPDIR",
    "DELFIN_STATE", "DELFIN_SCRATCH_STATE", "DELFIN_AGENT_SERVICE_DIR",
    "DELFIN_NO_BROWSER", "DELFIN_SETTINGS_DEFAULTS",
})
#: Prefixes no switch may name: the XDG roots (a redirected XDG_CONFIG_HOME
#: is how a process finds another account's settings) and the credentials.
_SWITCH_FORBIDDEN_PREFIX = ("XDG_",)
_SWITCH_FORBIDDEN_SUFFIX = ("_API_KEY", "_TOKEN", "_SECRET")


def switch_key_refusal(key: str, *, provider: str = "") -> str:
    """Why ``key`` may not be a ``--switch`` axis, or "" when it may.

    Three distinct causes, said apart because the advice differs:

    * the pair's own isolation (``HOME``, ``PYTHONPATH``, ``PATH``, an XDG
      root, a state root) -- the switch is applied after ``_child_env``, so
      naming one would undo what the pair is built on;
    * a credential -- including the very key of the provider under test,
      which crosses on purpose and is not an axis to move;
    * a name no product reader answers to -- a switch nothing reads is a
      declared axis that cannot fail, which is the defect rule 5 names.
    """
    name = str(key or "").strip()
    if not name:
        return "an empty switch name is not a declared axis"
    upper = name.upper()
    if upper in _SWITCH_FORBIDDEN_EXACT or upper.startswith(_SWITCH_FORBIDDEN_PREFIX):
        return (f"--switch {name} is refused: it is part of the pair's own "
                "isolation, and the switch is applied after it is built. "
                "Overriding it makes the attempt measure something other "
                "than the side's code, or write into the real user's state")
    if upper.endswith(_SWITCH_FORBIDDEN_SUFFIX) or upper in PROVIDER_KEY_NAMES.values():
        where = ("" if not provider else
                 f" ({provider} is the provider under test)")
        return (f"--switch {name} is refused: it is a credential{where}, and a "
                "credential is not a behaviour axis. The provider's own key "
                "already crosses into both arms")
    if name not in SWITCH_NAMES:
        return (f"--switch {name} is refused: no product reader answers to it, "
                "so the pair would differ in a key nothing reads and report a "
                "difference of zero for an axis that never moved. Known "
                f"switches: {', '.join(SWITCH_NAMES)}")
    return ""


@dataclass(frozen=True)
class HarnessProfile:
    """A NAMED set of harness settings, moved together as ONE declared axis.

    ``--switch`` moves one key. A harness *profile* is the case a single key
    cannot express: "the classifier AND the verify nudge off", or two
    compaction settings together. The pair is still ONE axis -- the profile has
    a name, and the name is what the report credits the difference to -- so
    moving several keys together does not turn the comparison into a
    multi-factor experiment that cannot attribute its own result.

    WHY THIS IS NOT A SECOND ``--switch`` IMPLEMENTATION. The settings go
    through the SAME ``_child_env(switch=...)`` channel, the SAME
    ``switch_key_refusal`` per-key gate, the SAME same-commit rule and the SAME
    ``TaskAB`` intervals. What is added is a name and the permission to carry
    more than one key under it; nothing is measured differently.
    """

    name: str
    settings: dict[str, str]


#: Separates the profile's NAME from its settings in ``--profile``.
_PROFILE_ASSIGN = "="
#: Separates the profile's settings from each other.
_PROFILE_SETTING_SEP = ","
#: A profile name is short and printable: it appears in the report's axis line
#: and in a saved JSON report, so it carries no spaces or control characters.
_PROFILE_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")


def parse_harness_profile(text: str) -> HarnessProfile:
    """``NAME=K=V[,K=V...]`` as a :class:`HarnessProfile`; malformed is refused.

    Refusals name the offending part instead of returning an empty profile: an
    empty profile is a declared axis with nothing in it, which is the
    "axis that cannot fail" defect this file already refuses elsewhere.
    """
    raw = str(text or "").strip()
    if not raw:
        raise AbRefused("--profile needs NAME=KEY=VALUE[,KEY=VALUE]; got an "
                        "empty declaration")
    name, sep, body = raw.partition(_PROFILE_ASSIGN)
    name = name.strip()
    if not sep or not name:
        raise AbRefused(
            f"--profile {text!r} needs NAME=KEY=VALUE: the part before the "
            f"first '=' is the profile's name, so a person reading the report "
            f"can say which profile the difference belongs to")
    if not _PROFILE_NAME_RE.match(name):
        raise AbRefused(
            f"--profile name {name!r} is not usable: it appears in the "
            f"report's axis line, so it is 1-40 characters of letters, "
            f"digits, '.', '_' or '-', starting with a letter or digit")
    settings: dict[str, str] = {}
    for item in body.split(_PROFILE_SETTING_SEP):
        item = item.strip()
        if not item:
            continue
        key, has_value, value = item.partition(_PROFILE_ASSIGN)
        key = key.strip()
        # An empty VALUE is refused too, as ``--switch K=`` is: a setting with
        # no value is not a declared axis.
        if not has_value or not key or not value.strip():
            raise AbRefused(
                f"--profile {name}: setting {item!r} is not KEY=VALUE, so the "
                f"declaration reads as NAME=VALUE rather than "
                f"NAME=KEY=VALUE[,KEY=VALUE]. A setting with no value cannot "
                f"be told from the OFF arm, so the pair would compare the "
                f"profile with itself")
        if key in settings:
            raise AbRefused(
                f"--profile {name}: {key} is declared twice. Two values for "
                f"one key would leave the worker env holding whichever came "
                f"last, and the report claiming a setting the attempt never ran")
        settings[key] = value.strip()
    if not settings:
        raise AbRefused(
            f"--profile {name} declares no settings: an empty profile moves "
            "nothing, so its difference would be zero by construction and "
            "would read as 'no effect' rather than 'no axis'")
    return HarnessProfile(name=name, settings=settings)


def harness_profile_refusal(profile: HarnessProfile, *,
                            provider: str = "") -> str:
    """Why ``profile`` may not be a declared axis, or "" when it may.

    Each setting goes through ``switch_key_refusal`` -- the SAME gate a single
    ``--switch`` passes -- so a profile cannot become the hole that lets
    ``HOME``, ``PYTHONPATH``, an XDG root, a state root or a credential into the
    attempt. A profile that admitted one of those would undo the pair's own
    isolation while still printing "the sides differ in the profile".
    """
    for key in sorted(profile.settings):
        why = switch_key_refusal(key, provider=provider)
        if why:
            return (f"--profile {profile.name}: "
                    f"{why.replace('--switch', 'setting')}")
    return ""


def _child_env(worktree: Path, home: Path, seed: str,
               temperature: str, *, parent: Optional[dict] = None,
               provider: str = "", switch: Optional[dict] = None) -> dict[str, str]:
    """The environment a side's worker runs in.

    ``PYTHONPATH`` first on the import path and the SIDE'S OWN tree opening it:
    that is how the attempt measures the ref it belongs to instead of whatever
    ``delfin`` the parent process imported. ``HOME`` is a fresh directory per
    attempt, so nothing the agent would read about a previous attempt -- a
    memory store, an outcome history -- exists to be read.

    THAT FRESH HOME ALSO HIDES THE CREDENTIAL FILE, and a credential is what an
    attempt cannot do without. ``credentials.load_credential`` resolves env >
    keyring > file; with the file behind the redirected home the environment
    variable is the only route left across the process boundary, so the one key
    of the provider under test is carried over explicitly. Without it every
    attempt died in engine init and the verb reported a pass rate for a run
    that called nothing -- measured on this branch before the fix.

    ONLY THAT KEY. ``parent`` is read for the named provider's variable and no
    other: a benchmark measures an agent that can run shell commands, and a
    GitHub token in its environment is a token it can spend. The parent
    environment is passed in rather than read here so a test can state what it
    hands over.
    """
    parent = os.environ if parent is None else parent
    env = {
        "PATH": parent.get("PATH", "/usr/bin:/bin"),
        "HOME": str(home),
        "LANG": parent.get("LANG", "C.UTF-8"),
        "LC_ALL": parent.get("LC_ALL", "C.UTF-8"),
        "PYTHONPATH": str(worktree),
        "PYTHONDONTWRITEBYTECODE": "1",
        "DELFIN_NO_BROWSER": "1",
        # Keep the measurement's own state inside the fresh home, and out of
        # any directory that belongs to a person.
        "DELFIN_SCRATCH_STATE": str(home / ".delfin"),
    }
    key_name = PROVIDER_KEY_NAMES.get(
        (provider or DEFAULT_KEY_PROVIDER).strip().lower(), "")
    key_value = parent.get(key_name, "") if key_name else ""
    if key_value:
        env[key_name] = key_value
    if seed:
        env["DELFIN_SAMPLING_SEED"] = str(seed)
    if temperature:
        env["DELFIN_SAMPLING_TEMPERATURE"] = str(temperature)
    # The declared axis of a same-commit pair: the switch keys ride the
    # worker env on BOTH sides, so the arms differ in the switch and in
    # nothing else. Set LAST, never overwritten by anything above. An
    # EMPTY value means the off-arm: the key is left out entirely, so the
    # off side's environment is the one it has always had (a key set to
    # "" is not the same environment as a key that is absent, and the
    # byte-identity check compares the output of exactly that).
    for key, value in (switch or {}).items():
        if str(value) == "":
            continue
        env[key] = str(value)
    return env


def subprocess_runner(task: Any, spec: RunSpec) -> SideResult:
    """Run one side's attempts on one task, in that side's worktree.

    A SUBPROCESS, not an in-process call, and that is the whole design:

    * the code under test must be the SIDE'S code -- a CWD change does not
      rebind an already-imported ``delfin``, so an in-process run would measure
      the parent's tree twice and report zero difference by construction;
    * the fresh ``HOME`` is then a real process boundary rather than a patched
      module attribute;
    * a side that hangs or aborts costs one attempt, not the comparison.

    ``-P`` matters: a benchmark workspace is itself a copy of the repository, so
    plain ``python -m`` would put the WORKSPACE first on ``sys.path`` and import
    the agent under test as the agent doing the testing (observed: six runs of
    one member refused by exactly that check).
    """
    if spec.side.path is None:
        raise AbRefused(f"side {spec.side.name} has no worktree")
    wt = Path(spec.side.path)
    # The gate's list, as a path INSIDE THIS SIDE'S tree. Resolved here rather
    # than baked into the worker text for the reason above: `_suite_file_for_
    # worker()` reads the path the gate package resolved, which is this
    # process's tree, so its tail is re-rooted at the worktree. The tail is
    # taken from the tree that HOLDS `delfin/` (`parents[2]` from this file),
    # not from this package's directory: re-rooting at `delfin/agent` drops
    # those two segments and the worker is handed a path that does not exist,
    # which is silent -- it just finds no task and refuses. A side that does
    # not carry the file gets "", and the worker then searches the default pack
    # alone -- which is every tree from before the gate existed.
    suite_file = _suite_file_for_worker()
    if suite_file:
        tree_root = Path(__file__).resolve().parents[2]
        try:
            tail = Path(suite_file).resolve().relative_to(tree_root)
        except ValueError:
            # A list outside this checkout (an install pointing elsewhere) is
            # not this side's to read; the worker falls back to one place.
            suite_file = ""
        else:
            suite_file = str(wt / tail) if (wt / tail).is_file() else ""
    import tempfile
    with tempfile.TemporaryDirectory(prefix=f"ab-{spec.side.name}-home-") as h:
        home = Path(h)
        out = home / "attempt.json"
        cmd = [sys.executable, "-P", "-c", worker_source(suite_file),
               str(getattr(task, "id", "")), spec.model, spec.provider,
               spec.backend, str(max(1, int(spec.repeat))), str(out)]
        r = subprocess.run(cmd, cwd=str(wt), env=_child_env(
            wt, home, spec.seed, spec.temperature, provider=spec.provider,
            switch=spec.switch),
            capture_output=True, text=True, timeout=spec.timeout_s)
        payload: dict[str, Any] = {}
        try:
            payload = json.loads(out.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            payload = {"error": (
                "the attempt worker wrote no result (exit %s): %s"
                % (r.returncode, ((r.stderr or r.stdout or "")
                                  .strip()[-400:]))[:400])}
    imported = str(payload.get("delfin_file") or "")
    if imported and not Path(imported).resolve().is_relative_to(wt.resolve()):
        # The measurement-of-the-wrong-tree defect, caught where it happens
        # rather than after the numbers look plausible.
        raise AbRefused(
            f"side {spec.side.name} imported delfin from {imported}, which is "
            f"not in its worktree {wt} -- the two sides would not be two.")
    passes = [bool(x) for x in (payload.get("passes") or [])]

    def _cost(key: str) -> list[float]:
        # A side that could not say what it cost (older tree, or the attempt
        # died before scoring) carries an empty list, and an empty list is
        # reported as "not measured" rather than as a zero: a zero cost would
        # make every later branch look more expensive than main.
        try:
            return [float(x) for x in (payload.get(key) or [])]
        except (TypeError, ValueError):
            return []

    return SideResult(
        passes=passes,
        unmeasured=int(payload.get("unmeasured") or 0),
        errors=[str(payload.get("error") or "")][:1] if payload.get("error")
        else [],
        model=str(payload.get("model") or spec.model),
        task_digest=str(payload.get("task_digest") or task_digest(task)),
        module_file=imported,
        worktree=str(wt),
        tokens=_cost("tokens"),
        tool_calls=_cost("tool_calls"),
        seconds=_cost("seconds"),
    )


# ---------------------------------------------------------------------------
# The comparison
# ---------------------------------------------------------------------------


@dataclass
class ABReport:
    """The measurement, in the shape a caller prints and a test asserts."""

    base: Side
    head: Side
    tasks: list[TaskAB] = field(default_factory=list)
    repeat: int = 1
    model: str = ""
    seed: str = ""
    temperature: str = ""
    budget_limit: float = 0.0
    budget_spent: float = 0.0
    budget_refused: list[str] = field(default_factory=list)
    unmatched_tags: list[str] = field(default_factory=list)
    unmatched_files: list[str] = field(default_factory=list)
    selection: str = ""
    #: The measured noise baseline this decision is allowed to lean on:
    #: ``{"flip_rate": float|None, "source": str, "n_tasks": int,
    #:    "n_flipped": int, "flipped_tasks": [id, ...], "model": str}``.
    #: None flip_rate means NO baseline was measured, and the decision rule
    #: then refuses to call the pair better or worse -- an unmeasured noise
    #: floor cannot be beaten by anything.
    noise: dict[str, Any] = field(default_factory=dict)
    #: Per changed shared file that routes tasks through it (item 4), built
    #: when the selection came from ``--changes``: list of
    #: ``{"file": str, "capability": str, "n_tasks": int}``.
    shared_impact: list[dict[str, Any]] = field(default_factory=list)
    #: The declared axis of a same-commit pair (``bench ab --switch``).
    #: Empty on the default route, whose axis is the commit itself.
    switch: dict[str, str] = field(default_factory=dict)
    #: The declared harness PROFILE (``bench ab --profile``): a named set of
    #: settings moved together as one axis. ``{"name": str, "settings": {k: v}}``,
    #: empty when none was declared. Carried beside ``switch`` because the
    #: report credits the difference to the profile's NAME, not to each key.
    profile: dict[str, Any] = field(default_factory=dict)

    @property
    def n_no_difference(self) -> int:
        return sum(1 for t in self.tasks
                   if t.verdict == VERDICT_NO_DIFFERENCE)

    @property
    def n_improved(self) -> int:
        return sum(1 for t in self.tasks if t.verdict == VERDICT_IMPROVED)

    @property
    def n_regressed(self) -> int:
        return sum(1 for t in self.tasks if t.verdict == VERDICT_REGRESSED)

    @property
    def n_unmeasured(self) -> int:
        return sum(1 for t in self.tasks if t.verdict == VERDICT_UNMEASURED)

    @property
    def ledger_counts(self) -> dict[str, int]:
        """How many tasks sit in each ledger category."""
        out: dict[str, int] = {}
        for t in self.tasks:
            out[t.ledger] = out.get(t.ledger, 0) + 1
        return out

    @property
    def moves(self) -> list[TaskAB]:
        """The tasks that MOVED, compared over the same attempt count.

        The population the sign test runs on. A task whose two sides ran a
        different number of attempts is not here: its ``move`` is None, because
        the difference was taken across a shrinking denominator (a stalled
        attempt), which is an environment event, not a move.
        """
        return [t for t in self.tasks if t.move not in (None, 0)]

    @property
    def decision(self) -> dict[str, Any]:
        """Is this change SHOWN to be better? A paired sign test, not a ratio.

        The rule is an exact one-sided paired sign test over the per-task
        differences in PASS COUNT: of the tasks that moved at all, how many
        moved UP. Under "no effect" a moved task is equally likely to go either
        way, so the number moving up is Binomial(n_moved, 1/2); ``better`` is
        that count reaching ``DECISION_ALPHA``.

        WHY THIS AND NOT A TOLERANCE. The rule this replaced compared
        ``repaired - regressed`` against ``flip_rate x n``, where the flip rate
        counted ANY change of a task's outcome multiset. That is a rate from a
        different criterion than the one it gated, and a simulation
        (``experiments/2026-12-04-paired-sign-test-for-bench-ab.md``, 3000
        trials per cell) measured its failure: a real +0.5 pass-rate gain on 20%
        of the tasks was called "better" 0.0% of the time at N=100 and N=200 --
        the tolerance, at ~0.3n, sits above the number of repairs a repeat-3
        ledger can ever show for an effect of that size. It is not blind to
        everything (a fifth of all tasks jumping 0/3 -> 3/3 is still called 38%)
        but it is blind to the realistic case. The same tolerance computed from
        the LEDGER's own claim rate instead fires on 9-12% of UNCHANGED runs --
        anti-conservative, because one or two unchanged-code claims divide down
        to a tolerance below 1. The sign test measures 3.1% false-better at
        N=100 on unchanged code and 59.6% power on that same +0.5 effect, at the
        same 0.05 level.

        ``worse`` is the same test in the other direction. Both need
        ``MIN_SIGNED_MOVES`` moved tasks: below it no arrangement can reach
        ``DECISION_ALPHA``, and the reason says so instead of leaving a person
        with a bare "not shown". A same-commit run never decides -- by
        construction it measures noise alone.

        The noise baseline is still read and still reported: it is what tells a
        reader the instrument's own churn. Its DIRECTION is a precondition: a
        baseline whose same-commit moves are one-sided (two-sided sign test
        below ``DECISION_ALPHA``) shows the instrument drifting, and the verdict
        is withheld with that reason; a baseline that does not record the
        direction is re-measured first. The verdict itself is not computed from
        the baseline.
        """
        counts = self.ledger_counts
        repaired = counts.get(LEDGER_REPAIRED, 0)
        regressed = counts.get(LEDGER_REGRESSED, 0)
        n_compared = sum(v for k, v in counts.items()
                         if k != VERDICT_UNMEASURED)
        flip_rate = self.noise.get("flip_rate") if self.noise else None
        moved = self.moves
        n_moved = len(moved)
        n_up = sum(1 for t in moved if (t.move or 0) > 0)
        n_down = n_moved - n_up
        p_up = exact_sign_p(n_up, n_moved)
        p_down = exact_sign_p(n_down, n_moved)
        out: dict[str, Any] = {
            "verdict": DECISION_NOT_SHOWN,
            "repaired": repaired,
            "regressed": regressed,
            "n_compared": n_compared,
            "method": ("exact one-sided paired sign test on per-task pass-count "
                       "differences"),
            "alpha": DECISION_ALPHA,
            "n_moved": n_moved,
            "n_moved_up": n_up,
            "n_moved_down": n_down,
            "n_abstained": sum(1 for t in self.tasks if t.move is None
                               and t.base.measured and t.head.measured),
            "p_value": p_up,
            "p_value_worse": p_down,
            "min_signed_moves": MIN_SIGNED_MOVES,
            "flip_rate": flip_rate,
            "reason": "",
        }
        if (self.base.commit and self.base.commit == self.head.commit
                and not self.switch):
            out["verdict"] = DECISION_NOT_SHOWN
            out["reason"] = ("both sides are the SAME COMMIT: this run "
                             "measures sampling noise, not a change, and "
                             "cannot decide acceptance either way")
            return out
        if self.repeat < 2:
            # ARITHMETIC, not policy, and it comes BEFORE the baseline check:
            # no command a person can run at repeat 1 will make a repair
            # labelable, so this is the answer whatever else is missing.
            # The ledger's repaired/regressed labels come from a Newcombe
            # interval on the difference of pass rates, and at repeat 1 the only
            # two possible moves are 0/1 -> 1/1 (-0.122, +1.000) and its mirror
            # (+1.000, -0.122): both CONTAIN zero, so no task can ever be
            # labelled repaired or regressed, and the report's ledger is always
            # empty of claims. The sign test below would still fire on the
            # pass-count moves, so a person who ran a one-attempt study would get
            # a "better" whose supporting ledger says nothing -- the two halves
            # of the report would disagree. Say which repeat is needed instead of
            # leaving a person with a verdict whose evidence column is
            # structurally empty.
            out["reason"] = (
                "repeat 1 cannot support a 'repaired' verdict: with one "
                "attempt per side the only moves are 0/1 -> 1/1, whose "
                "Newcombe interval is (-0.122, +1.000) and contains zero, so "
                "the per-task ledger can never label a task repaired or "
                "regressed. The sign test could still count the pass moves, "
                "but its supporting ledger would be empty by construction. "
                "Rerun at --repeat 3 or more: at repeat 2 only 0/2 -> 2/2 "
                "(+0.070, +1.000) excludes zero, so 3 is the smallest count "
                "where a realistic repair can be shown")
            return out
        if flip_rate is None:
            # Policy, not arithmetic: the sign test below is calibrated on its
            # own, but a study that never measured its instrument's churn has
            # no way to tell a drift from an effect, and this verb's contract
            # is that acceptance rests on a measured noise baseline. Said as a
            # command so the person can act on it.
            out["reason"] = (
                "no measured noise baseline: rerun the same commit twice "
                "(bench ab --base X --head X --json > noise.json) and pass that "
                "file with --noise-from. The sign test can decide without one, "
                "but acceptance here rests on a measured baseline: until the "
                "instrument's own churn is known, a move cannot be told from a "
                "drift")
            return out
        drift_p = self.noise.get("drift_p") if self.noise else None
        if drift_p is None:
            # Fail closed: a baseline saved before the drift direction was
            # recorded cannot show that the instrument held still.
            out["reason"] = (
                "the noise baseline does not record the direction of its "
                "churn (it predates that field): re-measure it with bench ab "
                "--base X --head X --json > noise.json, so a drift of the "
                "instrument can be told from an effect")
            return out
        if float(drift_p) < DECISION_ALPHA:
            out["reason"] = (
                f"the same-commit baseline itself moved one way "
                f"({self.noise.get('n_drift_up', 0)} up, "
                f"{self.noise.get('n_drift_down', 0)} down on UNCHANGED code, "
                f"two-sided p = {float(drift_p):.4f}): the instrument drifts, "
                f"and a one-sided test would read that drift as an effect. "
                f"Re-measure the baseline when the endpoint is steady")
            return out
        if n_moved < MIN_SIGNED_MOVES:
            out["reason"] = (
                f"only {n_moved} task(s) moved (up {n_up}, down {n_down}); at "
                f"least {MIN_SIGNED_MOVES} are needed before a sign test can "
                f"reach p < {DECISION_ALPHA} at all (5 of 5 up is p = 1/32; 4 "
                f"of 4 up is p = 1/16 and cannot decide). This is not a "
                f"verdict about the change -- the study is too small to show "
                f"one either way. The same-commit baseline measured "
                f"{float(flip_rate):.2f} of tasks changing outcome on UNCHANGED "
                f"code")
            return out
        if p_up < DECISION_ALPHA and n_up > n_down:
            out["verdict"] = DECISION_BETTER
            out["reason"] = (f"of {n_moved} tasks that moved, {n_up} moved up "
                             f"against {n_down} down (exact sign test, p = "
                             f"{p_up:.4f} < {DECISION_ALPHA})")
        elif p_down < DECISION_ALPHA and n_down > n_up:
            out["verdict"] = DECISION_WORSE
            out["reason"] = (f"of {n_moved} tasks that moved, {n_down} moved "
                             f"DOWN against {n_up} up (exact sign test, p = "
                             f"{p_down:.4f} < {DECISION_ALPHA})")
        else:
            out["reason"] = (
                f"of {n_moved} tasks that moved, {n_up} moved up against "
                f"{n_down} down (exact sign test, p = {p_up:.4f}); the move "
                f"is not more one-sided than chance at {DECISION_ALPHA}")
        # Every reasoned answer carries the instrument's own churn: it is what a
        # reader needs to judge how much of this movement means anything.
        out["reason"] += (
            f". The same-commit baseline measured {float(flip_rate):.2f} of "
            f"tasks changing outcome on UNCHANGED code")
        return out

    def as_dict(self) -> dict[str, Any]:
        return {
            "base": {"ref": self.base.ref, "commit": self.base.commit},
            "head": {"ref": self.head.ref, "commit": self.head.commit},
            "repeat": self.repeat,
            "model": self.model,
            "seed": self.seed,
            "temperature": self.temperature,
            "switch": dict(self.switch),
            "profile": dict(self.profile),
            "same_commit": self.base.commit == self.head.commit,
            "interval_method": INTERVAL_METHOD,
            "interval_why": INTERVAL_WHY,
            "budget": {"limit": self.budget_limit, "spent": self.budget_spent,
                       "refused": list(self.budget_refused)},
            "selection": self.selection,
            "unmatched_tags": list(self.unmatched_tags),
            "unmatched_files": list(self.unmatched_files),
            "tasks": [t.as_dict() for t in self.tasks],
            "n_no_difference": self.n_no_difference,
            "n_improved": self.n_improved,
            "n_regressed": self.n_regressed,
            "n_unmeasured": self.n_unmeasured,
            "ledger_counts": self.ledger_counts,
            "noise": dict(self.noise),
            "decision": self.decision,
            "shared_impact": [dict(r) for r in self.shared_impact],
        }


def _fmt_rate(side: SideResult) -> str:
    if side.rate is None:
        return "—"
    return f"{side.n_pass}/{side.measured}"


def format_report(rep: ABReport) -> str:
    """The report as lines. States the method before it states any number.

    A reader who sees an interval before seeing how it was built has no way to
    check it; the header carries the method, the reason, and the repeat count,
    and only then the table.
    """
    d = rep.as_dict()
    lines: list[str] = []
    lines.append(f"bench ab: {rep.base.ref} ({rep.base.commit[:12]}) "
                 f"→ {rep.head.ref} ({rep.head.commit[:12]})")
    if d["same_commit"]:
        lines.append("  NOTE: both sides are the SAME COMMIT — this measures "
                     "sampling noise alone, and any difference reported here "
                     "is a false positive by construction.")
    if rep.profile or rep.switch:
        # A declared PROFILE is credited by its NAME: the settings are listed
        # beside it, but the axis a reader carries into the next experiment is
        # "profile X on vs off", not five keys moved at once. A bare --switch
        # keeps the KEY=VALUE form it has always had.
        if rep.profile:
            settings = ", ".join(f"{k}={v}" for k, v in
                                 sorted(rep.profile.get("settings", {}).items()))
            axis = f"profile {rep.profile.get('name', '?')} ({settings})"
        else:
            axis = "switch " + ", ".join(
                f"{k}={v}" for k, v in sorted(rep.switch.items()))
        # ``run`` refuses a switch pair whose sides resolve different commits,
        # so a report built by ``run`` always reaches this with one commit.
        # The sentence states what THIS report holds, though, because a caller
        # can build an ABReport itself: claiming "same commit" from the mere
        # presence of a switch is the very claim the gate now has to earn.
        if d["same_commit"]:
            lines.append(f"  declared axis: switch {axis} — same commit, the "
                         "sides differ in the switch and in nothing else")
        else:
            lines.append(f"  declared axis: switch {axis} — ⚠️  THE SIDES ARE "
                         f"DIFFERENT COMMITS ({rep.base.commit[:12]} vs "
                         f"{rep.head.commit[:12]}), so they differ in the code "
                         "as well and this is not a switch pair")

    lines.append(f"  model {rep.model or '<unset>'} · repeat {rep.repeat} per "
                 f"task per side · seed {rep.seed or '<provider default>'}"
                 f"{' · temperature ' + rep.temperature if rep.temperature else ''}")
    lines.append(f"  interval: {INTERVAL_METHOD}")
    lines.append(f"  why: {INTERVAL_WHY}")
    lines.append(f"  selection: {rep.selection or '<all tasks>'}")
    if rep.unmatched_tags:
        lines.append(f"  ⚠️  tags that matched no task: "
                     f"{', '.join(rep.unmatched_tags)}")
    if rep.unmatched_files:
        lines.append(f"  ⚠️  changed files no capability rule covers "
                     f"(whole suite selected): "
                     f"{', '.join(rep.unmatched_files[:8])}"
                     f"{' …' if len(rep.unmatched_files) > 8 else ''}")
    if rep.budget_limit:
        lines.append(f"  budget: {rep.budget_spent:.2f} of "
                     f"{rep.budget_limit:.2f} core-hours"
                     + (f", {len(rep.budget_refused)} attempt(s) refused"
                        if rep.budget_refused else ""))
    lines.append("")
    lines.append(f"  {'task':<38} {'base':>7} {'head':>7} {'Δ rate':>7}  "
                 f"{'interval':>18}  verdict")
    for t in rep.tasks:
        row = t.as_dict()
        lo, hi = row["interval_low"], row["interval_high"]
        delta = "—" if row["diff"] is None else f"{row['diff']:+.2f}"
        verdict = row["verdict"]
        if verdict == VERDICT_NO_DIFFERENCE:
            verdict = NO_DIFFERENCE
        elif verdict == VERDICT_UNMEASURED:
            verdict = (f"not measured (base {row['unmeasured_base']} / head "
                       f"{row['unmeasured_head']} attempt(s) reached nothing)")
        lines.append(f"  {t.task_id:<38} {_fmt_rate(t.base):>7} "
                     f"{_fmt_rate(t.head):>7} {delta:>7}  "
                     f"{f'[{lo:+.2f}, {hi:+.2f}]':>18}  {verdict}")
        if t.selection_rule:
            lines.append(f"       selected by: {t.selection_rule}")
        for err in row["errors"][:2]:
            lines.append(f"       error: {err[:160]}")
    for reason in rep.budget_refused[:6]:
        lines.append(f"  refused by budget: {reason}")
    lines.append("")
    lines.append(f"  {len(rep.tasks)} task(s): {rep.n_improved} improved, "
                 f"{rep.n_regressed} regressed, {rep.n_no_difference} "
                 f"{NO_DIFFERENCE}, {rep.n_unmeasured} not measured")
    # The per-task ledger: totals alone hide the repairs/regressions/noise
    # split, and it is the split (not the totals) the decision rule reads.
    lc = rep.ledger_counts
    _ledger_txt = ", ".join(
        f"{k} {lc[k]}" for k in (LEDGER_REPAIRED, LEDGER_REGRESSED,
                                 LEDGER_STABLE_PASS, LEDGER_STABLE_FAIL,
                                 LEDGER_FLIPPED, VERDICT_UNMEASURED)
        if lc.get(k))
    lines.append("  ledger: " + (_ledger_txt or "(empty)"))
    dec = rep.decision
    lines.append(f"  DECISION: {dec['verdict'].upper()} — {dec['reason']}")
    # The sign test's own population, so the verdict can be re-derived by hand:
    # moved up / moved down out of how many moved, and the p that came out.
    lines.append(
        f"  sign test: {dec['n_moved_up']} up, {dec['n_moved_down']} down, "
        f"{dec['n_moved']} moved (p = {dec['p_value']:.4f}, alpha "
        f"{dec['alpha']}); {dec['n_abstained']} task(s) abstained on an "
        f"unequal attempt count")
    nz = rep.noise
    if nz.get("flip_rate") is not None:
        lines.append(f"  noise baseline: flip rate "
                     f"{float(nz['flip_rate']):.2f} "
                     f"({nz.get('n_flipped', 0)}/{nz.get('n_tasks', 0)} "
                     f"tasks flipped) from {nz.get('source', '?')}"
                     + (f"; flipped: "
                        f"{', '.join(nz['flipped_tasks'][:8])}"
                        + (" …" if len(nz["flipped_tasks"]) > 8 else "")
                        if nz.get("flipped_tasks") else ""))
    elif not d["same_commit"]:
        lines.append("  noise baseline: NOT MEASURED — acceptance stays "
                     "\"not shown\"; measure one with "
                     "`bench ab --base X --head X --json > noise.json` and "
                     "pass it back with --noise-from")
    if rep.shared_impact:
        lines.append("  shared-component impact (tasks routing through each "
                     "changed file):")
        for row in rep.shared_impact[:8]:
            lines.append(f"    {row['n_tasks']:>4} task(s) ← "
                         f"{row['capability']}: {row['file']}")
        if len(rep.shared_impact) > 8:
            rest = rep.shared_impact[8:]
            lines.append(f"    … {len(rest)} more file(s), "
                         f"{sum(r['n_tasks'] for r in rest)} further "
                         f"routing(s): {', '.join(r['file'] for r in rest)}")
    lines.append(f"  A task is only called improved or regressed when the "
                 f"interval on its difference EXCLUDES zero; at repeat "
                 f"{rep.repeat} most real differences will not clear that bar, "
                 f"and that is the honest answer rather than a miss.")
    return "\n".join(lines)


def measure_flip_rate(tasks: Sequence[TaskAB]) -> dict[str, Any]:
    """The noise a same-commit rerun shows: how many tasks flipped anyway.

    Under identical code, a task whose base and head outcomes differ flipped
    for no reason but sampling -- that count IS the instrument's noise, and it
    is reported beside every acceptance verdict, so a reader can see how much
    the instrument churns before believing any of it.

    A pair whose two sides ran a DIFFERENT number of attempts ABSTAINS. It used
    to count as a flip: ``[T,T,T]`` vs ``[T,T]`` differs as multisets only
    because one attempt reached nothing, so the environment's stall was charged
    to the model's noise and inflated the rate. An abstention is named in
    ``abstained_tasks`` rather than dropped -- a stall must be visible in the
    record, not silently removed from it -- and excluded from the denominator,
    because a rate over pairs that were not measured over the same count is not
    a rate of anything.

    ``task_ids`` is the population the rate was measured ON. ``run`` checks a
    later comparison against it: a floor from another task set is another
    study's floor.
    """
    compared = [t for t in tasks
                if t.base.measured and t.head.measured]
    abstained = [t.task_id for t in compared
                 if t.base.measured != t.head.measured]
    comparable = [t for t in compared
                  if t.base.measured == t.head.measured]
    flipped = [t.task_id for t in comparable
               if sorted(t.base.passes) != sorted(t.head.passes)]
    # The DIRECTION of the churn. The sides run one after the other (every
    # base task, then every head task), so an instrument that drifts during
    # the run -- an endpoint slowing, a cache warming -- moves the head side
    # one way on unchanged code, and a one-sided test then reads the drift
    # as an effect (measured: a -0.05 head-side drift was called "worse" 36%
    # of the time at N=100 while the flip rate barely moved). Two-sided exact
    # sign test over the same-commit pass-count moves.
    moves = [t.move for t in comparable if t.move]
    up = sum(1 for m in moves if m > 0)
    down = len(moves) - up
    drift_p = (min(1.0, 2 * min(exact_sign_p(up, len(moves)),
                                exact_sign_p(down, len(moves))))
               if moves else 1.0)
    return {
        "flip_rate": (len(flipped) / len(comparable)) if comparable else None,
        "n_tasks": len(comparable),
        "n_measured": len(compared),
        "n_flipped": len(flipped),
        "n_abstained": len(abstained),
        "abstained_tasks": abstained,
        "flipped_tasks": flipped,
        "task_ids": [t.task_id for t in comparable],
        "n_drift_up": up,
        "n_drift_down": down,
        "drift_p": drift_p,
        "source": "same-commit rerun",
    }


def load_noise_baseline(path: Path | str, model: str, *,
                        repeat: Optional[int] = None,
                        seed: str = "",
                        temperature: str = "") -> dict[str, Any]:
    """A recorded flip rate from a saved same-commit report, or AbRefused.

    Refused, never approximated, when the file is not a noise baseline FOR THIS
    RUN. Each requirement answers a way a wrong baseline silently stood in for
    the right one:

    * same commit: a baseline measured across two DIFFERENT commits contains
      real effects and would report the change itself as noise;
    * same model: one instrument's flip rate is not another's;
    * same repeat: the per-task outcomes a repeat-3 study labels depend on the
      attempt count, so a floor measured at repeat 1 describes a different
      measurement (and at repeat 1 no repair can be labelled at all);
    * same seed and temperature: noise measured under one sampling is not noise
      under another -- it is a different experiment;
    * at least ``MIN_BASELINE_TASKS`` tasks: one task's flip rate is 0 or 1,
      which is one coin toss, not a rate;
    * a task set covering this comparison (a superset is the same study, only
      wider): a floor measured on tasks this comparison does not run is another
      study's floor.

    Each refusal NAMES which requirement failed: a person fixing a refused
    baseline needs to know which command to change, and "refused" alone sends
    them to rewrite a file that was fine on the axis they guessed.
    """
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise AbRefused(
            f"--noise-from {str(path)!r} could not be read as a saved "
            f"bench ab JSON report: {exc}") from exc
    if not isinstance(data, dict):
        raise AbRefused(
            f"--noise-from {str(path)!r} is not a bench ab report "
            "(expected a JSON object). Produce one with "
            "`bench ab --base X --head X --json > noise.json`.")
    if not data.get("same_commit"):
        raise AbRefused(
            f"--noise-from {str(path)!r} was measured between two different "
            "commits, so its differences include the change itself. A noise "
            "baseline must come from running the SAME commit twice "
            "(--base X --head X).")
    noise = data.get("noise") or {}
    rate = noise.get("flip_rate")
    if rate is None:
        raise AbRefused(
            f"--noise-from {str(path)!r} carries no recorded flip rate "
            "(an old report format, or nothing was measured). Re-measure it "
            "with this version: `bench ab --base X --head X --json`.")

    def _mismatch(what: str, detail: str) -> AbRefused:
        return AbRefused(
            f"--noise-from {str(path)!r} does not match this comparison: "
            f"{what} mismatch -- {detail}")

    base_model = str(data.get("model") or "")
    if model and base_model and base_model != model:
        raise _mismatch("model",
                        f"the baseline was measured with model "
                        f"{base_model!r}, this comparison uses {model!r}. One "
                        f"instrument's flip rate is not another's")
    if repeat is not None:
        base_repeat = data.get("repeat")
        if base_repeat is None:
            raise _mismatch(
                "repeat", "the baseline records no repeat count; re-measure "
                          "it with this version, which cannot check it")
        if int(base_repeat) != int(repeat):
            raise _mismatch(
                "repeat",
                f"the baseline was measured at repeat {base_repeat}, this "
                f"comparison runs at repeat {repeat}. The per-task outcomes a "
                f"comparison labels depend on the attempt count, so a floor "
                f"from another repeat describes a different measurement")
    base_seed = str(data.get("seed") or "")
    if base_seed != str(seed or ""):
        raise _mismatch("seed",
                        f"the baseline ran with seed {base_seed!r}, this "
                        f"comparison runs with seed {str(seed or '')!r}. Noise "
                        f"measured under one sampling is not noise under "
                        f"another")
    base_temp = str(data.get("temperature") or "")
    if base_temp != str(temperature or ""):
        raise _mismatch("temperature",
                        f"the baseline ran at temperature {base_temp!r}, this "
                        f"comparison runs at {str(temperature or '')!r}")
    n_tasks = noise.get("n_tasks")
    if n_tasks is None or int(n_tasks) < MIN_BASELINE_TASKS:
        raise _mismatch(
            "n_tasks",
            f"the baseline measured noise on {n_tasks} task(s); at least "
            f"{MIN_BASELINE_TASKS} are needed before its rate means anything "
            f"(one task's flip rate is 0 or 1, which is one coin toss, not a "
            f"rate)")
    base_ids = noise.get("task_ids")
    if base_ids is None:
        raise _mismatch("task set",
                        "the baseline records no task ids; re-measure it with "
                        "this version, which cannot check the task set without "
                        "them")
    out = dict(noise)
    out["_baseline_ids"] = [str(t) for t in base_ids]
    out["source"] = f"saved report {Path(path).name}"
    return out


def shared_component_impact(tasks: Sequence[Any],
                            changed: Sequence[str],
                            pack_dir: Path | str | None = None
                            ) -> list[dict[str, Any]]:
    """Per changed shared file: how many benchmark tasks route through it.

    Item 4 of the acceptance discipline: before a change to a shared
    prompt/skill/memory component is accepted, the report states its REACH —
    the population it actually alters, counted by the same ``_CHANGE_RULES``
    that selects the tasks, so the number cannot disagree with what ran.
    """
    out: list[dict[str, Any]] = []
    for rel in changed:
        rel = str(rel or "").strip()
        if not rel:
            continue
        picked, _unmatched = select_by_changes(list(tasks), [rel],
                                               pack_dir=pack_dir)
        cap = ""
        if picked:
            cap = str(picked[0][1]).split(" (", 1)[0]
        out.append({"file": rel, "capability": cap or "unmapped",
                    "n_tasks": len(picked)})
    out.sort(key=lambda r: (-r["n_tasks"], r["file"]))
    return out


def _check_pair(rep_tasks: Sequence[TaskAB], model: str,
                seed: str) -> None:
    """Refuse a comparison whose sides are not one instrument.

    Read from what the ATTEMPTS reported, not from the arguments the caller
    passed: a caller can pass one model and a side can still resolve another,
    and the run is the record of what happened.
    """
    models = {m for t in rep_tasks for m in
              (t.base.model, t.head.model) if m}
    if len(models) > 1:
        raise AbRefused(
            "the two sides did not use the same model ("
            + ", ".join(sorted(models)) + "). A difference between them is a "
            "difference between models, not between the code under test.")
    if model and models and model not in models:
        raise AbRefused(
            f"the sides used {', '.join(sorted(models))}, not the requested "
            f"{model!r}; the comparison would be reported under the wrong "
            f"instrument.")
    differing = [t.task_id for t in rep_tasks
                 if t.base.task_digest and t.head.task_digest
                 and t.base.task_digest != t.head.task_digest]
    if differing:
        raise AbRefused(
            "the same task id is a DIFFERENT question on the two sides: "
            + ", ".join(differing[:6])
            + (f" (+{len(differing) - 6} more)" if len(differing) > 6 else "")
            + ". A task whose text changed between the refs is a new "
            "measurement, not a comparable one.")
    del seed  # carried in the report; the sides share the parent's value


def run(*,
        base: str = "origin/main",
        head: str = "HEAD",
        model: str = "",
        provider: str = "",
        backend: str = "api",
        repeat: int = 3,
        task_ids: Sequence[str] = (),
        tags: Sequence[str] = (),
        changes: str = "",
        changed: Optional[Sequence[str]] = None,
        tasks: Optional[Sequence[Any]] = None,
        repo: Path | str | None = None,
        budget: float | None = None,
        accounting: Any = None,
        runner: Optional[Callable[[Any, RunSpec], SideResult]] = None,
        worktree_factory: Optional[Callable[..., Any]] = None,
        worktree_parent: Path | str | None = None,
        seed: str = "",
        temperature: str = "",
        noise_from: str = "",
        switch: dict[str, str] | None = None,
        profile: str = "",
        log: Callable[[str], None] = print,
        after_sides: Optional[Callable[[dict[str, Path]], None]] = None,
        ) -> ABReport:
    """Run the paired comparison and return the measurement.

    ``runner`` and ``worktree_factory`` are injectable so a test measures the
    ORCHESTRATION (the gate, the refusal, the arithmetic, the cleanup) without
    a model and without two real checkouts. The defaults are the real ones, and
    a test that only ever passes fakes proves nothing about them -- which is
    why ``tests/test_bench_ab.py`` also drives the real worktree factory once.

    ``budget`` defaults to the nightly round's own daily limit
    (``bench_nightly.DEFAULT_DAILY_BUDGET_CORE_HOURS``), and the gate is
    applied per ATTEMPT with the same rule the nightly round uses: the estimate
    joins the day's spend before the attempt starts, and an attempt that would
    push the total past the limit is refused and named.

    ``after_sides`` is called once, with ``{"base": path, "head": path}``, while
    BOTH worktrees still exist and after every attempt has been made. It exists
    for the caller that has more to measure in the branch's tree -- the landing
    gate's entry parity, which runs a real turn and therefore has to read the
    branch's code rather than the gate's own checkout -- and it is called
    inside the ``try`` whose ``finally`` removes those trees, because a caller
    handed a path after the cleanup would be measured on a directory that is
    gone. An exception it raises is the caller's: it propagates, and the
    cleanup still happens.
    """
    repo_path = Path(repo or os.getcwd())
    if repeat < 1:
        raise AbRefused(f"--repeat must be at least 1 (got {repeat})")
    if not model:
        raise AbRefused(
            "a comparison needs --model: without one each side may resolve its "
            "own default, and two models measured against each other is not an "
            "A/B of the code.")

    # Noise baseline: a saved report is read BEFORE any attempt, so a file that
    # is not a baseline FOR THIS RUN (different commits, another model, another
    # repeat/seed/temperature, another task set) refuses the run instead of
    # silently deciding "not shown" at the end. It is read after the sampling
    # is resolved, because the sampling is one of the things it must match.
    # Seed: ask both sides for the same sampling. Read from the parent's own
    # configuration when the caller names none, so the number in the report is
    # the one the attempts were given rather than a guess.
    from . import sampling as _sampling
    cfg = _sampling.configured()
    seed = str(seed or cfg.get("seed") or "")
    temperature = str(temperature or cfg.get("temperature") or "")

    baseline = (load_noise_baseline(noise_from, model, repeat=repeat,
                                    seed=seed, temperature=temperature)
                if noise_from else None)

    if accounting is None:
        from .bench_holdout_glue import GlueAccounting
        accounting = GlueAccounting()
    if budget is None:
        from .bench_nightly import DEFAULT_DAILY_BUDGET_CORE_HOURS
        budget = DEFAULT_DAILY_BUDGET_CORE_HOURS
    budget = float(budget)
    runner = runner or subprocess_runner
    factory = worktree_factory or make_worktree
    # The declared axis, when the pair is one switch on vs off on the SAME
    # commit: ``switch`` rides the RunSpec into _child_env, so each side's
    # worker carries exactly these keys and the sides differ in the switch
    # and in nothing else — the one-instrument rule holds and the axis is
    # named in the report. A key or value left empty is not a declared
    # axis: refused as a pair.
    switch = {str(k): str(v) for k, v in (switch or {}).items()}
    for key, value in switch.items():
        if not key.strip() or not value.strip():
            raise AbRefused(
                f"--switch needs KEY=VALUE (got {key!r}={value!r}); an empty "
                "key or value is not a declared axis")

    # --- the harness profile -------------------------------------------
    # A PROFILE is the named form of the same axis: several registered switches
    # moved together under one name. It exists because the refusal below -- one
    # switch per pair -- makes a harness setting that needs two keys
    # inexpressible, and the goal names exactly that case (two compaction
    # settings). The attribution the one-switch rule protects is kept by the
    # NAME: the report credits the difference to the profile, not to each key.
    #
    # A profile and a --switch cannot both be declared. Two declared axes are
    # two axes however they are spelled, so the same refusal applies -- the
    # profile is a form of the single-axis rule, never an exemption from it.
    declared = parse_harness_profile(profile) if str(profile or "").strip() else None
    if declared is not None and switch:
        raise AbRefused(
            f"--profile {declared.name} and --switch "
            f"({', '.join(sorted(switch))}) are two declared axes; a pair "
            "compares ONE axis, so state the harness settings as the "
            "profile alone or run one pair per switch")
    # The per-key gate a single --switch already passes. Run for the profile's
    # settings too, so a profile is never the hole that lets HOME, PYTHONPATH,
    # an XDG root, a state root or a credential into the attempt.
    if declared is not None:
        why = harness_profile_refusal(declared, provider=provider)
        if why:
            raise AbRefused(why)
        switch = dict(declared.settings)
    # ONE axis. A same-commit pair with two independent switches would confound
    # them: a difference could not be attributed to either, and the
    # one-instrument rule this form exists to keep would be broken silently.
    # Checked BEFORE the per-key gate, so two axes are always answered as "two
    # axes" even when one of the names is also unreadable. A declared PROFILE
    # is exempt because its name IS the single axis; an undeclared multi-key
    # --switch is still refused.
    if declared is None and len(switch) > 1:
        raise AbRefused(
            f"--switch declares {len(switch)} axes "
            f"({', '.join(sorted(switch))}); a pair compares ONE switch, so "
            "run one pair per switch, or name them as one harness profile "
            "(--profile NAME=K=V,K=V) so the difference is credited to the "
            "profile")
    # Each axis has to be a behaviour switch the product reads, and none of
    # them may be a key the pair's own isolation rests on: _child_env applies
    # the switch LAST, so HOME / PYTHONPATH / a state root named here would
    # undo the fresh home or put another tree ahead of the side's code --
    # measuring something other than the side's code while reporting a clean
    # pair. A name nothing reads is the other half: an axis that cannot fail.
    for key in sorted(switch):
        why = switch_key_refusal(key, provider=provider)
        if why:
            raise AbRefused(why)

    # A switch pair compares ONE switch on ONE commit, and this is checked
    # BEFORE the selection: it is a property of the pair the person named, not
    # of the task list, and a pair that cannot be a switch pair should be
    # answered as that rather than with advice about task ids. Two different
    # commits already differ in the code, so the report's "the sides differ in
    # the switch and in nothing else" would be false about the pair it
    # describes and a difference could be credited to neither. Both sides are
    # named -- ref and abbreviated commit each -- because which ref is which is
    # what a reader needs to fix the command. Nothing is created before this.
    #
    # ONLY when a switch was declared: a commit pair resolves its refs further
    # down, as it always has, so which refusal a caller sees first is unchanged
    # for every caller that does not use --switch.
    if switch:
        _base_commit = resolve_commit(repo_path, base)
        _head_commit = resolve_commit(repo_path, head)
        if _base_commit != _head_commit:
            axis = ", ".join(f"{k}={v}" for k, v in sorted(switch.items()))
            raise AbRefused(
                f"--switch {axis} is only a same-commit pair's axis, and these "
                f"are two different commits: {base!r} is {_base_commit[:12]}, "
                f"{head!r} is {_head_commit[:12]}. The sides would differ in "
                "the switch AND in the code, so a difference could be credited "
                "to neither. Pin both sides to one commit (e.g. --base HEAD "
                "--head HEAD) to measure the switch, or drop --switch to "
                "compare the two commits")

    # --- task selection ---------------------------------------------------
    from . import benchmark as bm
    # ``tasks`` is the caller's population, when it has one. It exists so a
    # test measures the ORCHESTRATION against a fixed set instead of the
    # installed pack (whose contents change between waves), and so a caller can
    # pin a population explicitly. Default: the packaged suite.
    all_tasks = list(tasks) if tasks is not None else bm.load_tasks()
    if not all_tasks:
        raise AbRefused("no benchmark tasks were found; nothing to compare")
    by_id = {str(t.id): t for t in all_tasks}

    selection_parts: list[str] = []
    unmatched_tags: list[str] = []
    unmatched_files: list[str] = []
    rules: dict[str, str] = {}
    chosen: list[Any] = []
    #: Set only by the --changes branch below; drives the shared-component
    #: impact census in the report.
    changed_for_impact: list[str] = []

    if task_ids:
        picked, missing = bm.select_tasks(all_tasks, list(task_ids))
        chosen = picked
        rules = {str(t.id): "task id / glob" for t in picked}
        selection_parts.append(f"tasks {', '.join(task_ids)}")
        if missing:
            unmatched_tags.extend(f"task:{m}" for m in missing)
    if tags:
        picked, missing = select_by_tags(all_tasks, tags)
        for t in picked:
            if t not in chosen:
                chosen.append(t)
        for t in picked:
            rules.setdefault(str(t.id), f"tag ({', '.join(tags)})")
        selection_parts.append(f"tags {', '.join(tags)}")
        unmatched_tags.extend(missing)
    if changes or changed is not None:
        files = (list(changed) if changed is not None
                 else changed_files(repo_path, base, changes or head))
        picked, unmatched = select_by_changes(
            all_tasks, files,
            pack_dir=(repo_path / "delfin" / "agent" / "pack" / "benchmark"))
        for task, rule in picked:
            if task not in chosen:
                chosen.append(task)
            rules.setdefault(str(task.id), rule)
        selection_parts.append(
            f"{len(files)} changed file(s) between {base} and "
            f"{changes or head}")
        unmatched_files.extend(unmatched)
        changed_for_impact = files
    if not (task_ids or tags or changes or changed is not None):
        chosen = list(all_tasks)
        selection_parts.append("all tasks")
        rules = {str(t.id): "all tasks" for t in chosen}

    if not chosen:
        raise AbRefused(
            "the selection matched no task"
            + (f" (unmatched: {', '.join(unmatched_tags)})"
               if unmatched_tags else "")
            + ". A comparison over an empty population reports a difference "
              "of zero and means nothing.")

    # The baseline's rate was measured on ITS tasks. A comparison that includes
    # a task the baseline never ran has no floor under it: the noise of that
    # task was never measured. A SUPERSET baseline (wider than this run) is the
    # same study, only wider, and stays accepted -- refusing it would make a
    # broad measurement useless for every narrow comparison drawn from it.
    if baseline is not None:
        chosen_ids = {str(t.id) for t in chosen}
        base_ids = set(baseline.get("_baseline_ids") or [])
        missing = sorted(chosen_ids - base_ids)
        if missing:
            raise AbRefused(
                f"--noise-from {noise_from!r} does not match this comparison: "
                f"task set mismatch -- the baseline measured noise on "
                f"{sorted(base_ids)}, which does not cover "
                f"{', '.join(missing)}. A floor from another task set is "
                f"another study's floor; measure it over the tasks you want "
                f"to compare (`bench ab --base X --head X --json`).")

    # --- the two sides ----------------------------------------------------
    base_commit = resolve_commit(repo_path, base)
    head_commit = resolve_commit(repo_path, head)
    sides = [Side("base", base, base_commit), Side("head", head, head_commit)]
    log(f"bench ab: {base} ({base_commit[:12]}) → {head} ({head_commit[:12]})"
        f" · {len(chosen)} task(s) × {repeat} repeat(s) × 2 sides")

    report = ABReport(base=sides[0], head=sides[1], repeat=repeat, model=model,
                      seed=seed, temperature=temperature,
                      budget_limit=budget,
                      unmatched_tags=sorted(set(unmatched_tags)),
                      unmatched_files=sorted(set(unmatched_files)),
                        selection="; ".join(selection_parts),
                        switch=switch,
                        profile=({"name": declared.name,
                                 "settings": dict(declared.settings)}
                                if declared is not None else {}))
    if baseline is not None:
        # ``_baseline_ids`` is a field of the CHECK, not of the report: it stays
        # out of the document a person reads and out of the saved baseline.
        report.noise = {k: v for k, v in baseline.items()
                        if k != "_baseline_ids"}
    if changed_for_impact:
        report.shared_impact = shared_component_impact(
            all_tasks, changed_for_impact,
            pack_dir=(repo_path / "delfin" / "agent" / "pack" / "benchmark"))

    opened: list[Any] = []
    try:
        for side in sides:
            info = factory(repo_path, side.commit, parent=worktree_parent)
            side.worktree = info
            side.path = Path(getattr(info, "path", info))
            opened.append(info)

        # --- the attempts, under the nightly round's budget rule ----------
        spent = 0.0
        pairs = {str(t.id): {} for t in chosen}
        for side in sides:
            for task in chosen:
                tid = str(task.id)
                est = float(accounting.estimate(task))
                if est < 0:
                    # A negative estimate would reduce the day's spend and let
                    # later work fit for free; the nightly round refuses it for
                    # the same reason.
                    report.budget_refused.append(
                        f"{side.name}/{tid}: negative estimate {est:.3f}")
                    pairs[tid][side.name] = SideResult(
                        errors=[f"negative resource estimate {est:.3f}"])
                    continue
                if spent + est > budget:
                    report.budget_refused.append(
                        f"{side.name}/{tid}: estimate {est:.3f} + spent "
                        f"{spent:.3f} exceeds the {budget:.3f} core-hour limit")
                    pairs[tid][side.name] = SideResult(
                        errors=[f"over the daily budget "
                                f"({budget:.2f} core-hours)"])
                    continue
                accounting.charge(est)
                spent += est
                # The axis is OFF on the base side and at its declared
                # value on the head side. Handing both sides the same dict
                # (the earlier shape) made the pair differ in NOTHING while
                # still reporting a "declared axis" -- the defect rule 5
                # names: a flag that cannot fail. With no switch the dict is
                # empty on both sides and the pair is the commit pair it
                # has always been.
                side_switch = ({k: v for k, v in switch.items()}
                               if side.name == "head" else
                               {k: "" for k in switch})
                spec = RunSpec(repo=repo_path, side=side, repeat=repeat,
                               model=model, provider=provider, backend=backend,
                               seed=seed, temperature=temperature,
                               switch=side_switch)
                try:
                    pairs[tid][side.name] = runner(task, spec)
                except AbRefused:
                    raise
                except Exception as exc:                       # noqa: BLE001
                    pairs[tid][side.name] = SideResult(
                        errors=[f"{type(exc).__name__}: {exc}"[:300]])
        report.budget_spent = spent

        for task in chosen:
            tid = str(task.id)
            got = pairs.get(tid) or {}
            report.tasks.append(TaskAB(
                task_id=tid,
                base=got.get("base") or SideResult(),
                head=got.get("head") or SideResult(),
                selection_rule=rules.get(tid, "")))

        _check_pair(report.tasks, model, seed)

        # --- the noise baseline ------------------------------------------
        # Same commit on both sides: this run IS the noise measurement, so
        # it records its own flip rate. Different commits: the flip rate is
        # only what a saved baseline says it is -- never guessed from this
        # run's own differences, which contain the change.
        # A SWITCH pair runs one commit on purpose: its axis is the switch,
        # so it is a comparison, never a noise measurement.
        if base_commit == head_commit and not switch:
            report.noise = measure_flip_rate(report.tasks)

        if after_sides is not None:
            # Inside the try, so the trees are still there: the caller measures
            # more in them, and the `finally` below removes them either way.
            after_sides({s.name: Path(s.path) for s in sides if s.path})
    finally:
        from . import worktree as _wt
        # Never remove the repository itself or a directory that CONTAINS it.
        # `run(worktree_factory=...)` is injectable, and a factory answering
        # with the user's checkout would otherwise have its answer deleted --
        # the failure mode that cost this package's own working tree once (see
        # tests/test_bench_ab.py::_factory). The identity of a real side is
        # checked separately, below, by the attempt that imported from it.
        repo_resolved = repo_path.resolve()
        for info in opened:
            path = Path(getattr(info, "path", info)).resolve()
            if path == repo_resolved or repo_resolved.is_relative_to(path):
                continue
            try:
                _wt.exit_worktree(info, keep_if_changed=False)
            except Exception:                                  # noqa: BLE001
                pass
    return report


def _cmd_options_from_args(args: Any) -> dict[str, Any]:
    """The CLI's ``args`` as :func:`run`'s keywords. One place, so the parser and
    the call cannot drift apart."""
    def _list(name: str) -> list[str]:
        raw = getattr(args, name, None) or []
        if isinstance(raw, str):
            raw = [raw]
        out: list[str] = []
        for item in raw:
            out.extend(p.strip() for p in str(item).split(",") if p.strip())
        return out

    def _switch(name: str) -> dict[str, str]:
        """`--switch KEY=VALUE` (repeatable) as one dict; a row without
        '=' is refused by run()'s own gate, so the parsing here only
        splits."""
        out: dict[str, str] = {}
        for raw in getattr(args, name, None) or []:
            for item in str(raw).split(","):
                item = item.strip()
                if not item:
                    continue
                key, _, value = item.partition("=")
                out[key.strip()] = value.strip()
        return out

    return {
        "base": getattr(args, "base", "") or "origin/main",
        "head": getattr(args, "head", "") or "HEAD",
        "model": (getattr(args, "model", "") or "").strip(),
        "provider": getattr(args, "provider", "") or "",
        "backend": getattr(args, "backend", "") or "api",
        "repeat": int(getattr(args, "repeat", 3) or 3),
        "task_ids": _list("ab_task"),
        "tags": _list("tags"),
        "changes": getattr(args, "changes", "") or "",
        "budget": getattr(args, "budget", None),
        "seed": getattr(args, "seed", "") or "",
        "temperature": getattr(args, "temperature", "") or "",
        "noise_from": getattr(args, "noise_from", "") or "",
        "switch": _switch("ab_switch"),
        "profile": str(getattr(args, "ab_profile", "") or "").strip(),
    }
