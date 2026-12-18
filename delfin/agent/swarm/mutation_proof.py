"""When the land duty's mutation gate stands in for "red on the base".

A test the bundle adds must be red on the base: green there, it measured
nothing (w67). A change that preserves behaviour -- a file split, a dedup, a
move behind a re-export -- cannot satisfy that by construction: its tests pin
behaviour the base already has, so every one of them is green there. Before
this module about ten such bundles were refused for that reason alone, with
every mutant of their moved code killed (2026-12-13).

The rule. ``not red on the base`` stays a blocking finding unless the
MUTATION PROOF stands, which needs all of:

* every test the bundle adds is green on the merged head
  (``added_not_green_on_head`` empty, measured by ``landcheck._measure``) and
  no failure is the bundle's own (``own`` empty);
* the mutation gate ran whole: not truncated, every chosen mutant applied
  (none ``unapplied``), at least :data:`MIN_MUTANTS` applied;
* EVERY applied mutant was killed by the bundle's own tests. The ordinary
  gate tolerates a surviving mutant outside the security-relevant modules
  (only ``blocking`` survivors are findings); the proof does not: a survivor
  of either kind means a changed decision no added test observes, which is
  exactly the gap a red-on-base test would have closed;
* every killed mutant sits on a line the bundle added or changed in a
  product file (``landcheck.mutants`` chooses only such lines; this re-checks
  the recorded ones against the diff, so a result whose mutants landed
  elsewhere cannot carry the proof).

Only a test whose base state is ``pass`` is covered. One that was SKIPPED on
the base or could not run there has no base verdict at all, and the proof
says nothing about it.

Why no refactor/feature distinction. The duty has no measured way to tell a
refactor from a feature: the only candidate is the bundle's own PR.md, which
the member writes, and a gate the member can declare itself out of is not a
gate. So the proof is accepted for any bundle, and its strength is what
excludes a feature: a feature whose tests are green on the base does not
exercise the new decisions, and their mutants survive (or there are none,
below :data:`MIN_MUTANTS`). The residual a reviewer should know: mutants
change decisions (conditions, comparisons, raises, bool returns, membership
constants), not computed values, so a new non-decisive value nobody asserts
is not seen by this proof -- nor by the ordinary gate.

The SQC landing path has the same idea as an operator script (a mutation
proof that replaces red-on-base for a characterization test, every mutant
red); this is the duty's own version on the duty's own mutant machinery.
"""

from __future__ import annotations

import re
import time

#: The fewest applied mutants that can carry the proof. Two would let a
#: change with one decisive line and its negation stand in; three needs at
#: least two distinct decisions observed (each line yields one or two).
MIN_MUTANTS = 3


def judge(result: dict, changed: dict[str, set[int]]) -> dict:
    """Whether the mutation proof stands for ``result``, with its counts.

    Input: a duty result after the mutation gate, and ``changed``, the added
    or changed lines per product file (``landcheck.added_lines``). Output:
    ``{"stands", "why", "applied", "killed", "survived", "blocking_survived",
    "on_changed_lines", "min_mutants"}``; ``why`` is "" when it stands and
    otherwise the first condition that failed, in the order of the module
    docstring.
    """
    killed = list(result.get("killed") or [])
    survived = list(result.get("survived") or [])
    applied = int(result.get("mutants_applied") or 0)
    on_changed = sum(1 for m in killed
                     if int(m.get("line") or 0) in (changed.get(m.get("file")) or ()))
    out = {"stands": False, "why": "", "applied": applied, "killed": len(killed),
           "survived": len(survived),
           "blocking_survived": sum(1 for m in survived if m.get("blocking")),
           "on_changed_lines": on_changed, "min_mutants": MIN_MUTANTS}
    not_green = list(result.get("added_not_green_on_head") or [])
    if "added_not_green_on_head" not in result:
        out["why"] = "the added tests' state on the head was not measured"
    elif not_green or result.get("own"):
        out["why"] = (f"{len(not_green)} added test(s) not green on the head"
                      if not_green else "a failure is the bundle's own")
    elif (result.get("truncated") or result.get("unapplied")
          or result.get("mutants_unmeasured")):
        out["why"] = "the mutation gate did not run whole"
    elif applied < MIN_MUTANTS:
        out["why"] = f"{applied} mutant(s) applied, at least {MIN_MUTANTS} needed"
    elif survived:
        out["why"] = f"{len(survived)} of {applied} mutants survived"
    elif len(killed) != applied or on_changed != applied:
        out["why"] = (f"{applied - on_changed} of {applied} mutants are not on a "
                      f"line the bundle changed")
    else:
        out["stands"] = True
    return out


def record(result: dict, changed: dict[str, set[int]]) -> None:
    """Write ``red_on_base`` and ``mutation_proof`` into ``result``.

    ``red_on_base`` is ``"measured"`` when no added test is green on the base,
    ``"mutation_proof"`` when some are and the proof stands for them, and
    ``"missing"`` otherwise -- the key a reviewer reads to see which proof
    carried a landing.
    """
    passing = [n for n in result.get("not_red") or [] if n.get("state") == "pass"]
    if not result.get("not_red"):
        result["red_on_base"] = "measured"
        return
    proof = judge(result, changed)
    result["mutation_proof"] = proof
    result["red_on_base"] = "mutation_proof" if proof["stands"] and passing else "missing"


def covers(result: dict, node: dict) -> bool:
    """True when the mutation proof stands in for this ``not_red`` entry."""
    return (result.get("red_on_base") == "mutation_proof"
            and node.get("state") == "pass")


#: A mutant run that ended without a report of cases because the selection
#: could not be COLLECTED: pytest's exit 2 (collection errors), 4 (the node
#: ids were not found) or 5 (nothing collected), or node ids with no case.
#: A timeout, a missing report or an internal error is not this shape.
_NOT_COLLECTED = re.compile(r"pytest exited [245]\b|have no case in the report"
                            r"|the report has no test case")


def collection_kill(why: str, result: dict) -> str:
    """How a mutant run that gave no verdict counts: ``"killed"`` or ``""``.

    Input: the run's refusal text and the duty result so far. A mutant of
    PRODUCTION code (``landcheck.product_files`` never yields test code) that
    leaves the bundle's tests uncollectable broke them -- a kill, but only
    when the SAME node ids ran green on the merged tree without the mutant
    (``added_not_green_on_head`` measured and empty). Anything else -- a
    timeout, no report, a head that was not green, a state never measured --
    is ``""``: the mutant is NOT measured, never survived and never a pass.
    """
    if not _NOT_COLLECTED.search(why or ""):
        return ""
    if "added_not_green_on_head" not in result or result["added_not_green_on_head"]:
        return ""
    return "killed"


# -- a mutant that does not finish: killed by timeout, with a control ---------

#: The per-mutant time limit (s). A mutant run that hits THIS limit, while the
#: same selection without the mutant finished in at most a third of it, did not
#: finish because of the mutant: a kill (the mutmut/Stryker convention). The
#: field case: negating the DIIS switch of an SCF made it crawl past 300 s
#: while the unmutated selection finished in seconds.
MUTANT_LIMIT_S = 300

#: The refusal ``landcheck.run_caged`` raises when a run exceeds its limit.
_TIMED_OUT = re.compile(r"the run did not finish within its \d+ s")


def measure_control(result: dict, run_selection, left) -> None:
    """Time the UNMUTATED selection once, before the mutants, in their tree.

    Input: the duty result, ``run_selection(limit)`` (the gate's caged pytest
    run of the mutants' selection) and the duty's ``left()``. Writes
    ``result["mutant_control"] = {"seconds", "limit_s", "green"}``, or
    ``{"why"}`` when the run gave no verdict; ``killed_by_timeout`` starts at
    0. A cage that cannot be built propagates, as everywhere in the duty.
    """
    from .branch_cage import CageUnavailable
    result["killed_by_timeout"] = 0
    if left() <= 0:
        return
    limit = min(left(), MUTANT_LIMIT_S)
    start = time.monotonic()
    try:
        got = run_selection(limit)
    except CageUnavailable:
        raise
    except RuntimeError as exc:
        result["mutant_control"] = {"why": str(exc)[:300]}
        return
    result["mutant_control"] = {
        "seconds": round(time.monotonic() - start, 2), "limit_s": round(limit, 1),
        "green": not any(state == "fail" for state in got.values())}


def timeout_kill(why: str, limit: float, result: dict) -> str:
    """Why a mutant run that gave no verdict is NOT a timeout kill; "" if it is.

    A kill needs all of: the run hit its time limit; that limit was the full
    per-mutant :data:`MUTANT_LIMIT_S` (a limit cut down by the duty's budget
    measures the budget, not the mutant); and the control
    (:func:`measure_control`) ran green in at most a third of that limit.
    Returns "not a timeout" for any other refusal.
    """
    if not _TIMED_OUT.search(why or ""):
        return "not a timeout"
    if limit < MUTANT_LIMIT_S:
        return (f"the duty's budget ({limit:.0f} s left), not the per-mutant "
                f"limit of {MUTANT_LIMIT_S} s, ended it")
    control = result.get("mutant_control") or {}
    if "seconds" not in control or not control.get("green"):
        detail = ((control.get("why") or "not measured")
                  if "seconds" not in control else "it was not green")
        return f"no green control run of the unmutated selection: {detail}"[:300]
    if control["seconds"] > limit / 3:
        return (f"the unmutated selection took {control['seconds']:.1f} s, more "
                f"than a third of the {limit:.0f} s limit")
    return ""


def no_verdict(result: dict, entry: dict, why: str, *, limit: float) -> None:
    """File a mutant run that raised: killed (by collection or by timeout) or
    ``mutants_unmeasured``.

    A kill goes into ``killed`` with ``by`` naming how, so the proof
    (:func:`judge`) and the blocking findings count it like any other kill;
    a timeout kill also raises ``killed_by_timeout``. An unmeasured timeout
    carries ``not_a_kill``, the reason the control did not allow it.
    """
    entry = {**entry, "why": why[:300]}
    if collection_kill(why, result):
        result.setdefault("killed", []).append({**entry, "by": "collection"})
        return
    reason = timeout_kill(why, limit, result)
    if not reason:
        result.setdefault("killed", []).append({**entry, "by": "timeout"})
        result["killed_by_timeout"] = result.get("killed_by_timeout", 0) + 1
        return
    if reason != "not a timeout":
        entry["not_a_kill"] = reason
    result.setdefault("mutants_unmeasured", []).append(entry)
