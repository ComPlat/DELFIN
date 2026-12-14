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
