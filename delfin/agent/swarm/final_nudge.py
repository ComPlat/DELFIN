"""The stage's nudge: a member the pass cannot act on is resumed ONCE, then
held for the manager.

Measured 2026-12-27 over five run directories (v5-guards-small,
v5-agent-security-small, v5-analysis-tools, v5-routing-picks, t-tui-p0):
an integrator could sit with NO ``<tid>.final``, NO live process and NO hold
marker, so the lander — which waits on ``<run>/<pkg>-int.final`` — and behind
it five zz-rev reviewers and zz-fix waited forever with nobody told.
``stages.advance``'s ladder ends in an ``else`` that marks a final; an
ending whose ``stop_reason`` no branch names (``incomplete``: F2) fell out of
the pass with no row at all, and F1's ``.final`` — written 6.7 s after a
resume while the session ran, on a 0-commit branch — hid the member from
every later pass (stages.py:1263 skips every ``tid`` with a ``.final``).

The shape is the run's own one-shot resume shape, the same one
``ceiling_resume`` (final_guard.py:170) and ``_integrator_empty``
(stages.py:1171) follow: the marker ``<tid>.final_nudged`` is written BEFORE
the resume (so a failed act cannot lose it), unlinked on ``wave.WaitTimeout``
or when the resume was only queued (the stage's own marker rules,
stages.py:1504-1509 / 1550-1556 / 1637-1641), and a SECOND such ending holds
the member through ``final_guard.undelivered`` — the existing hold shape, no
new ``HOLD_MARKERS`` entry (wave.py is hands-off).

Extracted from ``stages.advance`` (the size ratchet: the stage module is at
its ceiling, tests/fixtures/module_size_budget.txt rows 24 and 55 — module
2302, ``advance`` 416). ``advance`` calls :func:`stage_final_nudge` at its
fall-through point: the one call line the package allows.
"""
from __future__ import annotations

from pathlib import Path

from . import final_guard, wave

#: The endings a session ran to a natural end. These fall through the
#: ladder's ``else`` to ``_mark_final`` exactly as they did before the nudge
#: existed (the held lander's self-check hold, the member "ended twice
#: without asking"); they are the same words the swarm reads "done" with
#: (``capacity.py``'s ``!= "done"``, ``friction.py``'s ``stop != "done"``).
#: Any OTHER stop_reason reaching the ``else`` is an ending no branch names
#: (F2: ``incomplete``) -- which is what the nudge is for. Fail closed: an
#: ending this set does not name is nudged (a person is told), never silently
#: finalised.
_COMPLETED_STOP_REASONS = frozenset({"done", "end_turn"})

#: The fixed note the nudge resume sends. No member text reaches it: the
#: stage's own words, so nothing the member wrote is echoed anywhere.
NOTE = (
    "Your session ended, but the stage could not mark you final, so the "
    "members after you have not started. Run `git status` and "
    "`git log --oneline -3`. Commit any finished work by name. Make sure "
    "scratch/PR.md states what your branch delivers and the evidence; if "
    "your branch intentionally carries nothing, write one line "
    "`nothing to merge because <reason>` in scratch/PR.md. Then end your "
    "turn; the stage marks you final when your ending passes its checks."
)


def stage_final_nudge(run: str, tid: str, d: Path, res: dict,
                      busy: set) -> dict | None:
    """The pass's fall-through, in the one call ``advance`` makes.

    Conditions (all five must hold; 2 to 5 are each pinned by a test that
    goes red without them):

      1. no ``<tid>.final`` (the pass never re-examines a marked member);
      2. not alive by a FRESH ``wave.load_state`` read — never the snapshot
         the pass started with (F1's race), checked BEFORE the door is
         walked (the door defers a live member too, but its walk is not
         free);
      3. none of ``wave.HOLD_MARKERS`` on the member (F4: a held member is
         the manager's, not the nudge's);
      4. not in ``busy``, not ``_in_flight``, not ``resume_queued`` (F5: a
         real run in flight is not nudged, and a queued resume is already
         on its way);
      5. the ending's ``stop_reason`` names no branch of the ladder — the
         member fell through ``advance`` with no action (F2: ``incomplete``).

    First such ending: ONE resume with the fixed note (marker
    ``<tid>.final_nudged``, event ``final_nudge``). A second ending with the
    marker present is held as undelivered ``needs manager:`` — event
    ``member_needs_manager``, one per member. ``wave.WaitTimeout`` or a
    queued resume unlinks the marker (the one-shot rule).
    """
    # stages imports this module at import time; the import back is
    # deferred to the call so the two modules form no import-time cycle.
    from . import stages
    if (d / f"{tid}.final").exists():
        return None
    fresh = wave.load_state(run)["agents"].get(tid) or {}
    if wave.member_alive(fresh):
        return None
    if any((d / f"{tid}.{mark}").exists() for mark in wave.HOLD_MARKERS):
        return None
    if tid in busy or stages._in_flight(run, tid) or wave.resume_queued(run, tid):
        return None
    held_end = final_guard.final_guard(run, tid)
    if held_end is not None:
        # The door already holds this ending: its row STANDS. Return it so
        # ``advance`` appends it and stops -- ``_mark_final`` would walk the
        # same door a second time, and the door has side effects (it writes
        # ``<tid>.undelivered`` and records the event; ``ceiling_resume`` and
        # ``claim_gate.integrator_end`` RESUME the member). Measured: a
        # ``timeout`` ending recorded 2 ``member_undelivered`` events through
        # the doubled call, 1 on origin/main.
        return held_end
    stop = str((res or {}).get("stop_reason") or "")
    if stop in _COMPLETED_STOP_REASONS:
        # The session ran to a natural end: the ladder's ``else`` owns it and
        # ``_mark_final`` decides (the lander's hold, or the final). The nudge
        # is for endings NO branch names (F2), not for clean ones.
        return None
    if (d / f"{tid}.final_nudged").exists():
        # SECOND ending: hold for the manager through the undelivered shape.
        why = ("needs manager: ended again without an answer the stage "
               "could act on; the nudge resume was already spent")
        wave.record(run, "member_needs_manager", tid,
                    did="held: needs manager", why=why[:200])
        return final_guard.undelivered(run, tid, why)
    # The marker goes BEFORE the resume: a failed act cannot lose it.
    (d / f"{tid}.final_nudged").write_text(NOTE + "\n")
    wave.record(run, "final_nudge", tid,
                did="nudged once", why="no final, no process, no hold")
    try:
        got = wave.resume(run, tid, NOTE, wait_max_s=stages._stage_wait_s())
    except (wave.WaitTimeout, OSError):
        # Without the resume the note never reached the member; undo the
        # mark so the next pass nudges again instead of holding on the
        # strength of an ask nobody made (the .asked path's rule).
        (d / f"{tid}.final_nudged").unlink(missing_ok=True)
        raise
    if isinstance(got, dict) and not got.get("resumed"):
        # Queued for room (or declined): the drain launches it, and the
        # marker would have said the member was told. Undo it — the
        # deliverable-ask and dirty-resume paths' rule (stages.py:1550-1561).
        (d / f"{tid}.final_nudged").unlink(missing_ok=True)
        return {"id": tid, "did": "nudge queued for room",
                "why": str(got.get("why") or "")}
    return {"id": tid, "did": "nudged once: no final, no process, no hold"}
