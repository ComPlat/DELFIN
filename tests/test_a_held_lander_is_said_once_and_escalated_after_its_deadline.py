"""A held lander is said once, and after its deadline it reaches a person.

The field case (measured on nine held runs, 2026-12): a lander whose branch
carries blocking findings is held by four sites in ``stages.py``, and every one
of them called ``wave.record(run, "land_selfcheck_held", ...)`` on EVERY pass.
The tick runs the stage every ~2 minutes, so w252 carried 2,283 held events and
w275 1,228 over 36-64 h -- and no person was ever told. The event log was the
only trace, and a log nobody reads is not a person being told.

This file drives the entry point the tick calls (``stages.advance``) over a
waves root shaped like w275's held ``zz-land`` -- state.json, tasks.json,
``zz-land.landtest_result.json`` with nine findings, ``zz-land.landtest_seen``
holding that findings key four times, ``zz-land.landtest_served`` -- and moves a
fake clock 2 minutes per pass. Shapes only; no path is copied from the field.

The property, in four clauses:

* ONE held event per change of (reason kind, findings key or attempt count),
  not one per pass;
* the hold's state lives in ``<tid>.held`` beside the run, and a clean result
  for the HEAD removes it and records ``land_selfcheck_released`` once;
* a changed findings set is a NEW hold and is said again;
* a hold older than ``agent.swarm.land_hold_deadline_h`` (default 6, 0 = off)
  that was never escalated reaches a person ONCE, through
  ``delfin.agent.attention.emit_attention`` -- the path ``guard._attention``
  uses. PR #1178's ``delfin/agent/swarm/proposal.py`` would carry the decision
  inbox; it is not on this base, so the attention route is the one that runs
  and the proposal call is written up in the package report, not built here.

The clock seam (``stages._now``) exists so a test can move time without
sleeping seven hours; every verdict is the product's own.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import landcheck, stages, wave

RUN = "w275"
TID = "zz-land"
#: The nine findings of the field run, in shape: each is one line a person
#: reads, and the SET is the hold's key.
FINDINGS = [f"blocking finding {i}: a line the harness measured" for i in range(9)]
HEAD = "a" * 40

#: 210 passes two minutes apart: seven hours of ticks.
PASSES = 210
TICK_S = 120


def _held_events(repo) -> list[dict]:
    """Every ``land_selfcheck_held`` event in the run's own log."""
    path = repo.root / RUN / "events.jsonl"
    if not path.exists():
        return []
    out = []
    for line in path.read_text().splitlines():
        try:
            ev = json.loads(line)
        except ValueError:
            continue
        if ev.get("kind") == "land_selfcheck_held":
            out.append(ev)
    return out


def _attention_items(home: Path) -> list[dict]:
    """Every event the attention inbox holds (``attention._inbox_path``)."""
    path = home / ".delfin" / "attention_inbox.jsonl"
    if not path.exists():
        return []
    out = []
    for line in path.read_text().splitlines():
        try:
            out.append(json.loads(line))
        except ValueError:
            continue
    return out


class Held:
    """A waves root holding one run shaped like the field's held lander."""

    def __init__(self, tmp_path):
        self.root = tmp_path / "waves"
        self.root.mkdir()
        self.home = tmp_path / "home"
        self.home.mkdir()
        self.wt = self._worktree(tmp_path)
        self._write_run()
        self.clock = [time.time()]

    def _worktree(self, tmp_path) -> Path:
        """The lander's worktree: a real git tree, so ``_head_of`` answers.

        Only ``rev-parse HEAD`` is ever asked of it (``stages._head_of`` ->
        ``land.git``); the run's record supplies the verdict, and the record is
        keyed by this HEAD. A bare git dir would answer the same; a worktree is
        what production has.
        """
        import subprocess
        wt = tmp_path / "wt"
        wt.mkdir()
        (wt / "scratch").mkdir()
        (wt / "scratch" / "PR.md").write_text("# the lander's report\n")
        git = lambda *a: subprocess.run(["git", *a], cwd=str(wt), check=True,
                                        capture_output=True, text=True)
        git("init", "-q", "-b", "main")
        git("-c", "user.email=t@example.invalid", "-c", "user.name=t",
            "add", "-A")
        git("-c", "user.email=t@example.invalid", "-c", "user.name=t",
            "commit", "-qm", "the lander's branch")
        return wt

    def head(self) -> str:
        import subprocess
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(self.wt),
                              check=True, capture_output=True,
                              text=True).stdout.strip()

    def _write_run(self) -> None:
        run = self.root / RUN
        run.mkdir()
        self.log = self.root / "member.log"
        # A member whose turn reached the model and ended cleanly: the stage
        # then decides about the lander's final mark (what this file tests).
        self.log.write_text('{"type": "session"}\n'
                            '{"type": "result", "stop_reason": "end_turn"}\n')
        (run / "state.json").write_text(json.dumps({"agents": {TID: {
            "worktree": str(self.wt), "branch": "main",
            "log": str(self.log),
            # No live process: the stage acts on an ended member. `wave.alive(0)`
            # is TRUE (0 is the caller's own process group to os.kill), so the
            # fixture sets the pid the way the field's ended member has it.
            "pid": 1, "resumes": 0,
            "task": {"id": TID, "base": "origin/main"}}}}))
        (run / "tasks.json").write_text(json.dumps(
            [{"id": TID, "base": "origin/main"}]))
        # w275's held shape, in outline: the ask already happened (``.asked``),
        # the lander already wrote its request, and the harness measured this
        # HEAD. Without these three the pass takes the "never asked" branch and
        # never reaches the findings hold this run was actually held on.
        (run / f"{TID}.asked").write_text("")
        (self.wt / landcheck.REQUEST_REL).write_text('{"base": "origin/main"}')
        self.write_record(FINDINGS)
        # The field shape: the same findings key seen four times, past
        # MAX_RESUMES (3), which is what holds the lander at all.
        (run / f"{TID}.landtest_seen").write_text(
            " ".join([self.key(FINDINGS)] * 4) + "\n")
        (run / f"{TID}.landtest_served").write_text(
            " ".join([self._served_key(FINDINGS)] * 1) + "\n")

    @staticmethod
    def key(findings: list[str]) -> str:
        """The key ``_self_check_hold`` counts seen findings by."""
        import hashlib
        return hashlib.sha256("\n".join(findings).encode()).hexdigest()[:16]

    def _served_key(self, findings: list[str]) -> str:
        """The key ``_note_served`` records (HEAD plus findings)."""
        import hashlib
        return hashlib.sha256((HEAD + "\n" + "\n".join(findings)).encode()
                              ).hexdigest()[:16]

    def write_record(self, findings: list[str], head: str | None = None) -> None:
        """The HARNESS's record (``landcheck.read_record`` -> run dir)."""
        (self.root / RUN / f"{TID}.landtest_result.json").write_text(json.dumps({
            "head": head if head is not None else self.head(),
            "base": "origin/main",
            "ok": not findings,
            "findings": list(findings),
            "seconds": 12.0,
        }))

    def marker(self) -> Path:
        return self.root / RUN / f"{TID}.held"


@pytest.fixture
def held(tmp_path, monkeypatch):
    h = Held(tmp_path)
    # The waves root, the state path, liveness and the clock: each is a seam
    # the product already has (wave.root, wave._state_path, wave.alive,
    # stages._now). Nothing here fakes a verdict.
    monkeypatch.setattr(wave, "root", lambda: h.root)
    monkeypatch.setattr(wave, "_state_path", lambda r: h.root / r / "state.json")
    monkeypatch.setattr(wave, "alive", lambda pid: False)
    # The clock: the product's own seam on the branch (``stages._now``), and on
    # the base -- which has no seam -- the module's ``time`` is what the four
    # sites read. Patching both keeps the base a BEHAVIOURAL control: it must
    # fail on 210 events and 0 items, not on an AttributeError.
    monkeypatch.setattr(stages, "_now", lambda: h.clock[0], raising=False)
    monkeypatch.setattr(stages.time, "time", lambda: h.clock[0])
    # The attention inbox lives under ~ ; isolate it (test_attention's own
    # pattern) and mute the desktop transport so the suite never notifies.
    monkeypatch.setattr(Path, "home", lambda: h.home)
    import delfin.agent.notify as notify
    monkeypatch.setattr(notify, "send_notification", lambda *a, **k: True)
    monkeypatch.setattr(notify, "send_remote_trigger",
                        lambda *a, **k: notify.TriggerResult(sent=False,
                                                             error="test"))
    # A resume the stage asks for is counted, never launched: no member
    # session exists in this test, and what is under test is what the stage
    # RECORDS, not whether a model answered.
    monkeypatch.setattr(wave, "resume",
                        lambda run, tid, note="", **kw: {"resumed": True})
    # The deadline setting is read through wave.settings; keep the default.
    monkeypatch.setenv("DELFIN_TEST_NO_SETTINGS", "1")
    return h


def _tick(h: Held, passes: int = PASSES) -> None:
    """One tick's stage pass, ``passes`` times, two minutes apart."""
    for _ in range(passes):
        stages.advance(RUN)
        h.clock[0] += TICK_S


# -- the property -------------------------------------------------------------


def test_a_held_lander_is_said_once_over_seven_hours_of_ticks(held):
    """RED on the base: it records one held event per pass (210 of them).

    The stage is the tick's own entry (``stages.advance``), the run is the
    field's shape, and only the clock is moved. After the change the same
    seven hours say it once.
    """
    _tick(held)
    events = _held_events(held)
    assert len(events) == 1, (
        f"{len(events)} held events for {PASSES} passes (2 min apart, 7 h); "
        f"the hold is said once per change, not once per tick")


def test_a_held_lander_reaches_a_person_after_its_deadline(held):
    """RED on the base: nobody is told, ever (0 inbox items).

    Six hours is ``agent.swarm.land_hold_deadline_h``'s default. The item names
    the run, the member, the findings count, the result file and the options a
    person has -- not just "held".
    """
    _tick(held)
    items = _attention_items(held.home)
    assert len(items) == 1, (
        f"{len(items)} attention items over 7 h; a hold older than the 6 h "
        f"deadline reaches a person exactly once")
    item = items[0]
    said = f"{item.get('title', '')}\n{item.get('detail', '')}"
    assert RUN in said, said
    assert TID in said, said
    assert str(len(FINDINGS)) in said, said
    assert "result.json" in said, said
    # The options are the three the decision has: a person's waiver, rework,
    # or closing the run.
    assert item.get("options"), item
    assert len(item["options"]) >= 3, item
    # The telling came from the attention path, not a failed attempt at one
    # that does not exist: `proposal` is not a module on this base, so a
    # spurious `land_hold_proposal_failed` is the record of a call the product
    # can never make, and it would hide the real transport from a reader.
    events = [json.loads(line) for line in
              (held.root / RUN / "events.jsonl").read_text().splitlines()
              if line.strip()]
    failed = [e for e in events if e.get("kind") == "land_hold_proposal_failed"]
    assert not failed, failed


def test_the_person_is_told_only_after_the_deadline(held):
    """The escalation waits: at 5 h 58 min nobody has been told, at 6 h they are.

    An alert that fires on the first pass is not a deadline, and a hold that
    reaches a person after one tick would page someone for every held lander
    the stage has ever held.
    """
    # 179 passes = 358 min = 5 h 58 min, under the 6 h deadline.
    _tick(held, passes=179)
    assert _held_events(held), "the hold itself is said at once"
    assert _attention_items(held.home) == [], (
        "told before the deadline: a hold is a hold until it outlives 6 h")
    # Two more passes cross it.
    _tick(held, passes=2)
    assert len(_attention_items(held.home)) == 1


def test_a_changed_findings_set_is_a_new_hold_and_is_said_again(held):
    """RED on the base: 2 x 60 passes give 120 events; the property wants 2.

    A lander that comes back with DIFFERENT findings is a new thing to say --
    the reason key moved. The escalation stays once: the person already has
    this run's item, and a second one for the same hold would be noise.
    """
    _tick(held, passes=60)
    held.write_record(FINDINGS[:8] +
                      ["a tenth line the second measurement found"])
    _tick(held, passes=60)
    events = _held_events(held)
    assert len(events) == 2, (
        f"{len(events)} held events; a changed findings set is a new hold "
        f"(2 expected: one per key)")
    kinds = {str(e.get("kind")) for e in events}
    assert kinds == {"land_selfcheck_held"}


def test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker(held):
    """CONTROL: a clean record says nothing more -- true on base and branch.

    It is the case that proves the fixture behaves like the product: the base
    records no held event for a clean record either, so this passes on both.

    The release claim is NOT here. It used to sit below this assertion behind
    ``if held.marker().exists():``, and by that point in the test the hold has
    already been cleared, so the branch was false and every assertion inside
    was skipped -- the test was green on the base while measuring nothing.
    ``test_a_clean_result_ends_the_hold_and_records_the_release`` carries that
    claim on a fresh fixture, where the hold is genuinely armed.
    """
    _tick(held, passes=30)
    held.write_record([])          # clean for this HEAD
    before = len(_held_events(held))
    _tick(held, passes=10)
    assert len(_held_events(held)) == before, (
        "a clean, final lander says nothing more (true on the base too)")


def test_a_clean_result_ends_the_hold_and_records_the_release(held):
    """RED on the base: the end of a hold is recorded nowhere.

    The base has no marker to remove and records no ``land_selfcheck_released``
    at all, so a reader of the run directory watches a hold that never lifts.
    This is the branch's own half of the release claim, on a fresh fixture
    where the hold is genuinely armed -- the control test above runs its clean
    phase after the hold has already been cleared, so it cannot carry this.
    """
    _tick(held, passes=2)
    assert held.marker().exists(), (
        "a held lander leaves the marker its release has to remove")

    held.write_record([])          # the harness now measures the same HEAD clean
    _tick(held, passes=2)
    assert not held.marker().exists(), "a clean result ends the hold"

    events = [json.loads(line) for line in
              (held.root / RUN / "events.jsonl").read_text().splitlines()
              if line.strip()]
    released = [e for e in events if e.get("kind") == "land_selfcheck_released"]
    assert len(released) == 1, (
        f"{len(released)} release events for one hold that ended; the end of a "
        f"hold is recorded once, so a person can see it ended")


def test_only_the_clock_seam_moves_and_the_deadline_still_fires(held, monkeypatch):
    """RED if ``_now`` ignores its seam and falls through to ``time.time()``.

    The fixture above moves ``stages._now`` and ``time.time`` to the SAME
    clock, so a ``_now`` that dropped the seam branch would read the same fake
    time and no assertion would notice. Here only the seam advances: the
    ``time`` module is frozen at the start. A ``_now`` that honours the seam
    ages the hold 7 h and reaches a person; one that falls through to
    ``time.time()`` sees age 0 and says nothing.
    """
    frozen = held.clock[0]
    monkeypatch.setattr(stages.time, "time", lambda: frozen)
    _tick(held)
    assert held.marker().exists(), "the hold is recorded"
    items = _attention_items(held.home)
    assert len(items) == 1, (
        f"{len(items)} attention items; the stage clock seam moved 7 h and the "
        f"hold outlived the 6 h deadline")
