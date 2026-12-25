"""A held lander is said once, and after its deadline it reaches a person.

The field case (reported from the 2026-12 wave runs; their logs are outside
this repository, so the counts are operator-reported and not re-derivable
here): a lander whose branch carries blocking findings is held by four sites in
``stages.py``, and every one of them called
``wave.record(run, "land_selfcheck_held", ...)`` on EVERY pass. The tick runs
the stage every ~2 minutes, so a held lander logged thousands of held events
over 36-64 h -- and no person was ever told. The event log was the only trace,
and a log nobody reads is not a person being told.

This file drives the entry point the tick calls (``stages.advance``) over a
waves root shaped like a held ``zz-land`` -- state.json, tasks.json,
``zz-land.landtest_result.json`` with nine findings, ``zz-land.landtest_seen``
holding that findings key four times, ``zz-land.landtest_served`` -- and moves a
fake clock 2 minutes per pass. Shapes only; no path is copied from the field.

The property, in four clauses:

* ONE held event per change of (reason kind, stable key), not one per pass;
  a growing attempt count is an event field, never part of the key;
* the hold's state lives in ``<tid>.held`` beside the run, and a clean result
  for the HEAD removes it and records ``land_selfcheck_released`` once;
* a changed findings set is a NEW hold and is said again;
* a hold older than ``agent.swarm.land_hold_deadline_h`` (default 6, 0 = off)
  that was never escalated reaches a person ONCE, through
  ``delfin.agent.attention.emit_attention`` -- the path ``guard._attention``
  uses.

The fixture moves the ``time`` module's clock so a test can move time
without sleeping seven hours; every verdict is the product's own.
"""

from __future__ import annotations

import json
import os
import shutil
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
    def key(findings: list[str], report_sha: str = "") -> str:
        """The key ``_self_check_hold`` counts seen findings by: the findings
        and the digest of the report they were judged on (``land_stale``; the
        record here carries none, which the stage reads as "")."""
        import hashlib
        return hashlib.sha256("\n".join([*findings, report_sha]).encode()
                              ).hexdigest()[:16]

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
    # the product already has (wave.root, wave._state_path, wave.alive).
    # Nothing here fakes a verdict.
    monkeypatch.setattr(wave, "root", lambda: h.root)
    monkeypatch.setattr(wave, "_state_path", lambda r: h.root / r / "state.json")
    monkeypatch.setattr(wave, "alive", lambda pid: False)
    # The clock: the module's ``time`` is what the hold reads, and patching it
    # keeps the base a BEHAVIOURAL control: it must fail on 210 events and 0
    # items, not on an AttributeError.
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
    # The deadline setting is read through land._swarm_settings() ->
    # delfin.user_settings.load_settings(); the Path.home patch above sends
    # that into the empty tmp home, so the module default is what applies.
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
    # The telling came from the attention path: the only route there is.
    events = [json.loads(line) for line in
              (held.root / RUN / "events.jsonl").read_text().splitlines()
              if line.strip()]
    assert not [e for e in events if e.get("kind") == "land_hold_tell_failed"], (
        "the attention path failed and no one was told")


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


# -- the other two hold shapes: a growing counter must not restart the clock


def test_a_duty_failing_hold_is_said_once_and_reaches_a_person(held):
    """RED on the fixed-hold branch (before this fix): 7 h of ticks gave 102
    held events and 101 releases, and nobody was told.

    The duty re-start bumps ``landtest_failed`` every pass, so the hold's key
    grew as ``attempts=N``: the helper saw a changed key, released and reopened
    the hold every pass, and the 6 h deadline was never reached. The key is
    the stable ``attempts`` now, the count travels in the event.
    """
    run_dir = held.root / RUN
    (run_dir / f"{TID}.landtest_result.json").unlink(missing_ok=True)

    def fake_start(run, tid, wt, base):
        (run_dir / f"{tid}.landtest_running").write_text("1\n")
        return {"id": tid, "did": "land-test started"}

    for _ in range(PASSES):
        stages.advance(RUN, start_land_test=fake_start)
        held.clock[0] += TICK_S
    events = _held_events(held)
    assert len(events) == 1, (
        f"{len(events)} held events over 7 h of duty-failing ticks; the hold "
        f"is said once per hold, not once per growing attempt count")
    assert events[0].get("hold") == "duty_failing", events[0]
    assert len(_attention_items(held.home)) == 1, (
        "the duty-failing hold never reached a person: the growing attempt "
        "count in the key restarted its 6 h deadline every pass")


def test_a_no_result_hold_is_said_once_and_reaches_a_person(held):
    """RED on the fixed-hold branch (before this fix): 7 h gave 207 held events
    and 206 releases, and nobody was told.

    A worktree with no readable HEAD makes ``_clean_for_head`` fail with
    "no readable HEAD", so the same pass takes the ``no_result`` hold site.
    """
    run_dir = held.root / RUN
    shutil.rmtree(held.wt)
    held.wt.mkdir()
    (run_dir / f"{TID}.landtest_result.json").unlink(missing_ok=True)
    _tick(held)
    events = _held_events(held)
    assert len(events) == 1, (
        f"{len(events)} held events over 7 h of no-result ticks; the hold is "
        f"said once per hold, not once per growing attempt count")
    assert events[0].get("hold") == "no_result", events[0]
    assert len(_attention_items(held.home)) == 1, (
        "the no-result hold never reached a person: the growing attempt "
        "count in the key restarted its 6 h deadline every pass")


def _marker_written(held: Held, marker: dict, *, age_h: float) -> None:
    """Write ``<tid>.held`` directly and backdate it ``age_h`` hours.

    The marker's own mtime is the deadline floor a damaged or since-less
    marker falls back to, so the case must set it -- a file written now
    would be a hold that started now.
    """
    import json as _json
    path = held.marker()
    path.write_text(_json.dumps(marker))
    stamp = held.clock[0] - age_h * 3600.0
    os.utime(path, (stamp, stamp))


def test_time_still_runs_from_a_marker_whose_since_is_missing(held):
    """RED on the fixed-hold branch: a marker without ``since`` aged to 0 every
    pass (``float(held.get("since") or now)``), so the deadline never came.

    The hold did not start at this pass: the file's own mtime says when it
    was written, and that is the floor the deadline is measured from.
    """
    _marker_written(held, {"kind": "findings", "key": held.key(FINDINGS),
                           "findings": len(FINDINGS),
                           "result": "scratch/landtest/result.json",
                           "escalated": None}, age_h=7.0)
    _tick(held, passes=1)
    assert len(_attention_items(held.home)) == 1, (
        "a marker without a usable 'since' kept restarting its deadline: "
        "the 7 h old file never reached a person")


def test_a_damaged_marker_keeps_its_mtime_as_the_deadline_floor(held):
    """RED on the fixed-hold branch: an unreadable marker became a NEW hold
    with ``since = now``, restarting the clock.

    The bytes in the file are unreadable; the file is still the record that a
    hold was written 7 h ago.
    """
    held.marker().write_text("{not json")
    stamp = held.clock[0] - 7.0 * 3600.0
    os.utime(held.marker(), (stamp, stamp))
    # First pass rewrites the marker with the mtime floor as its ``since``;
    # the second measures the age from that floor and tells the person.
    _tick(held, passes=2)
    assert len(_attention_items(held.home)) == 1, (
        "an unreadable marker restarted the deadline at now instead of "
        "keeping the file's own mtime as the floor")
    since = json.loads(held.marker().read_text()).get("since")
    assert since and since <= held.clock[0] - 6.0 * 3600.0, (
        f"the rewritten marker started at {since}, not at the file's own mtime")


def test_a_failed_telling_is_retried_hourly_and_gives_up_once(held, monkeypatch):
    """RED on the fixed-hold branch: a broken attention path wrote a
    ``land_hold_tell_failed`` event on EVERY 2-minute pass (720/day).

    One retry an hour, and after ``TELL_MAX_FAILURES`` attempts the hold
    records that it gave up, once -- instead of an unbounded event stream.
    """
    import delfin.agent.attention as _attention

    def boom(*a, **k):
        raise OSError("the attention inbox is not writable")

    monkeypatch.setattr(_attention, "emit_attention", boom)
    _tick(held)
    events = [json.loads(line) for line in
              (held.root / RUN / "events.jsonl").read_text().splitlines()
              if line.strip()]
    failed = [e for e in events if e.get("kind") == "land_hold_tell_failed"]
    # 7 h at one attempt per hour -> at most 8 attempts, not 210.
    assert 1 <= len(failed) <= 9, (
        f"{len(failed)} tell_failed events in 7 h of 2-minute ticks; a broken "
        f"channel is retried hourly, not every pass")
    assert held.marker().exists() and not json.loads(
        held.marker().read_text()).get("escalated"), (
        "a failed telling must not be stamped as delivered")
    gave_up = [e for e in events if e.get("kind") == "land_hold_tell_gave_up"]
    assert len(gave_up) <= 1, gave_up


def test_a_new_key_does_not_inherit_the_old_markers_start(held):
    """RED: a hold with a NEW key inherited the OLD marker's mtime as its
    ``since``, so a hold that had just started was reported as silent for 6 h.

    The marker's mtime is the deadline floor only for a marker that is still
    there and could not be read (or carried no usable ``since``). When the key
    changes the old marker is released (deleted) and the new hold starts NOW:
    the floor must be read after that release, not before it.
    """
    _tick(held, passes=1)
    assert held.marker().exists(), "the first hold has a marker"
    # The first hold has been going for 7 h: its marker is that old.
    stamp = held.clock[0] - 7.0 * 3600.0
    os.utime(held.marker(), (stamp, stamp))
    # A different findings set is a NEW hold. It takes MAX_RESUMES+1 passes
    # of the new key before the stage holds on it -- and the hold it opens
    # must start NOW, not at the old marker's mtime.
    held.write_record(FINDINGS[:8] + ["a tenth line the second measurement found"])
    _tick(held, passes=5)
    held_now = json.loads(held.marker().read_text())
    assert held_now.get("kind") == "findings"
    since = held_now.get("since")
    assert since and since >= held.clock[0] - 3600, (
        f"the new hold's since is {since}, not the time it started "
        f"(clock {held.clock[0]}); it inherited the old marker's mtime")
    assert _attention_items(held.home) == [], (
        "a hold that had just started was reported as silent for 6 h: it "
        "inherited the old marker's mtime as its own start")


def _hold_marker(held, **extra):
    m = {"kind": "findings", "key": held.key(FINDINGS),
         "findings": len(FINDINGS), "result": "scratch/landtest/result.json",
         "escalated": None}
    m.update(extra)
    return m


def test_a_since_less_marker_written_now_does_not_tell_at_once(held):
    """A marker with no usable ``since`` takes the file's mtime as its floor;
    one just written is a fresh hold and must not be told on its first pass."""
    _marker_written(held, _hold_marker(held), age_h=0.0)
    _tick(held, passes=1)
    assert _attention_items(held.home) == [], (
        "a hold marker written just now was told as if it had been silent for "
        "all time")
    assert not json.loads(held.marker().read_text()).get("escalated"), (
        "a fresh hold was stamped escalated")


def test_garbage_tell_failures_are_read_as_a_first_attempt(held, monkeypatch):
    """A ``tell_failures`` dict whose numbers are unreadable is read as no
    failed attempt yet, so the hold is told rather than crashing the tick."""
    _marker_written(held, _hold_marker(
        held, since=held.clock[0] - 7.0 * 3600.0,
        tell_failures={"n": "not a number", "at": "yesterday"}), age_h=7.0)
    _tick(held, passes=1)
    assert len(_attention_items(held.home)) == 1, (
        "a hold with unreadable tell_failures was not told: the tick crashed "
        "or skipped the attempt")


def test_the_telling_gives_up_at_the_twenty_fourth_failed_attempt(held, monkeypatch):
    """``failed >= TELL_MAX_FAILURES``: 23 failed attempts still retry (no
    give-up), the 24th gives up once and stops trying."""
    import delfin.agent.attention as _attention
    import delfin.agent.swarm.land_hold as _lh

    def boom(*a, **k):
        raise OSError("the attention inbox is not writable")

    monkeypatch.setattr(_attention, "emit_attention", boom)

    def last_events():
        return [json.loads(l) for l in
                (held.root / RUN / "events.jsonl").read_text().splitlines()
                if l.strip()]

    _marker_written(held, _hold_marker(
        held, since=held.clock[0] - 7.0 * 3600.0,
        tell_failures={"n": _lh.TELL_MAX_FAILURES - 2,
                       "at": held.clock[0] - 2 * _lh.TELL_RETRY_S}), age_h=7.0)
    _tick(held, passes=1)
    assert not [e for e in last_events() if e.get("kind") == "land_hold_tell_gave_up"], (
        f"gave up at attempt {_lh.TELL_MAX_FAILURES - 1}, one short of "
        f"TELL_MAX_FAILURES")
    _marker_written(held, json.loads(held.marker().read_text()), age_h=7.0)
    held.clock[0] += _lh.TELL_RETRY_S
    _tick(held, passes=1)
    assert len([e for e in last_events()
                if e.get("kind") == "land_hold_tell_gave_up"]) == 1, (
        "the 24th failed attempt did not record that the telling gave up")


def test_a_member_marked_held_is_reported_as_held_on_its_self_check(tmp_path):
    """The ``<tid>.held`` mark a land_hold writes is read as a hold the stage
    stopped at, not as an ordinary ending with a step still owed."""
    from delfin.agent.swarm import stall_reader

    d = tmp_path / "run"
    d.mkdir()
    (d / "zz-land.log").write_text(json.dumps({"type": "result"}) + "\n")
    (d / "zz-land.held").write_text("{}\n")
    why = stall_reader._has_next_step("zz-land", d, {"held"}, {})
    assert why == "held on its self-check", (
        f"the held mark read as {why!r}: a held lander with the land_hold "
        f"marker would be read as an ordinary ending")


def test_a_released_hold_is_no_longer_read_as_the_stage_holding_it():
    """``land_selfcheck_released`` after ``land_selfcheck_held`` gives the
    member its next step back; a held event alone still reads as held."""
    from delfin.agent.swarm import stall_reader

    held = [("land_selfcheck_held", "zz-land")]
    assert stall_reader._held_by_its_stage(held, "zz-land"), (
        "a recorded hold with nothing after it is not read as held")
    released = held + [("land_selfcheck_released", "zz-land")]
    assert stall_reader._held_by_its_stage(released, "zz-land") == "", (
        "a released hold is still read as the stage holding the member")
