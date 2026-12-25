"""Every recorded stall shape is found in ONE tick, once per member and kind.

The tick's stall reader (``guard.find_stalls``) was blind to the members that
will never move again, and the audit of 2026-12-10 found them the hard way:

* nine held landers (the ``zz-land`` members of w252..w275) stood 36-64 h with
  no ``<tid>.final`` and were never raised. Each carries ``<tid>.realrun`` --
  and the reader skipped any member with a mark, because "the stage did act on
  it". A mark says a step was taken; it does not say no step is left.
* four members ended without ``.final`` and never raised: w283/dbf-a1
  (``refused``, dirty, one dirty resume, ended again), w287/dup-a1 (``error``,
  dirty), w287/sol-a1 (``done``, dirty) and w286/zz-rev-claims (``done``,
  dirty). Each run dir holds the member's ``.dirty`` and ``.dirty_resumed``.
* a member whose FIRST request died left a log that ends in a provider error
  and no result line, with its error-resume budget unspent as far as anyone
  reading the run dir could see -- invisible in the same way.
* the silent-hang member and the stale ``<tid>.realrun_running`` marker were already
  found; they are in this table so a later change cannot stop finding them.

What this file pins, in one call of the reader with a FIXED clock:

  * one row per recorded shape, each built as a temp run dir from the marker
    set the audit records -- marker files, event lines and state fields, never
    a copied member log and never a path from the recording host;
  * ONE call returns every row (on the base, the held lander, the
    first-request death and the audited dirty holds are missed);
  * three controls stay silent: a member alive and writing, a member with its
    ``.final``, and one waiting on a step of its own.

DRIVEN THROUGH THE PRODUCT: every case posts the table into a waves root and
calls ``guard.tick()`` -- the pass the systemd unit runs -- and reads what the
tick put in the attention inbox, not what a helper returned. The clock the
stall ages are measured on is the tick's own seam (``guard._now``), so the
table is the same on every machine: no case reads this host's uptime, its
load, its waves root or what it has installed.

WHICH CASE IS RED ON THE BASE, for which named reason:

* ``test_one_tick_finds_every_recorded_shape`` -- the base misses the held
  lander (``if marks: continue`` skips ``.realrun``), the first-request death
  and the audited dirty members, and it cannot name the shape it found.
* ``test_nothing_is_raised_for_a_member_that_can_go_on`` -- GREEN on the base
  and here (the control): it fails only if the new rule starts reporting a
  member whose stage still has a step.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import proc_identity
from delfin.agent.swarm import guard, stages, wave

#: The clock the tick reads. Far past every recorded mark, so the ages in the
#: table are exact and no case waits for a real minute to pass.
NOW = 1_800_000_000.0

#: What a member's log ends with. The agent writes one ``result`` line per
#: session; these are the shapes the audit recorded, not a log copied from it.
_DONE = {"type": "result", "stop_reason": "done", "tool_calls": [{"name": "bash"}]}
_REFUSED = {"type": "result", "stop_reason": "refused",
            "tool_calls": [{"name": "bash"}]}
#: A worked member that then lost the endpoint: it HAS tool calls, so the
#: stage walks it on to its ask/real-run/final steps instead of holding it.
_ERROR_WORKED = {"type": "result", "stop_reason": "error", "tool_calls": [{"name": "bash"}],
                 "error": "500 Internal Server Error from the endpoint"}
#: A member that never received an answer: no tool call at all.
_ERROR_FIRST = {"type": "result", "stop_reason": "error", "tool_calls": [],
                "error": "500 Internal Server Error from the endpoint"}


class Shape:
    """One recorded failure shape: how its run dir is built, and what the
    reader must say about it."""

    def __init__(self, run, tid, *, result=_DONE, age_h=40.0, marks=(),
                 mark_text=None, events=(), alive=False, final=False,
                 log=True, kind, asked_request=False):
        self.run, self.tid = run, tid
        self.result, self.age_h = result, age_h
        self.marks = tuple(marks)
        self.mark_text = dict(mark_text or {})
        self.events = list(events)
        self.alive, self.final, self.log = alive, final, log
        self.kind, self.asked_request = kind, asked_request


#: One row per recorded failure shape. The population: the nine held landers
#: of w252..w275 (one row), the four audited members of the 2026-12-10 audit,
#: the first-request death the w25x members leave, the silent-hang member and the
#: stale real-run marker.
SHAPES = [
    # -- what the reader was already finding, kept so a change cannot lose it --
    Shape("w271-stale", "s1", marks=("realrun", "realrun_running"), kind="realrun"),
    Shape("w260-hang", "h1", age_h=6.0, alive=True, kind="silent"),
    # -- the held landers of w252..w275: .realrun, and the stage's own hold ---
    Shape("w270-land", "zz-land", age_h=48.0, marks=("realrun",),
          events=[{"kind": "land_selfcheck_started", "id": "zz-land"},
                  {"kind": "land_selfcheck_held", "id": "zz-land", "findings": 3}],
          kind="held"),
    # -- the other hold a land stage records: a final mark it refused ---------
    # (``stages._mark_final`` writes ``land_final_held`` where a real-run
    # request could not be run twice). Same meaning as the self-check hold --
    # the stage stopped working the member and a person decides -- so the tick
    # must read this name too, or a lander held on its final mark stays silent.
    Shape("w273-finalheld", "zz-land2", age_h=48.0, marks=("realrun", "realrun_refused"),
          mark_text={"realrun_refused": "2\n"},
          events=[{"kind": "land_final_held", "id": "zz-land2",
                   "did": "final mark", "why": "its real-run request could not be run twice"}],
          kind="held"),
    # -- a start that died at its first request (the w25x reviewers) -----
    Shape("w252-first", "zz-rev-x1", result=_ERROR_FIRST, age_h=50.0,
          marks=("asked", "error_resumes"), mark_text={"error_resumes": "3\n"},
          kind="start-died"),
    # -- the 2026-12-10 audit: ended without .final, .dirty + .dirty_resumed --
    Shape("w283", "dbf-a1", result=_REFUSED,
          marks=("dirty", "dirty_resumed"), kind="ended"),
    Shape("w287-dup", "dup-a1", result=_ERROR_WORKED,
          marks=("dirty", "dirty_resumed"), kind="ended"),
    Shape("w287-sol", "sol-a1", marks=("dirty", "dirty_resumed"), kind="ended"),
    Shape("w286", "zz-rev-claims", marks=("dirty", "dirty_resumed"), kind="ended"),
]

#: Members that can go on, and must stay silent: alive and writing, final,
#: waiting on a step of its own (its real-run request is still to be run).
CONTROLS = [
    Shape("c-alive", "a1", age_h=0.05, alive=True, kind=""),
    Shape("c-final", "f1", final=True, kind=""),
    Shape("c-after", "w1", age_h=1.0, marks=("asked",), kind="",
          asked_request=True),
]

_ALIVE = []


def _a_gone_pid() -> int:
    """A pid whose process has ended and been reaped.

    NOT a large constant: ``pid_max`` is 2**22 here and the counter wraps, so
    a fixed "surely nobody has this" number is an ordinary pid on some host --
    and if it belonged to another user, ``kill(pid, 0)`` answers alive on the
    permission error, which is the opposite of what these rows need. A child
    we started and reaped is gone by construction (``tests/conftest.py``'s
    ``gone_pid`` fixture states the same rule), so the ended rows do not
    depend on this machine's process table.
    """
    p = subprocess.Popen([sys.executable, "-c", ""])
    p.wait(timeout=60)
    return p.pid


def _a_live_process() -> tuple[int, str]:
    """A process that is really running, with the fingerprint the state
    records for it -- so ``wave.member_alive`` answers True because the member
    IS alive, not because the case asked it to."""
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(300)"])
    _ALIVE.append(p)
    for _ in range(200):
        fingerprint = proc_identity.process_start(p.pid)
        if fingerprint:
            return p.pid, fingerprint
        time.sleep(0.02)
    raise AssertionError("no process fingerprint: the fixture cannot say "
                         "\"alive\" without measuring this machine's /proc")


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root and the host seams the tick reads, nothing else."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_now", lambda: NOW)
    monkeypatch.setattr(guard, "_attention", lambda kind, title, detail: BOX.append(
        {"kind": kind, "title": title, "detail": json.loads(detail)}))
    # The host: a quiet envelope, no sockets, no systemd -- this file is about
    # the member table, not about what this machine is doing.
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_honeytoken", lambda: {})
    monkeypatch.setattr(guard, "_rework_wave_stagings", lambda: [])
    monkeypatch.setattr(guard, "_ledger", lambda lim: {})
    monkeypatch.setattr(guard, "_state_file", lambda: root / "guard_state.json")
    # The bounds the reader judges with come from the HOST's user settings
    # otherwise, and this table is only the same on every machine if they do
    # not: a person's ``stall_ended_min`` would silence the ended rows and a
    # lower ``stall_realrun_min`` would rename the stale-marker reason.
    monkeypatch.setattr(guard, "_limits", lambda: dict(guard._GUARD_DEFAULTS))
    BOX.clear()
    yield root
    for p in _ALIVE:
        p.kill()
    del _ALIVE[:]


BOX: list[dict] = []


def _build(root: Path, shape: Shape) -> None:
    """Write the run dir exactly as the recorded shape leaves it."""
    d = root / shape.run
    d.mkdir(parents=True, exist_ok=True)
    log = d / (f"{shape.tid}.log" if shape.log else f"{shape.tid}.collected.log")
    log.write_text("" if shape.result is None else json.dumps(shape.result) + "\n")
    stamp = NOW - shape.age_h * 3600
    os.utime(log, (stamp, stamp))
    for ev in shape.events:
        with open(d / "events.jsonl", "a") as fh:
            fh.write(json.dumps({"t": stamp, "run": shape.run, **ev}) + "\n")
    for mark in shape.marks:
        (d / f"{shape.tid}.{mark}").write_text(shape.mark_text.get(mark, "x\n"))
    if shape.final:
        (d / f"{shape.tid}.final").write_text("final\n")
    if shape.alive:
        pid, fingerprint = _a_live_process()
    else:
        pid, fingerprint = _a_gone_pid(), ""    # reaped: the number is nobody's
    st = wave.load_state(shape.run)
    st.setdefault("agents", {})[shape.tid] = {
        "pid": pid, "proc_start": fingerprint, "log": str(log), "started": stamp,
        "worktree": str(d / shape.tid), "branch": f"wave/{shape.run}/{shape.tid}",
        "resumes": 1, "task": {"id": shape.tid, "base": "main", "brief": "b"}}
    st["driven"] = True
    wave._save_state(shape.run, st)
    tasks = []
    try:
        tasks = json.loads((d / "tasks.json").read_text())
    except (OSError, ValueError):
        tasks = []
    if not any(t.get("id") == shape.tid for t in tasks):
        tasks.append({"id": shape.tid, "base": "main"})
    (d / "tasks.json").write_text(json.dumps(tasks))


def _table(root: Path, rows) -> None:
    """Build every row, plus the two facts that live outside a member's own
    marker set: a stale real-run marker and a real-run request still to run."""
    for shape in rows:
        _build(root, shape)
    for shape in rows:
        d = root / shape.run
        if "realrun_running" in shape.marks:
            # The starter's pid, and no such process: the thread that wrote the
            # marker died with the run it had started.
            (d / f"{shape.tid}.realrun_running").write_text(str(_a_gone_pid()))
        if shape.asked_request:
            request = d / shape.tid / "scratch"
            request.mkdir(parents=True, exist_ok=True)
            (request / "realrun.json").write_text(json.dumps({"probe": "x"}))


def _raised(run: str, tid: str) -> list[dict]:
    out = []
    for item in BOX:
        if f"Swarm {run}/{tid} stalled" not in item["title"]:
            continue
        out.append({"kind": item["detail"].get("kind"),
                    "why": item["detail"].get("why")})
    return out


def _tick() -> dict:
    """The product's own pass: ``guard.tick``."""
    return guard.tick()


def test_one_tick_finds_every_recorded_shape(waves):
    """RED on the base for three named reasons: the held lander is skipped by
    ``if marks: continue`` (its ``.realrun`` reads as "the stage acted"), the
    first-request death carries ``.asked`` and is skipped the same way, and the
    four audited members are reported at best as an unnamed ``ended``. ONE
    tick must raise every row, once, with the shape it found named."""
    _table(waves, SHAPES)
    _tick()
    missing = []
    for shape in SHAPES:
        found = _raised(shape.run, shape.tid)
        kinds = [f["kind"] for f in found]
        if kinds != [shape.kind]:
            missing.append(f"{shape.run}/{shape.tid}: expected [{shape.kind}], "
                           f"got {kinds or 'nothing'}")
    assert not missing, "one tick did not find every recorded shape:\n" + "\n".join(missing)


def test_nothing_is_raised_for_a_member_that_can_go_on(waves):
    """GREEN on the base, and the control for the rule above: a member alive and
    writing, a member with its ``.final``, and one whose real-run request the
    stage has still to run are all members with a next step. If the new rule
    reports any of them it has replaced a miss with a false alarm."""
    _table(waves, CONTROLS)
    _tick()
    raised = [(s.run, s.tid, _raised(s.run, s.tid)) for s in CONTROLS]
    assert all(not r[2] for r in raised), f"a member with a next step was raised: {raised}"


def test_a_member_keeps_one_row_per_member_and_kind(waves):
    """``raise_stalls`` deduplicates on ``run/id:kind``: a held member that is
    also ended must not fill the inbox with two rows for one state, or a person
    reads the same hold twice and believes there are two problems."""
    _table(waves, [SHAPES[2]])               # the held lander: .realrun AND held
    _tick()
    assert len(_raised("w270-land", "zz-land")) == 1, BOX
    _tick()                                   # and not again on the next pass
    assert len(_raised("w270-land", "zz-land")) == 1, BOX


def test_a_hold_the_stage_resumed_after_is_not_a_hold(waves):
    """The stage's record decides, and only its LAST word: a lander held once
    and started again afterwards has a next step, so the tick must stay quiet
    even though the hold line is still in the run's log."""
    held = Shape("w272-land", "zz-land", age_h=30.0, marks=("realrun",),
                 events=[{"kind": "land_selfcheck_held", "id": "zz-land",
                          "findings": 2},
                         {"kind": "resumed", "id": "zz-land"}],
                 kind="")
    _table(waves, [held])
    _tick()
    assert _raised("w272-land", "zz-land") == [], BOX


#: What the tick must say about a member carrying exactly ONE ``<tid>.<mark>``
#: and no ``.final``, measured on this branch. ``""`` is the stage still having
#: a step (silent -- a FALSE ALARM the base could not even reach, since it
#: skipped every marked member); a ``why`` is the step having run out, which is
#: the stall. The table is the mark list itself: a name read from the run dir
#: but not written by ``stages.advance`` claims a step nobody took, and a name
#: dropped from the list hides a member the stage has finished with.
_MARK_TABLE = {
    "asked": "",                       # the real run, self-check and final are ahead
    "realrun": "",                     # read; the self-check and final are ahead
    "realrun_read_pending": "",        # the reading is owed
    "realrun_refused": "",             # refused once; the second try is owed
    "dirty": "",                       # resumed once before it is held
    "dirty_resumed": "held as dirty after its one dirty resume",
    "deliverable_asked": "",           # the report it was asked for is owed
    "no_deliverable": "held after its one resume",
    "empty_resumed": "held after its one resume",
    "integrator_empty": "",            # the arm it names has still to be taken
    "error_resumes": "",               # the budget is not spent (no counter file)
    "start_retried": "",               # the start it retried is still running
    "start_failed": "held as start-failed",
    "endpoint_failed": "held as endpoint-failed",
    "undelivered": "held as undelivered",    # final_guard's hold; a person decides
    "held": "held on its self-check",   # land_hold's hold; a person decides
    "landtest_asked": "",              # the self-check it asked for is owed
    "landtest_running": "",            # its self-check is in flight
    "landtest_done": "",               # the findings are still to be read
    "landtest_failed": "",             # its self-check failed; the hold is ahead
    "landtest_seen": "",               # seen once; the hold is at MAX_RESUMES
}


def test_every_stage_mark_is_read_for_the_step_it_leaves(waves):
    """One member per ``<tid>.<mark>`` ``stages.advance`` writes, each carrying
    that mark alone, read in one tick. What the tick says must be the table
    above: the marks whose steps are spent are reported, the marks with work
    still ahead are not.

    RED on the base for every row: ``if marks: continue`` skipped the member on
    the FIRST mark, so not one of them was read for its own step. The base
    answers its unnamed "ended and the stage did nothing with it" for the
    seventeen names outside its own three (``asked``, ``realrun``, ``final``)
    and nothing for those two -- neither is the step this table names, and the
    four real stalls (``.dirty_resumed``, ``.no_deliverable``,
    ``.empty_resumed``, ``.start_failed``, ``.endpoint_failed``) are never
    reported as the stalls they are.

    The table pins the LIST too, in ONE direction: a name DROPPED from
    ``_STAGE_MARKS`` that ``stages.advance`` does write moves that row, because
    the member's mark set then matches nothing and it is read as an unnamed
    ending. A name ADDED that the stage does not write is silent -- a member
    never carries a file for a name nobody writes, so its mark set is unchanged
    and no row moves. That asymmetry is why the list is also held against the
    names ``stages.py`` actually contains, below."""
    shapes = [Shape(f"w280-{m}", "m1", age_h=40.0, marks=(m,), kind="")
              for m in _MARK_TABLE]
    _table(waves, shapes)
    _tick()
    got = {}
    for shape in shapes:
        found = _raised(shape.run, shape.tid)
        got[shape.run.split("-", 1)[1]] = found[0]["why"] if found else ""
    assert got == _MARK_TABLE, (
        "a stage mark was read for the wrong step:\n" + "\n".join(
            f"  .{m}: expected {_MARK_TABLE[m]!r}, got {got.get(m)!r}"
            for m in _MARK_TABLE if got.get(m) != _MARK_TABLE[m]))


def test_a_cut_off_session_is_reported_only_once_its_retries_are_spent(waves):
    """A result line with NO stop reason is a session cut from outside (a stop,
    an OOM kill, a reboot): no ending, no ask, no report. The stage retries the
    start once, so the member is a stall only when the error-resume budget AND
    that one retry are spent -- before that its own stage still has a step, and
    a report then is a false alarm on a member about to move.

    RED on the base: the marked member was skipped whatever its budget said, so
    the cut-off session that IS spent was never reported."""
    spent = Shape("w281-cut", "c1", result={}, age_h=40.0,
                  marks=("asked", "error_resumes", "start_retried"),
                  mark_text={"error_resumes": "3\n"}, kind="ended")
    owed = Shape("w281-owed", "c2", result={}, age_h=40.0,
                 marks=("asked", "error_resumes"),
                 mark_text={"error_resumes": "3\n"}, kind="")
    _table(waves, [spent, owed])
    _tick()
    assert [f["why"] for f in _raised(spent.run, spent.tid)] == [
        "cut off and its retries are spent"], BOX
    assert _raised(owed.run, owed.tid) == [], (
        "a cut-off member that was never retried was reported: it still has "
        "its one start retry")


def test_a_worked_member_that_then_lost_the_endpoint_is_not_held(waves):
    """The endpoint hold is only the FIRST-REQUEST case: a member that made
    tool calls and then lost the endpoint DID get answers, so its stage walks
    it on to the ask/real-run/final steps and nothing is spent. Named
    ``start-died`` it would report a death the stage never suffered -- the
    false alarm ``_has_next_step``'s ``tool_calls`` test exists to stop.

    The pair is the control the single case cannot be: same marks, same spent
    budget, and the ONLY difference is whether the member ever got an answer."""
    worked = Shape("w282-worked", "e1", result=_ERROR_WORKED, age_h=40.0,
                   marks=("asked", "error_resumes"),
                   mark_text={"error_resumes": "3\n"}, kind="")
    first = Shape("w282-first", "e2", result=_ERROR_FIRST, age_h=40.0,
                  marks=("asked", "error_resumes"),
                  mark_text={"error_resumes": "3\n"}, kind="start-died")
    _table(waves, [worked, first])
    _tick()
    assert _raised(worked.run, worked.tid) == [], (
        "a member that worked before losing the endpoint was reported: its "
        "stage still has the ask/real-run/final steps")
    assert [f["kind"] for f in _raised(first.run, first.tid)] == ["start-died"], BOX


def test_a_member_that_a_hold_marker_holds_is_never_an_unnamed_ending(waves):
    """Every name in ``wave.HOLD_MARKERS`` is a step the stage STOPPED at.

    A member carrying one of them has been worked on and is now waiting for a
    person, so reporting it as "ended and the stage did nothing with it" is
    wrong twice: it says nobody worked the member, and it names no hold, so a
    reader does not know why it stopped. ``_STAGE_MARKS`` must contain every
    hold name -- if ``wave.HOLD_MARKERS`` grows and the stall reader's copy does
    not, the new hold falls through to that unnamed row and this case says so.

    RED on the base: its mark list is ``("asked", "realrun", "final")``, so all
    four holds (``.dirty``, ``.no_deliverable``, ``.start_failed``,
    ``.endpoint_failed``) sit outside it and are reported as the unnamed
    ending -- measured, ``.dirty`` comes back
    ``'ended and the stage did nothing with it'``."""
    shapes = [Shape(f"w288-{h}", "m1", age_h=40.0, marks=(h,), kind="")
              for h in wave.HOLD_MARKERS]
    _table(waves, shapes)
    _tick()
    unnamed = "ended and the stage did nothing with it"
    wrong = []
    for shape, hold in zip(shapes, wave.HOLD_MARKERS):
        found = _raised(shape.run, shape.tid)
        if [f["why"] for f in found] == [unnamed]:
            wrong.append(f".{hold} is read as '{unnamed}' -- it is a hold")
    assert not wrong, (
        "a hold marker fell through to the unnamed ending; add it to "
        "_STAGE_MARKS:\n" + "\n".join(wrong))


def test_one_stall_pass_reads_no_member_log(waves, monkeypatch):
    """``find_stalls`` must not read a member's log when the tick hands it the
    scan that already parsed it.

    The two-parses rule (``test_one_tick_parses_each_member_log_at_most_twice``)
    counts ``wave._last_result`` calls only, so a raw ``read_text`` at a third
    seam is invisible to it and the rule stays green while the pass re-reads
    every ended member's whole log once a minute. Measured: one 50 MB log cost
    0.10 s per pass against the base's 0.001 s -- the content was never used.

    This case counts the READS themselves, not the seam they go through. It is
    green on the base (the base never reaches the ended branch, so it reads
    nothing -- the base's own miss is the other cases' business) and red on the
    branch before this fix, which read the log to ask whether it exists."""
    shape = Shape("w289-nolog", "r1", age_h=40.0, marks=("asked",), kind="")
    _table(waves, [shape])
    log = (waves / shape.run / f"{shape.tid}.log")
    scan = {f"{shape.run}/{shape.tid}": {"res": _DONE, "mtime": log.stat().st_mtime}}
    reads: list[str] = []
    real = Path.read_text

    def counting(self, *a, **kw):
        reads.append(str(self))
        return real(self, *a, **kw)

    monkeypatch.setattr(Path, "read_text", counting)
    guard.find_stalls(guard._limits(), scan=scan)
    monkeypatch.undo()
    assert str(log) not in reads, (
        "one stall pass read the member's whole log, though the scan it was "
        "handed already holds the result: " + repr(reads))


def test_a_run_whose_event_log_cannot_be_read_is_reported_not_silenced(waves):
    """The event log is where a hold is recorded, so a reader that answers an
    unreadable one with silence is silent exactly where it matters.

    ``FileNotFoundError`` is the normal case and stays silent: a run another
    tool started has no such file, and no rule of ours can say anything about
    it. Any OTHER failure to read a file that IS there is not that case --
    nothing in the pass can tell what the stage did with the member, so the
    member is reported and a person decides.

    Driven at ``find_stalls``, the reader this change is about, because the
    tick also APPENDS to the same file while it observes the run: an unreadable
    file would break the writer before the reader was reached.

    RED on the base: it skipped the member on its ``.realrun`` mark and raised
    nothing at all, readable log or not. Red on this branch before the fix as
    well, where an unreadable log went down the same ``[]`` as an absent one.

    The unreadable file is a DIRECTORY here, not ``chmod 000``: a directory
    named ``events.jsonl`` raises ``IsADirectoryError`` on every machine,
    including for root, which a permission bit does not."""
    blind = Shape("w290-blind", "b1", age_h=40.0, marks=("realrun",), kind="")
    silent = Shape("w290-foreign", "b2", age_h=40.0, marks=("asked",), kind="")
    _table(waves, [blind, silent])
    (waves / blind.run / "events.jsonl").mkdir()      # there, and unreadable
    # The foreign run has no events.jsonl at all: the normal silent case.
    found = guard.find_stalls(guard._limits(), now=NOW)
    rows = {(r["run"], r["id"]): r for r in found}
    blind_row = rows.get((blind.run, blind.tid))
    assert blind_row is not None and blind_row["kind"] == "ended", (
        "a member whose run's event log cannot be read was silenced: "
        + repr(found))
    assert "event log cannot be read" in blind_row["why"], blind_row
    assert (silent.run, silent.tid) not in rows, (
        "a run with no event log at all is the normal case and must stay "
        "silent: " + repr(found))


def test_a_bare_reader_answers_what_the_tick_answers(waves):
    """``guard.find_stalls()`` with no scan must not report LESS than the tick.

    The tick hands its scan in, and before this fix a bare call answered
    ``[]`` for every member that carries a mark -- the very members this
    change exists to report. Nothing else in the product calls it bare, but a
    person, a probe and a reviewer do, and an answer that depends on whether
    the caller happened to pass an internal scan is the kind of silent
    disagreement this package is about.

    RED on the base: the base never reaches these members at all
    (``if marks: continue``), so it answers ``[]`` for the first-request death
    and for the held lander. Red on this branch before the fix as well, where
    the bare call went into ``_stall_kind`` with ``{}`` for the result and the
    ``start-died`` case could not be named."""
    death = Shape("w291-bare", "q1", result=_ERROR_FIRST, age_h=50.0,
                  marks=("asked", "error_resumes"),
                  mark_text={"error_resumes": "3\n"}, kind="start-died")
    held = Shape("w291-held", "q2", age_h=48.0, marks=("realrun",),
                 events=[{"kind": "land_selfcheck_held", "id": "q2"}], kind="held")
    _table(waves, [death, held])
    bare = {(r["run"], r["id"]): r["kind"]
            for r in guard.find_stalls(guard._limits(), now=NOW)}
    assert bare.get((death.run, death.tid)) == "start-died", (
        "a bare find_stalls() did not name the first-request death the tick "
        "names: " + repr(bare))
    assert bare.get((held.run, held.tid)) == "held", (
        "a bare find_stalls() did not report the held lander: " + repr(bare))
