"""Every detached land duty starts through one gate, in fair turns.

Measured 2026-12-21: the swarm-wide cap (``land_check_max_parallel``, 8) was
asked only where a builder proof and a re-measure started; a lander's first
or new-head land check started with no check. 20 land checks ran at once (load
377 on 384 cores) while an integrator's builder proof waited for hours, and
the tick's summary ("moved") never named the wait. A marker's pid was also
counted as a running duty by ``wave.alive`` alone, so a pid handed out again
(a kernel thread included) held a slot.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import builder_proof, guard, land, landcheck, stages, wave

DEAD = 2147483646        # a pid no process holds


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A swarm root of its own, a cap from the settings, no real git."""
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    cap = {"land_check_max_parallel": 8}
    monkeypatch.setattr(land, "_swarm_settings", lambda: cap)
    me = os.getpid()
    monkeypatch.setattr(wave, "alive", lambda pid: pid == me)
    monkeypatch.setattr(stages, "_head_of", lambda wt: "head1")
    monkeypatch.setattr(stages, "_measured", lambda run, tid: None)
    monkeypatch.setattr(stages, "_harness_base", lambda task, wt: "origin/main")
    monkeypatch.setattr(wave, "_member_file", lambda wt, rel: False)
    monkeypatch.setattr(landcheck, "_head", lambda wt: "head1")
    monkeypatch.setattr(landcheck, "read_record", lambda run, name: None)
    monkeypatch.setattr(landcheck, "added_tests", lambda wt, base: ["test_x"])
    monkeypatch.setattr(builder_proof, "_base", lambda run, tid: "origin/main")
    return tmp_path, cap


def _run(root: Path, name: str, *tids: str) -> str:
    d = root / name
    d.mkdir(exist_ok=True)
    (d / "state.json").write_text(json.dumps({"agents": {
        t: {"pid": DEAD, "worktree": str(root), "task": {"id": t}} for t in tids}}))
    return name


def _running(root: Path, n: int) -> list[Path]:
    """``n`` land checks running now, each in a run of its own."""
    out = []
    for i in range(n):
        _run(root, f"busy{i}", "zz-land")
        p = root / f"busy{i}" / "zz-land.landtest_running"
        p.write_text(str(os.getpid()))
        out.append(p)
    return out


def _land_gate(run: str, tid: str, started: list) -> dict | None:
    def start(r, t, wt, base):
        started.append((r, t))
        (wave.run_dir(r) / f"{t}.landtest_running").write_text(str(os.getpid()))
        return {"id": t, "did": "land-test started", "why": "test"}
    return stages._land_test_gate(run, tid, Path("."), {}, start=start)


def _proof_gate(run: str, tid: str, started: list) -> dict | None:
    def start(r, t, wt, base):
        started.append((r, t))
        (wave.run_dir(r) / f"{t}.proof_running").write_text(str(os.getpid()))
        return {"id": t, "did": "builder proof started", "why": "test"}
    row, _text = builder_proof.gate(run, tid, Path("."), "", starter=start)
    return row


def test_a_ninth_land_check_does_not_start_while_eight_run(swarm):
    root, _cap = swarm
    _running(root, 8)
    started: list = []
    row = _land_gate(_run(root, "late", "zz-land"), "zz-land", started)
    assert started == [], "a ninth land check started past the cap of 8"
    assert row["did"] == "waiting for a duty slot (0 ahead)", row


def test_a_land_check_starts_while_a_slot_is_free(swarm):
    root, _cap = swarm
    _running(root, 7)
    started: list = []
    _land_gate(_run(root, "late", "zz-land"), "zz-land", started)
    assert started == [("late", "zz-land")]


def test_a_builder_that_waited_first_gets_the_next_slot(swarm):
    """A free slot goes to the oldest waiter, not to whoever asks first."""
    root, cap = swarm
    cap["land_check_max_parallel"] = 1
    (busy,) = _running(root, 1)
    proofs: list = []
    checks: list = []
    integ = _run(root, "theta", "e4-int")
    lander = _run(root, "other", "zz-land")
    assert "waiting" in _proof_gate(integ, "e4-int", proofs)["did"]
    row = _land_gate(lander, "zz-land", checks)
    assert checks == [], "a land check started past the cap, ahead of the builder"
    assert row["did"] == "waiting for a duty slot (1 ahead)", row
    busy.unlink()                                  # the running duty ended
    row = _land_gate(lander, "zz-land", checks)    # the later waiter asks first
    assert checks == [], "a later land check took the slot the builder waited for"
    assert row["did"] == "waiting for a duty slot (1 ahead)", row
    _proof_gate(integ, "e4-int", proofs)
    assert proofs == [("theta", "e4-int")]
    queue = json.loads((root / builder_proof.QUEUE_NAME).read_text())["waiters"]
    assert [(w["run"], w["tid"]) for w in queue] == [("other", "zz-land")]


def test_a_reused_pid_that_began_after_the_marker_is_not_a_duty(swarm):
    root, _cap = swarm
    (marker,) = _running(root, 1)
    assert builder_proof.in_flight_pid(marker) is True
    assert builder_proof.duties_in_flight("busy0") == 1
    old = time.time() - 10 * 365 * 86400           # written long before this pid began
    os.utime(marker, (old, old))
    assert builder_proof.in_flight_pid(marker) is False
    assert builder_proof.duties_in_flight("busy0") == 0


def _queue(root: Path, *waiters: dict) -> None:
    (root / builder_proof.QUEUE_NAME).write_text(json.dumps({"waiters": list(waiters)}))


@pytest.mark.parametrize("gone", ["final", "closed", "no_run", "alive", "stale"])
def test_a_waiter_that_cannot_take_a_slot_drops_out(swarm, gone):
    root, cap = swarm
    cap["land_check_max_parallel"] = 1
    now = time.time()
    _run(root, "old", "p1-a1")
    w = {"run": "old", "tid": "p1-a1", "since": now - 60, "asked": now - 60}
    if gone == "final":
        (root / "old" / "p1-a1.final").write_text("")
    elif gone == "closed":
        (root / "old" / "zz-land.closed").write_text("")
    elif gone == "no_run":
        w["run"] = "vanished"
    elif gone == "alive":
        (root / "old" / "state.json").write_text(json.dumps({"agents": {
            "p1-a1": {"pid": os.getpid()}}}))
    else:
        w["asked"] = now - builder_proof.STALE_S - 60
    _queue(root, w)
    started: list = []
    _land_gate(_run(root, "late", "zz-land"), "zz-land", started)
    assert started == [("late", "zz-land")], f"a {gone} waiter held the slot"


def test_a_waiter_that_can_still_take_its_slot_keeps_its_turn(swarm):
    """The control for the case above: the same waiter, ended and asked
    lately, is ahead of a newcomer."""
    root, cap = swarm
    cap["land_check_max_parallel"] = 1
    now = time.time()
    _run(root, "old", "p1-a1")
    _queue(root, {"run": "old", "tid": "p1-a1", "since": now - 60, "asked": now - 60})
    started: list = []
    row = _land_gate(_run(root, "late", "zz-land"), "zz-land", started)
    assert started == [] and row["did"] == "waiting for a duty slot (1 ahead)", row


def test_a_waiter_that_asks_again_keeps_its_place_and_stays_fresh(swarm):
    root, _cap = swarm
    _running(root, 8)
    now = time.time()
    run = _run(root, "late", "zz-land")
    _queue(root, {"run": run, "tid": "zz-land", "since": now - 1000, "asked": now - 1000})
    started: list = []
    _land_gate(run, "zz-land", started)
    (w,) = json.loads((root / builder_proof.QUEUE_NAME).read_text())["waiters"]
    assert w["since"] == now - 1000 and w["asked"] >= now, w


def test_the_tick_summary_names_a_waiting_duty(monkeypatch):
    wait = {"id": "e4-int", "did": "waiting for a duty slot (3 ahead)", "why": "x"}
    monkeypatch.setattr(guard, "tick", lambda: {"runs": {
        "theta": {"stage": [wait], "events": []},
        "quiet": {"stage": [{"id": "a", "did": "land-test running"}], "events": []}}})
    lines: list[str] = []
    guard.loop(ticks=1, sleep=lambda s: None, log=lines.append)
    moved = json.loads(lines[0])["moved"]
    assert moved == {"theta": ["waiting for a duty slot (3 ahead)"]}, moved
