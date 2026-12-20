"""Releasing a model's hold resumes the members the outage held.

Follow-up to #1293 (item 4 of its final review): ``release_hold`` lifts the
MODEL hold and deafens the tick to the covered failures, but the members the
outage already left behind sit under their ``<tid>.endpoint_failed`` markers
unchanged -- the operator who fixed the key got the model back while every
held member still waited for a hand-resume. ``clear_stop`` has always resumed
the members ITS stop held, through one queue-bound path (``wave.resume`` with
``via_queue``, the caps and the host's room deciding the launch); the release
now goes through the SAME helper (``holdscan.resume_through_queue``), so one
solution lives in one place.

RED on the base: after the release the resume queue is empty and no
``resume_queued`` event names the members. The control (green on both sides,
it guards the refactor of ``clear_stop``) pins that clearing the emergency
stop still queues the members the host guard stopped.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, wave

# The waves fixture, the planted members and the model are the published
# fixtures of the release suite (same re-binding the settle suite uses); the
# fixture is re-declared under its canonical name, not merely imported.
from test_a_person_can_release_a_model_hold_after_fixing_its_cause import (  # noqa: F401
    MODEL, _plant)
from test_a_person_can_release_a_model_hold_after_fixing_its_cause import (
    waves as _waves)


@pytest.fixture
def waves(request):
    return request.getfixturevalue("_waves")


def _queued():
    p = wave.root() / "resume_queue.json"
    if not p.exists():
        return []
    return [(e["run"], e["id"]) for e in json.loads(p.read_text())]


def _release(model, reason):
    code = cli_swarm.main(["wave", "release-hold", model, "--reason", reason])
    return code


def test_the_release_queues_the_members_the_outage_held(waves):
    """RED on main: the release lifts the hold and resumes nobody. On the
    branch each member the hold row names is put on the resume queue (the
    same queue-bound path clear_stop uses), the queue holds it, and the run
    records a resume_queued event for it."""
    _plant(waves, "f4", ["m1", "m2"])
    guard.tick()
    assert MODEL in guard.model_holds()
    d = wave.run_dir("f4")
    assert (d / "m1.endpoint_failed").exists(), \
        "the stage must have held the member before the release means anything"
    _release(MODEL, "new key installed and verified")
    assert MODEL not in guard.model_holds()
    q = _queued()
    assert ("f4", "m1") in q and ("f4", "m2") in q, \
        f"the release lifted the hold but left every held member stranded: {q}"
    events = [json.loads(x) for x in
              (d / "events.jsonl").read_text().splitlines() if x.strip()]
    kinds = [e["kind"] for e in events]
    assert kinds.count("resume_queued") >= 2, kinds


def test_clear_stop_still_queues_the_members_its_stop_held(waves):
    """CONTROL (green on main AND on the branch): the shared-helper refactor
    must not change what clearing the emergency stop does -- the members it
    stopped go on the resume queue."""
    _plant(waves, "c4", ["m1"])
    d = wave.run_dir("c4")
    wave.stop("c4", "m1", by=wave.STOPPED_BY_THE_HOST_GUARD)
    guard.clear_stop()
    assert ("c4", "m1") in _queued()
    assert (d / "events.jsonl").exists()


def test_the_release_leaves_old_and_closed_runs_alone(waves):
    """A marker from an earlier outage (older than the hold's window) and a
    member of a run whose land stage a person closed are not relaunched by
    this release; the members of the current outage are."""
    import os
    _plant(waves, "o1", ["m1"])
    old = wave.run_dir("o1") / "m1.endpoint_failed"
    old.write_text("")
    os.utime(old, (1.0e9, 1.0e9))
    _plant(waves, "o2", ["m1"])
    (wave.run_dir("o2") / "m1.endpoint_failed").write_text("")
    (wave.run_dir("o2") / "zz-land.closed").write_text("closed by hand\n")
    _plant(waves, "o3", ["m1", "m2"])
    guard.tick()
    assert MODEL in guard.model_holds()
    _release(MODEL, "new key installed and verified")
    q = _queued()
    assert ("o3", "m1") in q and ("o3", "m2") in q, q
    assert ("o1", "m1") not in q and ("o2", "m1") not in q, q
