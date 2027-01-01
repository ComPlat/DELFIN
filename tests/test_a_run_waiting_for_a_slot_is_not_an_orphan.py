"""A run waiting for a slot is not an orphan (swarm-jam-waiting-slot).

Measured 2026-12-27: 7 wave starts were refused because the jam report listed
runs as ORPHAN whose remaining members were only waiting behind the live cap
or on the resume queue. The rule then lived only as a Python heredoc in the
operator's jam_report.sh; this package moves it into
``delfin.agent.swarm.run_orphans`` and fixes its two defects.

Which tests are RED on origin/main, and for which named reason:

* the whole file: on origin/main ``delfin.agent.swarm.run_orphans`` does not
  exist, so collection fails with ``ImportError: cannot import name
  'run_orphans'`` (measured on a ``git archive origin/main`` copy) -- the
  file is new with this wave;
* a_run_waiting_behind_the_live_cap_is_not_an_orphan -- main's rule (the
  heredoc, run here as ``tests/fixtures/orphan_rule_main.py``) has no
  startable/waiting-task rule: it answers ORPHAN; the new module answers
  waiting-slot and names the cap.
* a_resume_queued_before_a_later_ended_is_not_lost -- main's rule reads the
  queued flag from EVENTS (a later ``ended`` resets it): ORPHAN; the new
  module reads ``wave.resume_queue()``: waiting-slot (resume queued).

Controls GREEN on BOTH sides (same verdict from main's rule fixture and the
new module): reviewers waiting on an integrator with no final, no live pid
and no queue -> orphan; ``land_selfcheck_held`` -> orphan; ``zz-land.final``
-> skipped; a live member -> live; each excluded prefix -> skipped; a run
born 15 days ago -> skipped; last ended done without a marker ->
waiting-slot (the heredoc's own rule, unchanged).

Plus the product-surface tests: ``main()``'s exact line format (the
``wave_start.sh`` sed keeps working) and ``mcp_server.h_runs`` carrying
``flow`` per run. No real member, no network, no real pid beyond the test
process's own.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import mcp_server, run_orphans, wave

# The cap sentence the test asserts on, read from the product's own function
# instead of retyped: startable.why_not builds it as ``f"{n} member(s) live
# across the swarm, the cap is {cap}"`` (startable.py:169).
from delfin.agent.swarm.autoscale import live_cap as _live_cap

NOW = time.time()


# -- the fake root ---------------------------------------------------------------------

def _fake_root(tmp_path, monkeypatch, **cfg):
    """A waves root in tmp_path wired through the swarm settings, the way the
    existing swarm tests fake it (test_holds_and_queued_resumes... :110)."""
    root = tmp_path / "waves"
    root.mkdir()
    base = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                max_load_per_core=1e9)
    base.update(cfg)
    monkeypatch.setattr(wave, "settings", lambda: dict(base))
    return root


def _run(root, name, tasks=None, agents=None, events=(), **files):
    """One fake run: state.json, tasks.json, events.jsonl and any marker."""
    d = root / name
    d.mkdir()
    (d / "state.json").write_text(json.dumps(
        {"agents": agents or {}, "repo": "."}))
    (d / "tasks.json").write_text(json.dumps(tasks or []))
    lines = []
    for ev in events:
        lines.append(json.dumps({"t": ev.pop("t", NOW), **ev}))
    if lines:
        (d / "events.jsonl").write_text("\n".join(lines) + "\n")
    for marker in files:
        (d / marker).write_text("x\n")
    return d


def _live_agent(tid, provider="", model=""):
    """A state agent record that is live by liveness: this test process's own
    pid (a pid that exists; no /proc dependency -- os.kill works everywhere)."""
    return {"pid": os.getpid(), "task": {"provider": provider, "model": model},
            "worktree": "/nonexistent-worktree", "log": "/nonexistent.log"}


# -- main's rule, the fixture copy of the operator's heredoc ---------------------------
#
# Loaded from tests/fixtures/orphan_rule_main.py (a faithful transcription of
# the rule as jam_report.sh had it BEFORE this wave), so the controls prove
# the new module did not change the verdicts main gave.

def _main_rule(run_root, run):
    path = Path(__file__).parent / "fixtures" / "orphan_rule_main.py"
    import importlib.util
    spec = importlib.util.spec_from_file_location("orphan_rule_main", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.classify(run_root, run)


def _cap_wording(cfg):
    """The cap sentence with the cap filled in, built from the product's own
    live_cap so the test never retypes the number's plumbing."""
    cap = _live_cap(cfg)
    return f"member(s) live across the swarm, the cap is {cap}"


# -- the two defects: RED on main ------------------------------------------------------

def test_a_run_waiting_behind_the_live_cap_is_not_an_orphan(tmp_path, monkeypatch):
    """a1, a2 final; the reviewers and the lander are in tasks.json but not
    started; their after refs are final; the swarm live cap is reached by
    other fake live members. New rule: waiting-slot, why names the cap.
    Main's rule: ORPHAN (no startable rule at all)."""
    cfg = dict(wave._DEFAULTS, waves_root=str(tmp_path / "waves"),
               min_available_gb=0, max_load_per_core=1e9, max_live=1)
    root = _fake_root(tmp_path, monkeypatch, max_live=1)
    _run(root, "a1", tasks=[
        {"id": "zz-land", "after": ["a1/r1.final", "a1/r2.final"],
         "provider": "p", "model": "m"},
    ], agents={}, events=[{"t": NOW - 100, "kind": "started", "id": "a1"}],
        **{"r1.final": None, "r2.final": None})
    # other fake live members reach the cap (max_live=1): they are alive in
    # their own run's state, which live_members() counts.
    other = root / "other"
    other.mkdir()
    (other / "state.json").write_text(json.dumps(
        {"agents": {"x1": _live_agent("x1")}}))
    (other / "tasks.json").write_text("[]")

    verdict = run_orphans.classify("a1")
    assert verdict["verdict"] == "waiting-slot", verdict
    assert _cap_wording(cfg) in verdict["why"], verdict

    # main's rule, the fixture copy: the same run was an orphan.
    old = _main_rule(root, "a1")
    assert old["verdict"] == "orphan", old


def test_a_resume_queued_before_a_later_ended_is_not_lost(tmp_path, monkeypatch):
    """A resume queued for the run's integrator, recorded BEFORE a later
    'ended' event: the heredoc's event walk reset queued on 'ended' and
    called the run ORPHAN. The queue FILE still holds the entry, so the new
    module says waiting-slot (resume queued)."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "rz1", tasks=[
        {"id": "i1", "after": [], "provider": "p", "model": "m"},
    ], agents={}, events=[
        {"t": NOW - 200, "kind": "resume_queued", "id": "i1"},
        {"t": NOW - 100, "kind": "ended", "id": "i1", "stop_reason": "error"},
    ])
    (root / "resume_queue.json").write_text(json.dumps(
        [{"run": "rz1", "id": "i1", "queued_at": NOW - 150, "note": "n"}]))

    verdict = run_orphans.classify("rz1")
    assert verdict["verdict"] == "waiting-slot", verdict
    assert "resume" in verdict["why"].lower(), verdict

    old = _main_rule(root, "rz1")
    assert old["verdict"] == "orphan", old


# -- controls: GREEN on both sides ------------------------------------------------------

def test_reviewers_waiting_on_an_unended_integrator_are_the_real_orphan(tmp_path, monkeypatch):
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "ro1", tasks=[
        {"id": "rev", "after": ["ro1/int"], "provider": "p", "model": "m"},
    ], agents={}, events=[
        {"t": NOW - 100, "kind": "ended", "id": "int", "stop_reason": "error"},
    ])
    # the integrator has no final marker, no live pid, no queue entry
    assert run_orphans.classify("ro1")["verdict"] == "orphan"
    assert _main_rule(root, "ro1")["verdict"] == "orphan"


def test_land_selfcheck_held_is_an_orphan(tmp_path, monkeypatch):
    root = _fake_root(tmp_path, monkeypatch)
    # The hold is the LAST event: an ``ended`` after it resets held=False
    # (the heredoc's walk), and the run would fall through to the plain
    # orphan fallback -- so this case is the one that reaches the held
    # branch, and the why names the hold, not the fallback.
    _run(root, "ld1", tasks=[], agents={}, events=[
        {"t": NOW - 100, "kind": "started", "id": "zz-land"},
        {"t": NOW - 90, "kind": "land_selfcheck_held", "id": "zz-land"},
    ])
    row = run_orphans.classify("ld1")
    assert row["verdict"] == "orphan"
    assert row["why"] == "held by the land selfcheck"
    assert _main_rule(root, "ld1")["verdict"] == "orphan"


def test_a_running_land_selfcheck_skips_its_run(tmp_path, monkeypatch):
    """A ``land_selfcheck_started`` whose pid is still alive: the run is
    ``skipped`` ("land selfcheck running"), the pre-wave rule's own skip, kept.
    Kills the negate_condition mutant at the ``startswith("land_selfcheck")``
    scan: negating it drops this event from the scan, ``last`` stays None and
    the run answers orphan instead of skipped."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "sc1", tasks=[], agents={}, events=[
        {"t": NOW - 200, "kind": "started", "id": "zz-land"},
        {"t": NOW - 100, "kind": "land_selfcheck_started", "id": "zz-land",
         "pid": os.getpid()},
    ])
    row = run_orphans.classify("sc1")
    assert row["verdict"] == "skipped", row
    assert row["why"] == "land selfcheck running", row


def test_a_land_selfcheck_with_an_unreadable_pid_is_not_a_skip(tmp_path, monkeypatch):
    """A ``land_selfcheck_started`` whose pid cannot be read as a number: the
    conversion raises, the guard answers False -- the duty is NOT treated as
    running on a pid nobody can vouch for, and the run falls through to its
    other verdict. Kills the flip_return mutant at that guard's ``return
    False``: flipping it would skip the run on an unreadable pid."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "sc2", tasks=[], agents={}, events=[
        {"t": NOW - 100, "kind": "land_selfcheck_started", "id": "zz-land",
         "pid": "not-a-number"},
    ])
    row = run_orphans.classify("sc2")
    assert row["verdict"] != "skipped", row
    assert row["why"] != "land selfcheck running", row


def test_zz_land_final_is_skipped(tmp_path, monkeypatch):
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "zz1", tasks=[], agents={},
         events=[{"t": NOW - 100, "kind": "ended", "id": "zz-land",
                  "stop_reason": "done"}], **{"zz-land.final": None})
    assert run_orphans.classify("zz1")["verdict"] == "skipped"
    assert _main_rule(root, "zz1")["verdict"] == "skipped"


def test_a_live_member_is_live(tmp_path, monkeypatch):
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "lv1", tasks=[{"id": "b1", "after": [], "provider": "p", "model": "m"}],
         agents={"b1": _live_agent("b1")}, events=[
             {"t": NOW - 100, "kind": "started", "id": "b1"}])
    assert run_orphans.classify("lv1")["verdict"] == "live"
    assert _main_rule(root, "lv1")["verdict"] == "live"


@pytest.mark.parametrize("prefix", ["sqc-", "manta", "m-", "weddell", "night-",
                                    "a-", "control-", "funnel-", "dash-", "cd-",
                                    "vb-", "x-"])
def test_each_excluded_prefix_is_skipped(tmp_path, monkeypatch, prefix):
    root = _fake_root(tmp_path, monkeypatch)
    name = prefix + "wave1"
    _run(root, name, tasks=[{"id": "t1", "after": [], "provider": "p", "model": "m"}],
         agents={}, events=[{"t": NOW - 100, "kind": "started", "id": "t1"}])
    assert run_orphans.classify(name)["verdict"] == "skipped"
    # The why, not just the verdict: kills the mutant that drops the
    # prefix/suffix check (a1's fix_test.py strengthening).
    assert "excluded name" in run_orphans.classify(name)["why"]
    assert _main_rule(root, name)["verdict"] == "skipped"


@pytest.mark.parametrize("suffix", ["-2112", "-1912"])
def test_each_excluded_suffix_is_skipped(tmp_path, monkeypatch, suffix):
    root = _fake_root(tmp_path, monkeypatch)
    name = "w" + suffix
    _run(root, name, tasks=[], agents={}, events=[])
    assert run_orphans.classify(name)["verdict"] == "skipped"
    assert "excluded name" in run_orphans.classify(name)["why"]
    assert _main_rule(root, name)["verdict"] == "skipped"


def test_a_run_born_15_days_ago_is_skipped(tmp_path, monkeypatch):
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "old1", tasks=[], agents={}, events=[
        {"t": NOW - 15 * 86400, "kind": "started", "id": "t1"}])
    assert run_orphans.classify("old1")["verdict"] == "skipped"
    assert _main_rule(root, "old1")["verdict"] == "skipped"


def test_the_age_skip_is_strict_at_the_boundary(tmp_path, monkeypatch):
    """The age skip fires only STRICTLY above MAX_AGE_S. A run exactly MAX_AGE_S
    old is NOT skipped (a start at the threshold is still young enough); one
    instant past it is. Kills the swap_operator mutant at the comparison
    (``>`` -> ``>=``): the threshold run would be skipped under ``>=``."""
    root = _fake_root(tmp_path, monkeypatch)
    now = 1_000_000_000.0  # frozen clock: the boundary must be exact, not racy
    monkeypatch.setattr(run_orphans.time, "time", lambda: now)
    _run(root, "age-at", tasks=[], agents={}, events=[
        {"t": now - run_orphans.MAX_AGE_S, "kind": "started", "id": "t1"}])
    _run(root, "age-past", tasks=[], agents={}, events=[
        {"t": now - run_orphans.MAX_AGE_S - 1, "kind": "started", "id": "t1"}])
    assert run_orphans.classify("age-at")["verdict"] != "skipped"
    assert run_orphans.classify("age-past")["verdict"] == "skipped"


def test_last_ended_done_without_a_marker_is_waiting_slot(tmp_path, monkeypatch):
    """The heredoc's own rule, unchanged: a last 'ended' with stop_reason
    done and none of the markers is a waiting-slot."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "dn1", tasks=[], agents={}, events=[
        {"t": NOW - 100, "kind": "ended", "id": "t1", "stop_reason": "done"}])
    assert run_orphans.classify("dn1")["verdict"] == "waiting-slot"
    assert _main_rule(root, "dn1")["verdict"] == "waiting-slot"


def test_last_ended_done_with_a_marker_is_an_orphan(tmp_path, monkeypatch):
    """Same rule from the other side: the endpoint_failed marker turns it
    into an orphan (heredoc's marker list, unchanged)."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "dn2", tasks=[], agents={}, events=[
        {"t": NOW - 100, "kind": "ended", "id": "t1", "stop_reason": "done"}],
        **{"t1.endpoint_failed": None})
    assert run_orphans.classify("dn2")["verdict"] == "orphan"
    assert _main_rule(root, "dn2")["verdict"] == "orphan"


@pytest.mark.parametrize("marker", ["final", "undelivered", "dirty",
                                    "endpoint_failed", "no_deliverable",
                                    "proof_held"])
def test_every_hold_marker_blocks_the_waiting_slot_it_blocks(tmp_path, monkeypatch, marker):
    """Every element of the product's hold-marker list does its job: a last
    ``ended`` done WITH the marker is an orphan, the SAME run without the
    marker is a waiting-slot. One run per marker, both shapes: dropping any
    single element from ``HOLD_MARKERS`` (the duty's drop_constant_element
    mutant at the tuple) flips this marker's run to waiting-slot and fails
    here -- the verdict of a done+marker run alone cannot tell, because the
    fallback verdict is also orphan; the waiting-slot side is what exposes
    the dropped element. The fixture control (pre-wave rule, same list)
    answers the same."""
    root = _fake_root(tmp_path, monkeypatch)
    name = "hm-" + marker.replace("_", "-")
    ended = {"t": NOW - 100, "kind": "ended", "id": "t1", "stop_reason": "done"}
    _run(root, name + "-with", tasks=[], agents={}, events=[ended],
         **{f"t1.{marker}": None})
    _run(root, name + "-without", tasks=[], agents={}, events=[ended])
    with_m = run_orphans.classify(name + "-with")["verdict"]
    without_m = run_orphans.classify(name + "-without")["verdict"]
    assert with_m == "orphan", (marker, with_m)
    assert without_m == "waiting-slot", (marker, without_m)
    assert _main_rule(root, name + "-with")["verdict"] == "orphan"
    assert _main_rule(root, name + "-without")["verdict"] == "waiting-slot"


# -- the jam gate must not be optimistic: ready semantics, not could-start -------
#
# Measured defect (FINAL REVIEW): ``classify`` counted a waiting task as
# startable by ``startable._could_start`` -- the tick's CHEAP half, deliberately
# ``any(wave.ended(r))`` and blind to a proof hold (startable.py:18-35 documents
# why: it avoids ``wave.ready``'s observation side effect, right for a cost
# filter, wrong for a gate). So a run whose only waiting task waits on a
# proof-held arm, or on a ``.final`` ref a person never delivered, read as
# ``waiting-slot`` ("a waiting task could start") while ``wave.ready`` is False
# and no tick will ever start it. The jam gate then stopped refusing for work
# that was NOT going to happen. The fix asks ``wave.ready``'s answer -- all of
# ``after`` ended (or ``after_min`` met), and no proof hold -- without its event
# side effect, because this module is read-only by construction.

def test_a_run_waiting_on_a_proof_held_arm_is_an_orphan(tmp_path, monkeypatch):
    """The lander waits on ``a1/r1.final`` and ``a1/r2.final``; BOTH finals
    exist, so every ref ended and only ``a1``'s proof hold
    (``r1.proof_held``) keeps ``wave.ready`` False: no tick starts the lander,
    it is an ORPHAN, not waiting-slot. Every ref ended is what makes this the
    proof-hold case and not the undelivered-final one below: RED with the
    proof-hold check in ``_ready_without_observation`` removed."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "a1", tasks=[], agents={}, events=[
        {"t": NOW - 200, "kind": "ended", "id": "r1", "stop_reason": "done"},
        {"t": NOW - 200, "kind": "ended", "id": "r2", "stop_reason": "done"},
    ], **{"r1.final": None, "r2.final": None, "r1.proof_held": None})
    _run(root, "int", tasks=[
        {"id": "zz-land", "after": ["a1/r1.final", "a1/r2.final"],
         "provider": "p", "model": "m"},
    ], agents={}, events=[{"t": NOW - 100, "kind": "started", "id": "i1"}])

    verdict = run_orphans.classify("int")
    assert verdict["verdict"] == "orphan", verdict
    # The control: every ref ended, and wave.ready is False for the proof hold.
    task = {"after": ["a1/r1.final", "a1/r2.final"]}
    assert all(wave.ended(r) for r in task["after"])
    monkeypatch.setattr(wave, "moved_dependencies", lambda task: [])
    assert wave.ready(task) is False


@pytest.mark.parametrize("wait_s, expected", [(0, "waiting-slot"), (1e9, "orphan")])
def test_after_min_met_waits_only_as_long_as_after_wait_s(tmp_path, monkeypatch,
                                                         wait_s, expected):
    """``after_min``: one of two refs ended. With ``after_wait_s`` 0 the task
    may start now (waiting-slot); with a wait nobody will live to see, no
    tick starts it (orphan). RED with the ``after_min`` branch never firing
    (wait 0 case) and with the wait ignored (wait 1e9 case)."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "a1", tasks=[], agents={}, events=[
        {"t": NOW - 200, "kind": "ended", "id": "r1", "stop_reason": "done"},
    ], **{"r1.final": None})
    task = {"id": "zz-land", "after": ["a1/r1.final", "a1/r2.final"],
            "after_min": 1, "after_wait_s": wait_s, "provider": "p", "model": "m"}
    _run(root, "int", tasks=[task], agents={},
         events=[{"t": NOW - 100, "kind": "started", "id": "i1"}])
    verdict = run_orphans.classify("int")
    assert verdict["verdict"] == expected, verdict


def test_a_closed_land_stage_skips_its_run(tmp_path, monkeypatch):
    """A person closed the run's land stage (``zz-land.closed``): the run is
    not waiting on anything and is skipped. RED with the land_closed skip
    dropped."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "zc1", tasks=[{"id": "zz-land", "after": ["zc1/r9.final"],
                              "provider": "p", "model": "m"}], agents={},
         events=[{"t": NOW - 100, "kind": "started", "id": "r9"}],
         **{"zz-land.closed": None})
    verdict = run_orphans.classify("zc1")
    assert verdict["verdict"] == "skipped", verdict


def _parity_cases():
    """The branches of ``wave.ready``: no after, proof hold, all ended,
    after_min met with the wait passed, after_min met with the wait pending,
    and too few ended."""
    two = ["a1/r1.final", "a1/r2.final"]
    return [
        ("no after", {}, {}),
        ("proof hold", {"after": two}, {"r1.final": None, "r2.final": None,
                                         "r1.proof_held": None}),
        ("all ended", {"after": two}, {"r1.final": None, "r2.final": None}),
        ("after_min met", {"after": two, "after_min": 1, "after_wait_s": 0},
         {"r1.final": None}),
        ("after_min wait pending", {"after": two, "after_min": 1,
                                    "after_wait_s": 1e9}, {"r1.final": None}),
        ("too few ended", {"after": two, "after_min": 2}, {"r1.final": None}),
    ]


@pytest.mark.parametrize("name, task, files", _parity_cases(),
                         ids=[c[0] for c in _parity_cases()])
def test_the_pure_gate_answers_what_wave_ready_answers(tmp_path, monkeypatch,
                                                       name, task, files):
    """``startable._ready_without_observation`` is a copy of ``wave.ready``'s
    decision half (wave.py is not edited here): for every branch the two
    answer the same, with ``ready``'s observation (``moved_dependencies``)
    stubbed. If either side changes alone, this goes red."""
    from delfin.agent.swarm import startable
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "a1", tasks=[], agents={}, events=[], **files)
    monkeypatch.setattr(wave, "moved_dependencies", lambda task: [])
    expected = {"no after": True, "proof hold": False, "all ended": True,
                "after_min met": True, "after_min wait pending": False,
                "too few ended": False}[name]
    assert wave.ready(dict(task)) is expected
    assert startable._ready_without_observation(dict(task)) is expected


def test_a_run_waiting_on_an_undelivered_final_ref_is_an_orphan(tmp_path, monkeypatch):
    """Two arms both ended, but only one stage marked its ``.final``: the other
    ``.final`` ref does not exist, so ``wave.ready`` is False (not all of
    ``after`` ended) and no tick starts the run -- an ORPHAN. ``_could_start``
    said True (one ``.final`` exists -> any() True) and hid it as waiting-slot.
    RED on the unfixed code, green after."""
    root = _fake_root(tmp_path, monkeypatch)
    # a1: both members ended done; only r1's stage was marked final.
    _run(root, "a1", tasks=[], agents={}, events=[
        {"t": NOW - 200, "kind": "ended", "id": "r1", "stop_reason": "done"},
        {"t": NOW - 200, "kind": "ended", "id": "r2", "stop_reason": "done"},
    ], **{"r1.final": None})
    # The lander waits on both finals; r2.final is absent (undelivered).
    _run(root, "int", tasks=[
        {"id": "zz-land", "after": ["a1/r1.final", "a1/r2.final"],
         "provider": "p", "model": "m"},
    ], agents={}, events=[{"t": NOW - 100, "kind": "started", "id": "i1"}])

    verdict = run_orphans.classify("int")
    assert verdict["verdict"] == "orphan", verdict
    task = {"after": ["a1/r1.final", "a1/r2.final"]}
    assert wave.ready(task) is False


# -- the age skip reads the first line, not the whole history --------------------------
#
# Measured defect (FINAL REVIEW): ``classify`` parsed the WHOLE events.jsonl
# (read_text on every line) before the 14-day age skip, and ``h_runs``
# classifies every run dir under the waves root (1511 entries measured). A run
# born more than MAX_AGE_S ago is skipped whatever its history says, so the
# full parse is wasted on exactly the runs that need none of it -- the heredoc
# read only the first line for the age. The fix peeks the first line, computes
# the age, and skips before the full parse.

def test_an_old_run_is_skipped_without_parsing_its_whole_history(tmp_path, monkeypatch):
    """A run born MAX_AGE_S+1 ago with a large events.jsonl: the verdict is the
    age skip, and the full history is NOT parsed. The observable is how many
    lines ``json.loads`` is asked to parse: the age skip reads the first line
    only, so the count is 1, not the file's length. RED on the unfixed code
    (the full parse runs, count == number of lines), green after."""
    root = _fake_root(tmp_path, monkeypatch)
    old = time.time() - (run_orphans.MAX_AGE_S + 1)
    # 500 history lines AFTER the old birth: a full parse reads all of them.
    lines = [json.dumps({"t": old, "kind": "started", "id": "m0"})]
    lines += [json.dumps({"t": old + i, "kind": "ended", "id": f"m{i}"})
              for i in range(1, 500)]
    d = root / "oldrun"
    d.mkdir()
    (d / "state.json").write_text(json.dumps({"agents": {}, "repo": "."}))
    (d / "tasks.json").write_text("[]")
    (d / "events.jsonl").write_text("\n".join(lines) + "\n")

    real_loads = run_orphans.json.loads
    calls = {"n": 0}

    def counting_loads(s, *a, **k):
        calls["n"] += 1
        return real_loads(s, *a, **k)

    monkeypatch.setattr(run_orphans.json, "loads", counting_loads)
    verdict = run_orphans.classify("oldrun")
    assert verdict["verdict"] == "skipped", verdict
    assert "days ago" in verdict["why"], verdict
    # The age skip parsed the first line only; the full history was not read.
    assert calls["n"] == 1, (calls["n"], "the full history was parsed for an old run")


def test_a_recent_run_still_parses_its_history(tmp_path, monkeypatch):
    """The control: a run born recently is NOT age-skipped, so its full history
    IS parsed (the count is the file's length). Passes on both base and branch
    -- it pins that the early skip did not break the normal path."""
    root = _fake_root(tmp_path, monkeypatch)
    recent = time.time() - 100
    lines = [json.dumps({"t": recent, "kind": "started", "id": "m0"})]
    lines += [json.dumps({"t": recent + i, "kind": "ended", "id": f"m{i}",
                          "stop_reason": "done"}) for i in range(1, 50)]
    d = root / "recentrun"
    d.mkdir()
    (d / "state.json").write_text(json.dumps({"agents": {}, "repo": "."}))
    (d / "tasks.json").write_text("[]")
    (d / "events.jsonl").write_text("\n".join(lines) + "\n")

    real_loads = run_orphans.json.loads
    calls = {"n": 0}

    def counting_loads(s, *a, **k):
        calls["n"] += 1
        return real_loads(s, *a, **k)

    monkeypatch.setattr(run_orphans.json, "loads", counting_loads)
    run_orphans.classify("recentrun")
    # Every line of the history was parsed (plus tasks.json/state.json reads
    # use json.loads too, so the count is >= the event-line count).
    assert calls["n"] >= len(lines), (calls["n"], len(lines))


# -- main(): the line format wave_start.sh reads ---------------------------------------

def test_main_prints_the_lines_wave_start_reads(tmp_path, monkeypatch, capsys):
    """A root with 2 orphans and 1 waiting-slot run: stdout carries the two
    ORPHAN lines plus the summary; the waiting-slot line goes to stderr; the
    sed expression wave_start.sh uses yields 2. Driven through the module's
    own entry point -- ``python -m ... --root`` -- the way the operator's
    jam_report.sh will call it; the in-process ``main()`` is checked for its
    return value separately."""
    root = _fake_root(tmp_path, monkeypatch, max_live=1)
    # orphan 1: real orphan (ref unended, nothing live, nothing queued)
    _run(root, "oo1", tasks=[
        {"id": "rev", "after": ["oo1/int"], "provider": "p", "model": "m"}],
        agents={}, events=[{"t": NOW - 100, "kind": "ended", "id": "int",
                            "stop_reason": "error"}])
    # orphan 2: held by the land selfcheck (no waiting task: the hold, not
    # a startable wait, is what the rule must catch)
    _run(root, "oo2", tasks=[], agents={}, events=[
        {"t": NOW - 200, "kind": "started", "id": "zz-land"},
        {"t": NOW - 100, "kind": "land_selfcheck_held", "id": "zz-land"}])
    # waiting-slot: behind the live cap (a live member of another run)
    _run(root, "ws1", tasks=[
        {"id": "b1", "after": ["ws1/a1.final"], "provider": "p", "model": "m"}],
        agents={}, events=[{"t": NOW - 100, "kind": "started", "id": "a1"}],
        **{"a1.final": None})
    other = root / "other"
    other.mkdir()
    (other / "state.json").write_text(json.dumps(
        {"agents": {"x1": _live_agent("x1")}}))
    (other / "tasks.json").write_text("[]")

    n = run_orphans.main([])     # the --root flag is exercised by the
    # ``python -m`` test below; here the monkeypatched settings point at the
    # same fake root, which is how the product reads its root.
    out = capsys.readouterr()
    assert n == 0, "a report exits 0; the count is on its stdout line"
    lines = out.out.splitlines()
    # wave.runs() orders by mtime; runs written in one test share mtimes and
    # the order between them is the filesystem's, not a contract. What the
    # report guarantees is the SET of ORPHAN lines and the summary line last.
    assert len(lines) == 3, lines
    assert set(lines[:2]) == {"oo1 ORPHAN", "oo2 ORPHAN"}, lines
    assert re.fullmatch(r"ORPHANS 2 \(stopped, no final, not closed: resume, "
                        r"recut or close\)", lines[2]), lines
    assert "ws1 WAITING-SLOT" in out.err, out.err
    assert "oo1" not in out.err and "oo2" not in out.err, out.err
    # wave_start.sh's own extraction, applied to this stdout:
    #   sed -n 's/^ORPHANS \([0-9]*\).*/\1/p'
    sed = re.sub(r"^ORPHANS ([0-9]*).*$", r"\1", lines[2], flags=re.M)
    assert sed == "2"


def test_main_runs_as_a_module(tmp_path):
    """``python -m delfin.agent.swarm.run_orphans --root DIR`` prints the
    expected lines -- the operator's replacement call, exercised as the
    module entry point (the PR.md acceptance command)."""
    root = tmp_path / "waves"
    root.mkdir()
    d = root / "mo1"
    d.mkdir()
    (d / "state.json").write_text(json.dumps({"agents": {}, "repo": "."}))
    (d / "tasks.json").write_text("[]")
    (d / "events.jsonl").write_text(json.dumps(
        {"t": NOW - 100, "kind": "ended", "id": "t1", "stop_reason": "error"}) + "\n")
    # The child gets the suite's ONE private-state environment (conftest's
    # child_env: a private HOME, DELFIN_SCRATCH_STATE, no parent credentials)
    # plus this tree on PYTHONPATH -- the raw os.environ would let the child
    # resolve its ~/.delfin sinks against the real home, the shape the suite's
    # child-env guard exists to refuse.
    from conftest import child_env
    proc = subprocess.run(
        [sys.executable, "-m", "delfin.agent.swarm.run_orphans", "--root", str(root)],
        capture_output=True, text=True, timeout=120,
        env={**child_env(tmp_path), "PYTHONPATH": str(Path(__file__).resolve().parents[1])})
    assert proc.returncode == 0, proc.stderr
    assert "mo1 ORPHAN" in proc.stdout.splitlines()
    assert proc.stdout.splitlines()[-1].startswith("ORPHANS 1 ")


def test_main_names_an_unclassifiable_run_and_does_not_count_it(tmp_path, monkeypatch, capsys):
    """A run whose classification RAISES is not an orphan: ``main`` caught
    the error before this fix and printed ``<run> ORPHAN`` for it, refusing
    the wave on a verdict the rule never reached (found by the
    cap-waiting-flow real run, whose liveness probe raised). The report
    names the run on stderr as UNCLASSIFIED, keeps it off the ORPHANS
    count, and still exits 0 -- fail closed, not fail to a false answer.
    The mutant (``orphans.append(run)`` in the except) is killed: it puts
    the run back in the count and the summary line changes."""
    root = _fake_root(tmp_path, monkeypatch, max_live=1)
    # one healthy orphan, so the report has something to say
    _run(root, "ok1", tasks=[
        {"id": "rev", "after": ["ok1/int"], "provider": "p", "model": "m"}],
        agents={}, events=[{"t": NOW - 100, "kind": "ended", "id": "int",
                            "stop_reason": "error"}])
    # one run whose classification RAISES: the wave helpers absorb their own
    # errors (load_state, resume_queue, ended all answer instead of raising),
    # so main's except branch is driven by making classify raise for br1 --
    # the liveness-probe crash the cap-waiting-flow real run suspected.
    _run(root, "br1", tasks=[{"id": "rev", "after": ["br1/int"],
                              "provider": "p", "model": "m"}],
        agents={}, events=[{"t": NOW - 100, "kind": "ended", "id": "int",
                            "stop_reason": "error"}])
    real_classify = run_orphans.classify

    def raising(run):
        if run == "br1":
            raise wave.WaveError("liveness probe failed")
        return real_classify(run)

    monkeypatch.setattr(run_orphans, "classify", raising)

    n = run_orphans.main([])
    out = capsys.readouterr()
    lines = out.out.splitlines()
    # br1 is NOT on stdout: no ORPHAN line, and the summary counts one
    assert "br1 ORPHAN" not in lines, lines
    assert "ok1 ORPHAN" in lines, lines
    assert lines[-1].startswith("ORPHANS 1 "), lines
    # stderr names br1 and why, the way the waiting-slot lines do
    assert "br1 UNCLASSIFIED" in out.err, out.err
    assert n == 0


# -- the real caller: h_runs carries flow ------------------------------------------------

def test_h_runs_carries_the_flow_verdict_per_run(tmp_path, monkeypatch):
    """mcp_server.h_runs adds "flow" per run -- the verdict classify gives.
    Driven through the handler the ``delfin-agent swarm wave runs`` CLI
    calls (cli_swarm.py:815)."""
    _fake_root(tmp_path, monkeypatch)
    _run(tmp_path / "waves", "hr1", tasks=[
        {"id": "t1", "after": [], "provider": "p", "model": "m"}],
        agents={}, events=[{"t": NOW - 100, "kind": "ended", "id": "t1",
                            "stop_reason": "done"}])
    payload = json.loads(mcp_server.h_runs())
    assert "error" not in payload, payload
    rows = {r["run"]: r for r in payload["runs"]}
    assert rows["hr1"]["flow"] == "waiting-slot", rows


# -- the fix round: one malformed run must not sink the report, the --root
# override must not leak across two main() calls, and a crash-truncated tail
# must not discard the event history (review findings 1-3, zz-rev-*). --------

def test_main_survives_a_non_numeric_t_and_names_it_unclassified(tmp_path, monkeypatch, capsys):
    """A run whose ``events.jsonl`` holds a valid JSON line with a non-numeric
    ``t`` (``{"t": [1]}``) made ``float()`` raise TypeError at
    ``run_orphans.py:146`` -- outside ``main``'s old except tuple, so the
    whole report died with a traceback and ``wave_start.sh``'s sed read
    nothing (review finding 1, measured on this tree before the fix). The fix
    answers ``skipped`` at the source, so ``classify`` no longer raises for
    this run and ``h_runs`` degrades per row instead of blanking the table;
    ``main``'s widened ``except Exception`` stays as the second layer for
    anything ``classify`` still raises. RED on the base for the reason the
    file names (the module is new with this wave) and on any tree where the
    ``born`` coercion is still unguarded: the report must survive with the
    healthy run counted and the malformed run off it."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "ok1", tasks=[{"id": "t1", "after": [], "provider": "p",
                              "model": "m"}], agents={},
         events=[{"t": NOW - 100, "kind": "ended", "id": "t1",
                  "stop_reason": "error"}])
    # one malformed run: a valid JSON line whose "t" is not a number
    bad = _run(root, "badt")
    (bad / "events.jsonl").write_text('{"t": [1], "kind": "resume_queued"}\n')

    r = run_orphans.classify("badt")
    assert r["verdict"] == "skipped", r
    assert "malformed" in r["why"], r

    n = run_orphans.main([])
    out = capsys.readouterr()
    lines = out.out.splitlines()
    # the report SURVIVES: ok1 keeps its verdict (waiting-slot, on stderr
    # -- the cap sentence), the summary line is printed, exit 0
    assert "ok1 WAITING-SLOT" in out.err, out.err
    assert lines[-1].startswith("ORPHANS 0 "), lines
    # the malformed run is OFF the count: no verdict was reached, and
    # calling it an orphan would refuse the wave on a false answer
    assert "badt ORPHAN" not in lines, lines
    assert n == 0


def test_main_survives_a_scalar_first_event_line(tmp_path, monkeypatch, capsys):
    """A bare JSON scalar as the first ``events.jsonl`` line (a crash-truncated
    write, e.g. ``5``) raised AttributeError on ``events[0].get`` -- also
    outside ``main``'s old tuple. Same contract as the non-numeric ``t``:
    ``classify`` answers ``skipped`` with the reason, the healthy run is
    still counted, the report survives, exit 0. RED on the base (module new
    with this wave; pre-fix ``main`` raised out of the report)."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "ok1", tasks=[{"id": "t1", "after": [], "provider": "p",
                              "model": "m"}], agents={},
         events=[{"t": NOW - 100, "kind": "ended", "id": "t1",
                  "stop_reason": "error"}])
    bad = _run(root, "scalar1")
    (bad / "events.jsonl").write_text("5\n")

    r = run_orphans.classify("scalar1")
    assert r["verdict"] == "skipped", r
    assert "malformed" in r["why"], r

    n = run_orphans.main([])
    out = capsys.readouterr()
    lines = out.out.splitlines()
    # same contract: ok1 keeps its waiting-slot verdict, the summary
    # line is printed, the scalar-line run is off the count, exit 0
    assert "ok1 WAITING-SLOT" in out.err, out.err
    assert lines[-1].startswith("ORPHANS 0 "), lines
    assert "scalar1 ORPHAN" not in lines, lines
    assert n == 0


def test_h_runs_survives_one_bad_run_and_answers_the_rest(tmp_path, monkeypatch):
    """``mcp_server.h_runs`` calls ``classify`` per run with no per-run
    guard, so one run with a non-numeric ``t`` blanked the WHOLE ``wave
    runs`` table (review finding 1 through the product caller,
    ``mcp_server.py:68``). After the fix the bad run answers ``skipped``
    with the parse error in ``why`` -- or, if ``classify`` still raises, the
    handler's ``_answer`` refusal must name the run. Either way the healthy
    run's row survives."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "hr1", tasks=[{"id": "t1", "after": [], "provider": "p",
                              "model": "m"}], agents={},
         events=[{"t": NOW - 100, "kind": "ended", "id": "t1",
                  "stop_reason": "done"}])
    bad = _run(root, "badt")
    (bad / "events.jsonl").write_text('{"t": "not a number", "kind": "x"}\n')

    payload = json.loads(mcp_server.h_runs())
    assert "error" not in payload, payload
    rows = {r["run"]: r for r in payload["runs"]}
    assert rows["hr1"]["flow"] in ("orphan", "waiting-slot"), rows
    assert rows["badt"]["flow"] == "skipped", rows


def test_two_main_calls_do_not_leak_the_root_override(tmp_path, monkeypatch):
    """Two ``main()`` calls whose installs and restores CROSS leave the first
    call's ``--root`` override installed: the second call's ``own_settings``
    captured the first one's override lambda, so its ``finally`` re-installs
    the override instead of the true settings (review finding 2, measured on
    this tree before the fix with this same interleaving). Sequential calls
    restore fine -- the defect needs B to ENTER while A's override is live
    and FINISH after A restored, which is the thread order below, forced
    with events (deterministic, no sleeps). RED on the base: pre-fix the
    last restore re-installs A's override, so ``wave.settings`` is not the
    true settings after both calls and every later ``classify`` in the
    process reads the wrong waves root."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "r1", tasks=[{"id": "t1", "after": [], "provider": "p",
                             "model": "m"}], agents={})
    real_settings = wave.settings

    # Two roots, one run each, distinct names so the shared classify stub
    # knows which thread is calling (the module-global ``classify`` is ONE
    # attribute -- per-thread patching collapses, so the crossing is forced
    # by run name).
    wavesA = tmp_path / "wavesA"
    wavesB = tmp_path / "wavesB"
    for r in (wavesA, wavesB):
        r.mkdir()
        d = r / ("rA" if r is wavesA else "rB")
        d.mkdir()
        (d / "state.json").write_text(json.dumps({"agents": {}, "repo": "."}))
        (d / "tasks.json").write_text("[]")

    a_installed = threading.Event()   # A's override is live
    b_installed = threading.Event()   # B captured A's override as its own
    a_restored = threading.Event()    # A restored the true settings
    real_classify = run_orphans.classify

    def classify_crossing(run):
        if run == "rA":
            a_installed.set()
            b_installed.wait(5)   # A holds until B has captured
        else:
            b_installed.set()
            a_restored.wait(5)    # B holds until A has restored
        return real_classify(run)

    def thread_a():
        run_orphans.main(["--root", str(wavesA)])

    def thread_b():
        a_installed.wait(5)       # B enters only once A's override is live
        run_orphans.main(["--root", str(wavesB)])

    run_orphans.classify = classify_crossing
    try:
        ta = threading.Thread(target=thread_a)
        tb = threading.Thread(target=thread_b)
        ta.start(); tb.start()
        ta.join(30); tb.join(30)
    finally:
        run_orphans.classify = real_classify
        a_restored.set()          # unblock a failed run

    assert wave.settings is real_settings, (
        "the --root override leaked after both main() calls returned")
    assert wave.settings()["waves_root"] == str(root)


def test_a_truncated_tail_line_does_not_discard_the_event_history(tmp_path, monkeypatch):
    """A crash mid-append leaves a truncated final line in ``events.jsonl``;
    the all-or-nothing parse discarded the WHOLE history, so a run with a
    ``resume_queued`` event was reclassified from ``waiting-slot`` to
    ``orphan`` -- defect 2 (the queued flag lost through a later ``ended``)
    reopening through a crash (review finding 3, measured on this tree
    before the fix). RED on the base for the module-is-new reason. The fix
    parses line-by-line and keeps the good prefix (wave.py's ``_last_result``
    already reads a log line-by-line: wave.py:1755-1762 -- extended, not
    retyped), so the queued resume survives a truncated tail."""
    root = _fake_root(tmp_path, monkeypatch)
    _run(root, "rC", tasks=[], agents={})
    (root / "rC" / "events.jsonl").write_text(
        json.dumps({"t": NOW - 200, "kind": "started", "id": "t1"}) + "\n"
        + json.dumps({"t": NOW - 100, "kind": "resume_queued"}) + "\n"
        + '{"t": 2, "ki')

    r = run_orphans.classify("rC")
    assert r["verdict"] == "waiting-slot", r
    assert "resume" in r["why"], r


# -- a run no member has started yet (the operator heredoc's WAITING-START) -------------

def _unstarted(root, name, born, driven=None, events=()):
    """A run whose reviewer waits on an integrator that never started: an
    orphan by every other rule. ``events`` adds lines after the birth line."""
    d = _run(root, name, tasks=[
        {"id": "rev", "after": [f"{name}/int"], "provider": "p", "model": "m"},
    ], agents={}, events=[{"t": born, "kind": "wave_created"},
                                            *events])
    if driven is not None:
        st = json.loads((d / "state.json").read_text())
        st["driven"] = driven
        (d / "state.json").write_text(json.dumps(st))
    return d


def test_a_fresh_run_no_member_started_is_waiting_start(tmp_path, monkeypatch):
    """Born an hour ago, undriven, nothing started: waiting-start, not orphan
    (RED before: the module had no such rule and answered orphan)."""
    root = _fake_root(tmp_path, monkeypatch)
    _unstarted(root, "fs1", NOW - 3600)
    r = run_orphans.classify("fs1")
    assert r["verdict"] == "waiting-start", r


def test_an_undriven_unstarted_run_counts_after_12_hours(tmp_path, monkeypatch):
    """The same run born 13 h ago is an orphan again: the 12 h window ends."""
    root = _fake_root(tmp_path, monkeypatch)
    _unstarted(root, "fs2", NOW - 13 * 3600)
    assert run_orphans.WAITING_START_S == 12 * 3600
    assert run_orphans.classify("fs2")["verdict"] == "orphan"


def test_a_driven_unstarted_run_waits_whatever_its_age(tmp_path, monkeypatch):
    """A run the tick drives starts when a place frees: waiting-start at
    13 h too; ``driven`` must be exactly True."""
    root = _fake_root(tmp_path, monkeypatch)
    _unstarted(root, "fs3", NOW - 13 * 3600, driven=True)
    _unstarted(root, "fs4", NOW - 13 * 3600, driven="yes")
    assert run_orphans.classify("fs3")["verdict"] == "waiting-start"
    assert run_orphans.classify("fs4")["verdict"] == "orphan"


@pytest.mark.parametrize("kind", ["started", "ended"])
def test_a_run_a_member_started_is_not_waiting_start(tmp_path, monkeypatch, kind):
    """One started or ended member ends the start wait, even when fresh."""
    root = _fake_root(tmp_path, monkeypatch)
    _unstarted(root, "fs5", NOW - 3600, events=[
        {"t": NOW - 3000, "kind": kind, "id": "int", "stop_reason": "error"}])
    assert run_orphans.classify("fs5")["verdict"] == "orphan"


def test_main_names_waiting_start_on_stderr_and_does_not_count_it(tmp_path, monkeypatch, capsys):
    """The jam report's line: ``<run> WAITING-START`` on stderr, off the count."""
    root = _fake_root(tmp_path, monkeypatch)
    _unstarted(root, "fs6", NOW - 3600)
    _unstarted(root, "fs7", NOW - 13 * 3600)
    run_orphans.main([])
    out = capsys.readouterr()
    assert out.out.splitlines() == [
        "fs7 ORPHAN",
        "ORPHANS 1 (stopped, no final, not closed: resume, recut or close)"], out.out
    assert "fs6 WAITING-START\n" in out.err, out.err
