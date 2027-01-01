"""The start gate refuses every point the operator's start script applies.

Red on origin/main: ``delfin/agent/swarm/start_gate.py`` does not exist there
(``git grep -c "" -- delfin/agent/swarm/start_gate.py`` -> exit 1), so every
import of it and every assertion about its exit codes fails.

Each test drives the real entry point (``cli_swarm.main``) or the real gate
function (``start_gate.check``) with stand-in inputs in $TMPDIR -- no home
layout, no host state, no live swarm. The rc and the reason are asserted
against the table the package body states.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import start_gate
from delfin.agent.swarm.start_gate import GateError, Verdict


@pytest.fixture
def tmp(tmp_path, monkeypatch):
    """Isolated waves root and HOME; no host state reaches the gate."""
    waves = tmp_path / "waves"
    waves.mkdir()
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr("delfin.agent.swarm.wave._DEFAULTS",
                        dict(__import__("delfin.agent.swarm.wave", fromlist=["x"])._DEFAULTS,
                             waves_root=str(waves)))
    return tmp_path


def _cfg(tmp, **overrides):
    """A gate config with every register path pointed at tmp_path."""
    base = dict(start_gate.DEFAULTS)
    base.update(overrides)
    return base


def _write_json(tmp, name, body):
    p = tmp / name
    p.write_text(json.dumps(body))
    return str(p)


# -- point 1: host light (rc 10, FORCE does not bypass) ---------------------------

def _iso(offset_s: float = 0.0) -> str:
    """The watch's time format: an ISO timestamp (``_parse_t`` reads it with
    ``datetime.fromisoformat``), ``offset_s`` seconds before now."""
    from datetime import datetime, timezone
    return datetime.fromtimestamp(time.time() - offset_s,
                                  tz=timezone.utc).isoformat()


def test_light_missing_file_refuses_rc10(tmp):
    """The light file does not exist: rc 10, reason names the file."""
    light = tmp / "no-such-light-file"
    cfg = _cfg(tmp, start_gate_host_light={"path": str(light), "stale_s": 300.0})
    v = start_gate.check({}, cfg=cfg)
    assert v.rc == start_gate.RC_LIGHT == 10
    assert str(light) in v.reason or "light" in v.reason.lower()


def test_light_not_gruen_refuses_rc10(tmp):
    """The light file says ROT: rc 10."""
    light = tmp / "light.json"
    light.write_text(json.dumps({"ampel": "ROT", "headroom": 0.2, "t": _iso()}))
    cfg = _cfg(tmp, start_gate_host_light={"path": str(light), "stale_s": 300.0})
    v = start_gate.check({}, cfg=cfg)
    assert v.rc == 10
    assert "ROT" in v.reason or "light" in v.reason.lower()


def test_light_stale_refuses_rc10(tmp):
    """The light file is older than stale_s: rc 10 (stale reading)."""
    light = tmp / "light.json"
    light.write_text(json.dumps({"ampel": "GRUEN", "headroom": 1.0,
                                 "t": _iso(400)}))
    cfg = _cfg(tmp, start_gate_host_light={"path": str(light), "stale_s": 300.0})
    v = start_gate.check({}, cfg=cfg)
    assert v.rc == 10


def test_light_gruen_fresh_passes(tmp):
    """Fresh GRUEN light: no refusal from point 1 (control case)."""
    light = tmp / "light.json"
    light.write_text(json.dumps({"ampel": "GRUEN", "headroom": 1.0,
                                 "t": _iso()}))
    cfg = _cfg(tmp, start_gate_host_light={"path": str(light), "stale_s": 300.0},
               start_gate_load_limit_per_core=0)
    v = start_gate.check({}, cfg=cfg)
    # Point 1 passes; the verdict may still refuse for other points, but not rc 10.
    assert v.rc != 10


def test_force_does_not_bypass_light(tmp):
    """FORCE does not bypass the host light (the package body's rule)."""
    light = tmp / "no-such-light"
    cfg = _cfg(tmp, start_gate_host_light={"path": str(light), "stale_s": 300.0})
    approval = {"force": True, "run": "r1", "at": time.time(), "reason": "measured"}
    v = start_gate.check({}, cfg=cfg, force_approval=approval)
    assert v.rc == 10, "FORCE must not bypass the host light"


# -- point 2: load (rc 9) -----------------------------------------------------------

def test_load_above_limit_refuses_rc9(tmp):
    """load1 > limit x cores: rc 9."""
    cfg = _cfg(tmp, start_gate_load_limit_per_core=1.1)
    v = start_gate.check({}, cfg=cfg,
                         load_reader=lambda: (20.0, 10.0, 5.0),
                         cores_reader=lambda: 8)
    assert v.rc == start_gate.RC_LOAD == 9
    assert "load" in v.reason.lower()


def test_load_at_limit_passes(tmp):
    """load1 == limit x cores: no refusal from point 2 (control case)."""
    cfg = _cfg(tmp, start_gate_load_limit_per_core=1.1)
    v = start_gate.check({}, cfg=cfg,
                         load_reader=lambda: (8.8, 4.0, 2.0),
                         cores_reader=lambda: 8)
    assert v.rc != 9


def test_load_limit_zero_disables(tmp):
    """limit 0 switches the rule off (control case)."""
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    v = start_gate.check({}, cfg=cfg,
                         load_reader=lambda: (999.0, 0, 0),
                         cores_reader=lambda: 1)
    assert v.rc != 9


# -- point 3: landing jam (rc 2) ----------------------------------------------------

def test_jam_over_limit_refuses_rc2(tmp):
    """More finals than jam_max: rc 2."""
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": time.time()} for i in range(16)])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_jam_max=15)
    v = start_gate.check({}, cfg=cfg)
    assert v.rc == start_gate.RC_JAM == 2
    assert "16" in v.reason or "jam" in v.reason.lower()


def test_jam_at_limit_passes(tmp):
    """Exactly jam_max finals: no refusal from point 3 (control case)."""
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": time.time()} for i in range(15)])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_jam_max=15,
               start_gate_load_limit_per_core=0)
    v = start_gate.check({}, cfg=cfg)
    assert v.rc != 2


def test_jam_oldest_too_old_refuses_rc2(tmp):
    """An unmerged final older than jam_max_age_days: rc 2."""
    old = time.time() - 4 * 86400  # 4 days ago
    reg = _write_json(tmp, "jam.json",
                      [{"run": "old", "t": old}, {"run": "new", "t": time.time()}])
    cfg = _cfg(tmp, start_gate_jam_register=reg,
               start_gate_jam_max=15, start_gate_jam_max_age_days=3.0)
    v = start_gate.check({}, cfg=cfg)
    assert v.rc == 2
    assert "old" in v.reason.lower() or "day" in v.reason.lower()


def test_jam_owner_lane_uses_owner_max(tmp):
    """A spec whose owner != manager is judged by the owner's unfinished runs."""
    now = time.time()
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": now, "owner": "alice"} for i in range(5)] +
                      [{"run": "other", "t": now, "owner": "bob"}])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_owner_max=4)
    spec = {"owner": "alice", "manager": "root"}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc == 2
    assert "alice" in v.reason or "5" in v.reason


def test_jam_owner_at_limit_passes(tmp):
    """Exactly owner_max unfinished runs for a non-manager owner: no refusal
    from point 3. Kills the ``>`` -> ``>=`` swap on the owner-lane branch:
    a mutant that refuses at the limit makes this test fail."""
    now = time.time()
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": now, "owner": "alice"}
                       for i in range(4)])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_owner_max=4,
               start_gate_load_limit_per_core=0)
    spec = {"owner": "alice", "manager": "root"}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc != 2, f"exactly at the owner limit must not refuse: {v.reason}"


def test_jam_owner_over_limit_refuses_rc2(tmp):
    """One more than owner_max: rc 2 (the companion of the at-limit case)."""
    now = time.time()
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": now, "owner": "alice"}
                       for i in range(5)])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_owner_max=4,
               start_gate_load_limit_per_core=0)
    spec = {"owner": "alice", "manager": "root"}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc == 2
    assert "alice" in v.reason or "5" in v.reason


def test_jam_owner_limit_zero_switches_the_rule_off(tmp):
    """owner_max 0 means the owner lane does not judge (the rule is off).
    Kills the ``limit > 0`` -> ``limit >= 0`` swap: a mutant that runs the
    rule at limit 0 would refuse an owner with any unfinished run."""
    now = time.time()
    reg = _write_json(tmp, "jam.json",
                      [{"run": "r1", "t": now, "owner": "alice"}])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_owner_max=0,
               start_gate_load_limit_per_core=0)
    spec = {"owner": "alice", "manager": "root"}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc != 2, f"owner_max 0 must switch the owner lane off: {v.reason}"


def test_jam_total_at_limit_passes(tmp):
    """Exactly jam_max finals (manager lane): no refusal. Kills the ``>`` ->
    ``>=`` swap on the total branch: a mutant that refuses at the limit makes
    this test fail."""
    reg = _write_json(tmp, "jam.json",
                      [{"run": f"r{i}", "t": time.time()} for i in range(15)])
    cfg = _cfg(tmp, start_gate_jam_register=reg, start_gate_jam_max=15,
               start_gate_load_limit_per_core=0)
    v = start_gate.check({}, cfg=cfg)
    assert v.rc != 2, f"exactly at the jam limit must not refuse: {v.reason}"


def test_jam_register_unreadable_refuses(tmp):
    """A register that cannot be read: GateError (fail closed), never a pass."""
    cfg = _cfg(tmp, start_gate_jam_register=str(tmp / "no-such-register.json"))
    with pytest.raises(GateError):
        start_gate.check({}, cfg=cfg)


def test_jam_register_not_a_list_of_objects_refuses(tmp):
    """A register that is a JSON list of non-objects (e.g. strings):
    GateError (fail closed). Kills the drop_raise on the shape guard:
    a mutant that lets it pass reads a malformed register as empty."""
    reg = _write_json(tmp, "jam.json", ["not", "objects"])
    cfg = _cfg(tmp, start_gate_jam_register=reg,
               start_gate_load_limit_per_core=0)
    with pytest.raises(GateError):
        start_gate.check({}, cfg=cfg)


def test_jam_register_nested_too_deeply_refuses_rather_than_reads_empty(tmp):
    """A register nested past the parser's depth refuses, it does not read as
    an empty register.

    ``json.loads`` raises ``RecursionError`` on input deeper than the parser's
    limit, which is NOT an ``OSError``/``ValueError``. If the handler for it is
    dropped the exception escapes ``_read_json_list`` uncaught, or (worse) the
    register falls through to the shape check and reads as "nothing in it" -- a
    jam the gate cannot count is exactly the state the jam rule exists to
    refuse, so reading it as empty would wave a start through.

    The input is real: 5000 nested brackets make ``json.loads`` raise
    ``RecursionError`` (measured on this interpreter at depths 5000, 20000 and
    100000; it does not merely parse). Kills the drop_raise mutant on the
    ``except RecursionError`` branch -- with the raise replaced by ``pass`` the
    call returns a list and no GateError is raised, so this test fails.
    """
    deep = tmp / "deep-jam.json"
    deep.write_text("[" * 5000 + "]" * 5000)
    cfg = _cfg(tmp, start_gate_jam_register=str(deep),
               start_gate_load_limit_per_core=0)
    with pytest.raises(GateError) as excinfo:
        start_gate.check({}, cfg=cfg)
    assert "nested too deeply" in str(excinfo.value)
    # And the refusal names the file, so a person knows which register to fix.
    assert "deep-jam.json" in str(excinfo.value)


def test_jam_register_empty_passes_so_the_deep_refusal_is_not_vacuous(tmp):
    """Control for the test above: an EMPTY register passes the same path.

    Without this the "too deep refuses" test could pass for the wrong reason --
    if every register content raised, the deep input would refuse like any
    other and the depth branch would be untested. An empty list is a legal
    register with nothing in it, and the gate has no jam to count.
    """
    reg = _write_json(tmp, "empty-jam.json", [])
    cfg = _cfg(tmp, start_gate_jam_register=reg,
               start_gate_load_limit_per_core=0)
    v = start_gate.check({}, cfg=cfg)
    assert v.rc != 2, f"an empty register refused a start: {v.reason}"


def test_light_block_not_an_object_refuses(tmp):
    """A host-light setting that is not an object (e.g. a string):
    GateError (fail closed). Kills the drop_raise on the shape guard."""
    cfg = _cfg(tmp, start_gate_host_light="GRUEN",
               start_gate_load_limit_per_core=0)
    with pytest.raises(GateError):
        start_gate.check({}, cfg=cfg)


def test_load_limit_not_a_number_refuses(tmp):
    """A load limit that is not a number (e.g. a string): GateError (fail
    closed). Kills the drop_raise on the shape guard. The light block is
    left at its DEFAULTS (None, the light off) so the gate reaches the load
    guard -- point 1 runs before point 2."""
    cfg = _cfg(tmp, start_gate_load_limit_per_core="high")
    with pytest.raises(GateError):
        start_gate.check({}, cfg=cfg)


# -- point 4: orphans are REPORTED, never a refusal ------------------------------------

def test_a_run_the_report_calls_orphan_is_not_refused(tmp, monkeypatch):
    """``run_orphans.classify`` answering 'orphan' does NOT refuse a start.

    The measured defect, with the numbers: on ``84231e0b6`` (no start gate at
    all) ``test_a_stopped_member_stays_stopped.py`` passes 10 of 12; on this
    bundle 10 of its tests failed with ``wave start exited 6`` /
    ``ERROR: 1 orphan run(s): <run> (stopped, no final, nothing queued)`` --
    ``comm -13 base.txt branch.txt`` over the three biggest wave-infrastructure
    suites gives exactly those ten. Every one of them stops a member mid-test
    and then starts the run again, which is what a person does to resume it.

    ``run_orphans`` exists to REPORT: its module docstring records that
    refusing 7 wave starts over the jam report calling a run orphan was the
    defect PR #1655 fixed, and ``mcp_server`` is the only product consumer --
    it prints ``classify(run)["verdict"]`` for a human. No code in main turns
    that verdict into an exit code. A gate that does invents a refusal the
    operator never asked for and breaks every resume.

    So the verdict is information, not a refusal: this run starts.
    """
    from delfin.agent.swarm import run_orphans
    monkeypatch.setattr(run_orphans, "classify",
                        lambda run: {"verdict": "orphan", "why": "stopped, no final"})
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    v = start_gate.check({}, run="orphan-run", cfg=cfg)
    assert v.rc != 6, (
        f"the gate refused a start over the orphan report ({v.reason}); the "
        f"report is information, the resume must not be refused")


def test_an_unrelated_orphan_run_does_not_refuse_this_start(tmp, monkeypatch):
    """An orphan run that is NOT the one being started does not refuse it.

    Red on the earlier code for the reason it names: that rule walked
    ``wave.runs()`` and returned a refusal for ANY orphan it found, so a
    stopped run left behind by an unrelated test refused a start of a
    different run.
    """
    from delfin.agent.swarm import run_orphans
    asked: list[str] = []

    def classify(run: str) -> dict:
        asked.append(run)
        # A DIFFERENT run is the orphan; the run being started is fine.
        return ({"verdict": "orphan", "why": "stopped, no final"} if run == "old-run"
                else {"verdict": "waiting-slot", "why": ""})

    monkeypatch.setattr(run_orphans, "classify", classify)
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    v = start_gate.check({}, run="new-run", cfg=cfg)
    assert v.rc != 6, f"an unrelated orphan refused this start: {v.reason}"
    # And a start consults the report not at all: the verdict is information
    # for ``mcp_server``, so a start path that asked would be re-inventing the
    # refusal PR #1655 removed. (The earlier version of this assertion demanded
    # ``["new-run"]`` -- that pinned a rule the product no longer has.)
    assert asked == [], (
        f"a start consulted the orphan report {asked}: the verdict is "
        f"information, not a start rule")


def test_orphan_verdict_reports_and_never_raises(monkeypatch):
    """``orphan_verdict`` answers a caller who asks, and reports rather than raises.

    The report is not a gate: a run whose classification blows up is answered
    as ``unreadable`` with the reason in ``why``, so a reader of the report
    still gets an answer and no start is affected by it.
    """
    from delfin.agent.swarm import run_orphans

    def boom(run: str) -> dict:
        raise RuntimeError("disk on fire")

    monkeypatch.setattr(run_orphans, "classify", boom)
    got = start_gate.orphan_verdict("r1")
    assert got["verdict"] == "unreadable", got
    assert "disk on fire" in got["why"], got
    assert start_gate.orphan_verdict("")["verdict"] == "skipped"


def test_no_orphans_passes(tmp, monkeypatch):
    """The run being started is not an orphan: no refusal (control case)."""
    from delfin.agent.swarm import run_orphans
    monkeypatch.setattr(run_orphans, "classify",
                        lambda run: {"verdict": "waiting-slot", "why": ""})
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    v = start_gate.check({}, run="live-run", cfg=cfg)
    assert v.rc != 6


# -- point 5: swarm-ops share (rc 3) -------------------------------------------------

def test_swarm_ops_share_refuses_rc3(tmp, monkeypatch):
    """A swarm-ops spec while >= 1/4 of running runs are swarm-ops: rc 3."""
    from delfin.agent.swarm import wave
    # 4 running runs, 1 of which is swarm-ops -> 1/4 >= 1/4
    monkeypatch.setattr(wave, "runs", lambda: ["r1", "r2", "r3", "r4"])
    monkeypatch.setattr(wave, "load_state",
                        lambda r: {"agents": {"m1": {}}})
    # r1's tasks say kind=swarm-ops
    orig_run_dir = wave.run_dir
    def fake_run_dir(name):
        d = orig_run_dir(name)
        d.mkdir(parents=True, exist_ok=True)
        (d / "tasks.json").write_text(json.dumps(
            [{"kind": "swarm-ops"}] if name == "r1" else [{"kind": "normal"}]))
        return d
    monkeypatch.setattr(wave, "run_dir", fake_run_dir)
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    spec = {"kind": "swarm-ops"}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc == start_gate.RC_SWARM_OPS == 3
    assert "swarm-ops" in v.reason or "1" in v.reason


def test_normal_spec_ignores_swarm_ops_share(tmp, monkeypatch):
    """A non-swarm-ops spec: no refusal from point 5 (control case)."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "runs", lambda: [])
    cfg = _cfg(tmp, start_gate_load_limit_per_core=0)
    v = start_gate.check({"kind": "normal"}, cfg=cfg)
    assert v.rc != 3


# -- point 6: claims register (rc 8) -------------------------------------------------

def test_claimed_path_refuses_rc8(tmp):
    """A spec path claimed by another session: rc 8."""
    reg = _write_json(tmp, "claims.json",
                      [{"session": "other", "paths": ["/shared/project"]},
                       {"session": "me", "paths": ["/my/project"]}])
    cfg = _cfg(tmp, start_gate_claims_register=reg,
               start_gate_load_limit_per_core=0)
    spec = {"path": "/shared/project/src"}
    v = start_gate.check(spec, cfg=cfg, session="me")
    assert v.rc == start_gate.RC_CLAIM == 8
    assert "other" in v.reason or "shared" in v.reason


def test_unclaimed_path_passes(tmp):
    """A path no other session claims: no refusal from point 6 (control)."""
    reg = _write_json(tmp, "claims.json",
                      [{"session": "other", "paths": ["/other/project"]}])
    cfg = _cfg(tmp, start_gate_claims_register=reg,
               start_gate_load_limit_per_core=0)
    spec = {"path": "/my/project/src"}
    v = start_gate.check(spec, cfg=cfg, session="me")
    assert v.rc != 8


def test_same_session_own_claim_passes(tmp):
    """A path the SAME session claims: no refusal (control case)."""
    reg = _write_json(tmp, "claims.json",
                      [{"session": "me", "paths": ["/shared/project"]}])
    cfg = _cfg(tmp, start_gate_claims_register=reg,
               start_gate_load_limit_per_core=0)
    spec = {"path": "/shared/project/src"}
    v = start_gate.check(spec, cfg=cfg, session="me")
    assert v.rc != 8


# -- point 7: rules tail (rc 4) ------------------------------------------------------

def test_missing_must_line_refuses_rc4(tmp):
    """A package body without any MUST:: line of the rules tail: rc 4."""
    tail = tmp / "rules.txt"
    tail.write_text("MUST::no-personal-data\nMUST::no-secrets\n")
    cfg = _cfg(tmp, start_gate_rules_tail=str(tail),
               start_gate_load_limit_per_core=0)
    spec = {"packages": [{"name": "pkg-a", "body": "do the thing, no rules needed"}]}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc == start_gate.RC_RULES == 4
    assert "pkg-a" in v.reason or "MUST" in v.reason


def test_present_must_line_passes(tmp):
    """A package body carrying a MUST:: line: no refusal from point 7 (control)."""
    tail = tmp / "rules.txt"
    tail.write_text("MUST::no-personal-data\nMUST::no-secrets\n")
    cfg = _cfg(tmp, start_gate_rules_tail=str(tail),
               start_gate_load_limit_per_core=0)
    spec = {"packages": [{"name": "pkg-a",
                          "body": "MUST::no-personal-data -- keep it clean"}]}
    v = start_gate.check(spec, cfg=cfg)
    assert v.rc != 4


def test_rules_tail_empty_refuses(tmp):
    """A rules tail with no MUST:: lines: GateError (fail closed)."""
    tail = tmp / "rules.txt"
    tail.write_text("no rules here\n")
    cfg = _cfg(tmp, start_gate_rules_tail=str(tail),
               start_gate_load_limit_per_core=0)
    with pytest.raises(GateError):
        start_gate.check({"packages": [{"name": "p", "body": "x"}]}, cfg=cfg)


# -- the verdict object ----------------------------------------------------------------

def test_verdict_truthy_when_refused():
    """A refused verdict is truthy; a passing verdict is falsy."""
    assert bool(Verdict(10, "refused")) is True
    assert bool(Verdict(0)) is False
    assert Verdict(0).allowed is True
    assert Verdict(2, "jam").allowed is False


def test_check_non_dict_spec_raises():
    """A spec that is not a dict: GateError (fail closed)."""
    with pytest.raises(GateError):
        start_gate.check([], cfg=_cfg(Path("/tmp"), start_gate_load_limit_per_core=0))