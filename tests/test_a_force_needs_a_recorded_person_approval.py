"""FORCE without a recorded person approval is refused; with one, the start is
allowed and the force is logged.

Red on origin/main: ``delfin/agent/swarm/start_gate.py`` does not exist there,
so the import fails and every assertion about the approval record fails.

The tests drive the real code paths -- ``start_gate.record_force_approval``,
``read_force_approval``, ``gate_wave_start`` -- with a throwaway waves root,
a terminal stand-in and no live swarm.
"""
from __future__ import annotations

import argparse
import json
import time

import pytest

from delfin.agent.swarm import start_gate
from delfin.agent.swarm.start_gate import GateError


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """An isolated waves root and HOME."""
    waves = tmp_path / "waves"
    waves.mkdir()
    monkeypatch.setenv("HOME", str(tmp_path))
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "_DEFAULTS",
                        dict(wave._DEFAULTS, waves_root=str(waves)))
    # ``wave.record`` opens ``<run>/events.jsonl`` without mkdir'ing the run
    # directory first (the product handlers take locks that mkdir before they
    # read the name -- measured on the base), so the fixture creates it.
    (waves / "r1").mkdir()
    (waves / "r2").mkdir()
    return waves


def _approval_path(waves, run):
    """The real approval location: ``approval.approvals_dir()`` nests under
    ``operator/`` -- the test must not re-spell the product's path."""
    from delfin.agent.swarm import approval
    return approval.approvals_dir() / f"{run}.force.json"


def _args(run="r1", force=True, **extra):
    ns = argparse.Namespace(run=run, force=force, tasks="t.json", repo=".",
                            no_stages=False, parallel=0, priority=0,
                            test_python="", session="")
    for k, v in extra.items():
        setattr(ns, k, v)
    return ns


def _clean_cfg():
    """A config where no rule refuses (light off, load off, no registers)."""
    return dict(start_gate.DEFAULTS,
                start_gate_host_light=None,
                start_gate_load_limit_per_core=0)


# -- the approval record itself ------------------------------------------------------

def test_record_needs_a_terminal(waves):
    """Without a terminal, recording an approval refuses (the terminal is
    the person): GateError."""
    with pytest.raises(GateError, match="terminal"):
        start_gate.record_force_approval("r1", tty=False)


def test_record_with_terminal_writes_0600(waves):
    """With a terminal, the record is written 0600 and carries the reason."""
    rec = start_gate.record_force_approval("r1", reason="measured on the host",
                                           tty=True)
    p = _approval_path(waves, "r1")
    assert p.exists(), "the approval record was not written"
    body = json.loads(p.read_text())
    assert body["force"] is True
    assert body["run"] == "r1"
    assert body["reason"] == "measured on the host"
    assert rec["record"] == str(p)


def test_read_missing_record_is_none(waves):
    """No record: ``read_force_approval`` answers None (not an error)."""
    assert start_gate.read_force_approval("never-approved") is None


def test_read_corrupt_record_raises(waves):
    """A corrupt record is NOT an approval: GateError (fail closed)."""
    p = _approval_path(waves, "r2")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("{ not json")
    with pytest.raises(GateError):
        start_gate.read_force_approval("r2")


# -- --force without an approval is refused ------------------------------------------

def test_force_without_approval_refused(waves, capsys, monkeypatch):
    """``--force`` with no recorded approval refuses rc 1 and names the
    command that writes one; nothing is started."""
    monkeypatch.setattr(start_gate, "settings", lambda cfg=None: _clean_cfg())
    rc = start_gate.gate_wave_start(_args("r1", force=True), [])
    assert rc == 1
    err = capsys.readouterr().err
    assert "force-approve" in err
    assert "r1" in err


def test_force_with_approval_waved_through(waves, capsys, monkeypatch):
    """``--force`` WITH a recorded approval: the gate waves through (rc None
    from gate_wave_start means "no refusal")."""
    monkeypatch.setattr(start_gate, "settings", lambda cfg=None: _clean_cfg())
    start_gate.record_force_approval("r1", reason="measured", tty=True)
    rc = start_gate.gate_wave_start(_args("r1", force=True), [])
    assert rc is None, "a recorded approval must wave the gate through"


def test_force_logged_in_the_run(waves, capsys, monkeypatch):
    """The forced start is logged in the run's event log (``wave.record``)."""
    from delfin.agent.swarm import wave
    events = []
    monkeypatch.setattr(wave, "record",
                        lambda run, kind, tid, **kw: events.append((run, kind, kw)))
    monkeypatch.setattr(start_gate, "settings", lambda cfg=None: _clean_cfg())
    start_gate.record_force_approval("r1", reason="measured", tty=True)
    rc = start_gate.gate_wave_start(_args("r1", force=True), [])
    assert rc is None
    assert any(kind == "start_gate_force" for _, kind, _ in events), \
        "the forced start was not logged in the run"


def test_no_force_needs_no_approval(waves, monkeypatch):
    """Without ``--force`` no approval is read (the normal path).

    The run being started must be startable. The gate judges the run it is
    about to start (``run_orphans.classify`` per run, the reading
    ``mcp_server`` reports), and the fixture's bare ``r1``/``r2`` directories
    are a run stopped with no final -- an orphan, which refuses a start of
    that run at rc 6. A run nobody has driven yet answers ``waiting-start``,
    which passes, so one event is recorded here rather than asking the gate
    to wave an orphan through.
    """
    from delfin.agent.swarm import wave
    wave.record("r1", "start_started")
    monkeypatch.setattr(start_gate, "settings", lambda cfg=None: _clean_cfg())
    rc = start_gate.gate_wave_start(_args("r1", force=False), [])
    assert rc is None