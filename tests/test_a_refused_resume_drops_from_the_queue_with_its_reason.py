"""The tick's drain drops a refused resume with its own reason.

PACKAGE rrd, drain half. ``delfin/agent/swarm/wave.py`` is a land-gate self-path
(``land._GATE_SELF_PATHS``), so the hunk lives in
``tests/fixtures/rrd-wave-drain.patch`` and a person applies it. This file
proves what that patch does, against a copy of THIS tree's ``delfin/`` with the
patch applied, through the real ``wave.drain_resumes()`` the tick calls.

RED on the base: ``delfin/agent/swarm/resume_refusal.py`` does not exist there,
so the patched drain's import of the vocabulary raises at once; and the drain's
own drop writes no ``reason`` key at all. With the patch unapplied the drain
still drops a refused entry as ``"launched"`` -- that is the defect the patch
fixes, and ``wave.py``'s drain still calls ``_queue_drop(entry, "launched")``
unconditionally until a person applies it.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
PATCH = Path(__file__).resolve().parent / "fixtures" / "rrd-wave-drain.patch"


@pytest.fixture
def patched(tmp_path):
    """A copy of this tree's ``delfin/`` with the drain patch applied."""
    tree = tmp_path / "tree"
    shutil.copytree(ROOT / "delfin", tree / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    # ``patch``, not ``git apply``: inside a git checkout ``git apply`` skips
    # files not tracked in the enclosing repository and exits 0 (measured in
    # the sibling rvc suite) -- a silent no-op.
    r = subprocess.run(["patch", "-p1", "-i", str(PATCH), "--batch",
                        "--forward"], cwd=tree, capture_output=True, text=True)
    if r.returncode != 0:
        pytest.fail(f"the drain patch no longer applies: {r.stdout}{r.stderr}")
    return tree


_PROBE = r'''
import json, sys, time
from pathlib import Path
from delfin.agent.swarm import wave, resume_refusal

case, root = sys.argv[1], Path(sys.argv[2])
waves = root / "waves"
run = "r1"
rd = waves / run
rd.mkdir(parents=True)
now = time.time()
agent = {
    "id": "m1", "branch": "wave/r1/m1", "pid": 0, "resumes": 0,
    "worktree": str(root / "wt"), "log": str(root / "m1.log"),
    "started": now - 10,
    "task": {"id": "m1", "brief": "x", "base": "main",
             "provider": "prov", "model": "m1-model"},
}
if case == "stopped":
    agent["stopped"] = {"at": now, "by": wave.STOPPED_BY_A_PERSON}
(rd / "state.json").write_text(json.dumps({"repo": str(root), "agents": {"m1": agent}}))
(waves / "resume_queue.json").write_text(json.dumps([{
    "run": run, "id": "m1", "note": "", "fresh": False, "after_stop": False,
    "queued_at": now, "why": "waiting for room under the caps"}]))

cfg = dict(wave._DEFAULTS, waves_root=str(waves), min_available_gb=0,
           max_load_per_core=1e9, provider_caps={"prov": 10})
wave.settings = lambda: dict(cfg)
wave.root = lambda: waves

if case == "roster":
    from delfin.agent.swarm import roster
    refusal = ("the endpoint for provider prov does not list model m1-model "
               "any more (/v1/models)")
    roster.held_by_roster = lambda p, m, fetched=None: refusal
    import delfin.agent.daily_quota as dq
    dq.can_start = lambda p, base_url="": (True, "")
if case == "launched":
    wave._launch_resume = lambda *a, **k: {"run": run, "id": "m1",
                                           "resumed": True}

wave.drain_resumes()
events = [json.loads(x) for x in
          (rd / "events.jsonl").read_text().splitlines() if x.strip()]
print(json.dumps({"events": events,
                  "queue": wave.resume_queue(),
                  "refused_reason": resume_refusal.RESUME_REFUSED}))
'''


def _drain(patched, tmp_path, case):
    repo = tmp_path / case
    repo.mkdir()
    probe = repo / "probe.py"
    probe.write_text(_PROBE)
    env = child_env(tmp_path)
    env.update({"PATH": "/usr/bin:/bin", "PYTHONPATH": str(patched)})
    r = subprocess.run([sys.executable, str(probe), case, str(repo)],
                       cwd=repo, capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr[-3000:]
    return json.loads(r.stdout.strip().splitlines()[-1])


def _of_kind(out, kind):
    return [e for e in out["events"] if e.get("kind") == kind]


def test_a_refused_entry_drops_with_its_own_reason(patched, tmp_path):
    """A person's stop held over a queued resume: the drain drops it with the
    REFUSED reason, not the generic word, and writes the refusal event."""
    out = _drain(patched, tmp_path, "stopped")
    assert out["queue"] == [], out["queue"]
    dq = _of_kind(out, "resume_dequeued")
    assert dq, "no resume_dequeued event was written"
    assert dq[-1].get("reason") == out["refused_reason"], dq[-1]
    assert "stopped by a person" in dq[-1].get("why", ""), dq[-1]


def test_a_roster_refusal_is_not_dropped_as_launched(patched, tmp_path):
    """The launch half refuses a model the roster retired; the entry must
    leave as REFUSED (was dropped with ``"launched"`` before the patch)."""
    out = _drain(patched, tmp_path, "roster")
    assert out["queue"] == [], out["queue"]
    dq = _of_kind(out, "resume_dequeued")
    assert dq, "no resume_dequeued event was written"
    assert dq[-1].get("reason") == out["refused_reason"], dq[-1]
    assert "does not list model m1-model" in dq[-1].get("why", ""), dq[-1]
    rf = _of_kind(out, "resume_refused")
    assert rf and rf[-1]["id"] == "m1", rf


def test_a_resume_that_launches_is_still_recorded_as_launched(patched, tmp_path):
    """Control on the other side of the branch: a launch keeps ``launched``
    and writes no refusal event."""
    out = _drain(patched, tmp_path, "launched")
    assert out["queue"] == [], out["queue"]
    dq = _of_kind(out, "resume_dequeued")
    assert dq and dq[-1].get("reason") == "launched", dq
    assert not _of_kind(out, "resume_refused"), out["events"]


def test_the_scratch_copy_and_the_fixture_agree():
    """When a copy of the patch sits at its old scratch path it must match the
    tracked fixture byte for byte; a clean checkout has no scratch copy and
    the fixture alone is the record (the rvc suite's own guard)."""
    assert PATCH.is_file(), PATCH
    old = ROOT / "scratch" / "wave-refused-resume.patch"
    if old.is_file():
        assert old.read_bytes() == PATCH.read_bytes(), (
            f"{old} and {PATCH} have drifted apart")
