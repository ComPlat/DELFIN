"""No test can stop the live swarm slice.

``wave._DEFAULTS["slice"]`` names the slice every running swarm member lives
in, and ``systemctl --user stop`` on it ends all of them at once. On
2026-12-27 the live slice was stopped five times by suite runs: the misuse rig
(``tests/_swarm_misuse.Rig``) built its settings as ``dict(wave._DEFAULTS,
...)`` and drove ``swarm wave emergency-stop`` twice, which reached
``guard.emergency_stop`` -> ``_systemctl("stop", "delfin-swarm.slice")``.
The flag that call writes went to the rig's tmp waves root, so nothing on the
host said a stop had happened.

Two lines hold now, and each is measured here against a ``systemctl`` that
only records its arguments (first on ``PATH``; ``guard_install._systemctl``
runs ``systemctl`` by name):

* the suite names a test slice in ``wave._DEFAULTS`` for every test, so a
  test built from the defaults stops its own slice;
* ``guard_install._systemctl`` refuses a stop, kill or restart of any unit
  that is not a test's own while the suite runs -- in the test process and in
  every child it starts, which loads no conftest.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, guard_install, wave
from tests._swarm_misuse import Rig

LIVE = wave.LIVE_SLICE


@pytest.fixture
def recorded(tmp_path, monkeypatch):
    """A ``systemctl`` first on PATH that writes its argv to a file and exits 0."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "systemctl.argv"
    fake = bin_dir / "systemctl"
    fake.write_text(f'#!/bin/sh\nprintf "%s\\n" "$*" >> "{log}"\nexit 0\n')
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    return log


def _calls(log: Path) -> list[str]:
    return log.read_text().splitlines() if log.exists() else []


def test_the_settings_built_from_the_defaults_name_a_test_slice():
    assert LIVE == "delfin-swarm.slice"
    assert wave._DEFAULTS["slice"].startswith(guard_install.TEST_UNIT_PREFIX)
    assert wave.settings()["slice"] != LIVE


def test_the_misuse_rig_names_a_test_slice():
    with Rig() as _rig:
        name = wave.settings()["slice"]
    assert name.startswith(guard_install.TEST_UNIT_PREFIX), name


def test_an_emergency_stop_from_the_defaults_stops_no_live_slice(
        recorded, tmp_path, monkeypatch):
    """What the misuse rig did, with guard._systemctl left as shipped."""
    cfg = dict(wave._DEFAULTS, waves_root=str(tmp_path / "waves"))
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    guard.emergency_stop("a test")
    calls = _calls(recorded)
    assert not any(LIVE in c for c in calls), calls
    assert calls == [f"--user stop delfin-test-{os.getpid()}.slice"], calls


def test_a_stop_of_a_live_unit_raises_and_runs_nothing(recorded):
    for args in (("stop", LIVE), ("kill", LIVE), ("--quiet", "restart", LIVE),
                 ("stop", "delfin-test-1.slice", LIVE),
                 ("disable", "--now", guard_install.UNIT),
                 # freezing, thawing or re-weighting a unit changes it too
                 # (a manual freeze check once froze another session's scope)
                 ("freeze", LIVE), ("thaw", LIVE),
                 ("set-property", "--runtime", LIVE, "CPUWeight=20"),
                 ("freeze", "tmux-spawn-0000.scope")):
        with pytest.raises(guard_install.LiveUnitUnderTest):
            guard._systemctl(*args)
    assert _calls(recorded) == []


def test_reads_and_a_tests_own_unit_still_pass_through(recorded):
    guard._systemctl("show", LIVE, "-p", "ControlGroup", "--value")
    guard._systemctl("is-active", LIVE)
    guard._systemctl("stop", "delfin-test-1.slice")
    assert _calls(recorded) == [
        f"--user show {LIVE} -p ControlGroup --value",
        f"--user is-active {LIVE}",
        "--user stop delfin-test-1.slice"]


def test_outside_the_suite_the_call_is_not_refused(recorded, monkeypatch):
    """The refusal is the suite's: the product stops its slice as before."""
    monkeypatch.delenv(guard_install.UNDER_TEST_ENV, raising=False)
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    guard_install._systemctl("stop", LIVE)
    assert _calls(recorded) == [f"--user stop {LIVE}"]


def test_a_child_process_of_a_test_is_refused_too(recorded, tmp_path):
    """A child loads no conftest and has no PYTEST_CURRENT_TEST of its own
    once it is removed; the marker the conftest set at import carries over."""
    from conftest import child_env

    env = child_env(tmp_path)
    env["PATH"] = os.environ["PATH"]
    env.pop("PYTEST_CURRENT_TEST", None)
    assert env.get(guard_install.UNDER_TEST_ENV) == "1"
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1])
    probe = ("from delfin.agent.swarm import guard_install as g\n"
             "try:\n"
             f"    g._systemctl('stop', {LIVE!r})\n"
             "except g.LiveUnitUnderTest:\n"
             "    raise SystemExit(7)\n")
    out = subprocess.run([sys.executable, "-c", probe], env=env,
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 7, out.stderr[-500:]
    assert _calls(recorded) == []
