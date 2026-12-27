"""Installing the tick: as a scheduler entry, as a systemd user service.

Extracted from ``swarm/guard.py`` (2026-12-14) under the module-size ratchet:
the tick's pass, not its installers, is the guard's subject. The names are
re-exported from ``guard`` so every existing caller
(``mcp_server.h_guard_install`` and the tests that patch ``guard._systemctl``)
keeps working; new code should import them here.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from . import wave

#: The scheduler prompt that says "this entry is the waves' tick, not a model
#: turn" (``scheduler_daemon.SWARM_GUARD_ENTRY_PREFIX`` matches its text).
PROMPT_MARKER = "[swarm-guard]"

UNIT = "delfin-wave-tick.service"


# -- the scheduler entry -------------------------------------------------------------

def install_entry(every_minutes: int = 1) -> dict:
    """Add (or replace) the guard's interval entry in the schedule the
    daemon runs. Idempotent; other entries stay as they are."""
    from delfin.agent.scheduler import Scheduler
    every = int(every_minutes) * 60
    if every < 60:
        raise ValueError("every_minutes must be >= 1")
    sched = Scheduler(path=Path.home() / ".delfin" / "cron.json")
    remove_entry(sched)
    root = wave.root()
    root.mkdir(parents=True, exist_ok=True)
    entry = sched.schedule_interval(every_seconds=every,
                                    prompt=f"{PROMPT_MARKER} tick of every wave, deterministic",
                                    reason="swarm guard, installed by the user",
                                    workspace=str(root))
    return {"id": entry.id, "every_seconds": every}


def remove_entry(sched=None) -> bool:
    from delfin.agent.scheduler import Scheduler
    sched = sched or Scheduler(path=Path.home() / ".delfin" / "cron.json")
    removed = False
    for ent in list(sched.list_entries()):
        if PROMPT_MARKER in ent.prompt:
            sched.delete(ent.id)
            removed = True
    return removed


# -- the systemd user service --------------------------------------------------------

def _unit_dir() -> Path:
    base = os.environ.get("XDG_CONFIG_HOME") or str(Path.home() / ".config")
    return Path(base) / "systemd" / "user"


def _q(text: str) -> str:
    """One systemd word: quoted, with % written as %%."""
    return '"' + str(text).replace("%", "%%").replace('"', '\\"') + '"'


def unit_text(every_s: int = 60, python: str = "") -> str:
    """The user service that runs ``wave tick --every`` from the harness (or
    the installed DELFIN when none is configured)."""
    cfg = wave.settings()
    harness = str(cfg.get("harness") or "")
    env = ["PYTHONUNBUFFERED=1"]
    if harness:
        env.append("PYTHONPATH=" + str(Path(harness).expanduser()))
    argv = [python or sys.executable, "-P", "-W", "ignore", "-m", "delfin.agent.cli",
            "swarm", "wave", "tick", "--every", str(int(every_s))]
    return "\n".join([
        "[Unit]",
        "Description=DELFIN waves: the tick (start, advance, record, guard)",
        "",
        "[Service]",
        "Type=simple",
        "WorkingDirectory=" + str(wave.root()).replace("%", "%%"),
        *("Environment=" + _q(e) for e in env),
        "ExecStart=" + " ".join(_q(a) for a in argv),
        "Restart=on-failure",
        "RestartSec=30",
        "Nice=10",
        "IOSchedulingClass=idle",
        "NoNewPrivileges=yes",
        "",
        "[Install]",
        "WantedBy=default.target",
        "",
    ])


#: Set by the test suite's conftest at import, so a child process a test
#: starts (it loads no conftest) carries the marker too.
UNDER_TEST_ENV = "DELFIN_UNDER_TEST_SUITE"

#: ``systemctl`` verbs that end, start or rewire a unit. Under the test suite
#: they may name only a unit of a test's own (``delfin-test-*``).
_CHANGING_VERBS = frozenset({
    "stop", "kill", "restart", "try-restart", "reload-or-restart",
    "try-reload-or-restart", "start", "enable", "disable", "mask", "isolate",
    "freeze", "thaw", "set-property", "reset-failed", "daemon-reload", "unmask", "link", "revert"})

TEST_UNIT_PREFIX = "delfin-test-"


class LiveUnitUnderTest(RuntimeError):
    """A test reached a ``systemctl`` call that would change a live unit."""


def _refuse_a_live_unit_under_test(args: tuple) -> None:
    """Refuse a state-changing ``systemctl`` call on a unit that is not a
    test's own, while the test suite runs.

    The shipped slice name is the live swarm's: a test that reached
    ``emergency_stop`` with the default settings stopped every running
    member on the host (2026-11-24, five times on 2026-12-27). The error is
    not an ``OSError``/``SubprocessError``, so no caller's fallback swallows
    it and the test fails where the call was made."""
    if not (os.environ.get("PYTEST_CURRENT_TEST") or os.environ.get(UNDER_TEST_ENV)):
        return
    words = [str(a) for a in args if not str(a).startswith("-")]
    if not words or words[0] not in _CHANGING_VERBS:
        return
    live = [u for u in words[1:] if not u.startswith(TEST_UNIT_PREFIX)]
    if live:
        raise LiveUnitUnderTest(
            f"systemctl --user {' '.join(map(str, args))}: refused under the test "
            f"suite -- {', '.join(live)} is not a test's own unit "
            f"({TEST_UNIT_PREFIX}*). Name a test slice in the settings or stub "
            f"guard._systemctl.")


def _systemctl(*args: str) -> subprocess.CompletedProcess:
    _refuse_a_live_unit_under_test(args)
    return subprocess.run(["systemctl", "--user", *args], capture_output=True, text=True, timeout=60)


def install_unit(every_s: int = 60, *, systemctl=None) -> dict:
    """Write the user service, enable and start it (idempotent: a running
    one is restarted on the new text). Raises WaveError where the host has
    no systemd user manager; ``wave tick --every`` runs anywhere.

    ``systemctl`` is the runner to use; it is injected so ``guard``'s
    re-export keeps ``guard._systemctl`` a working test seam after the
    extraction from ``guard.py``."""
    run = systemctl or _systemctl
    if int(every_s) < 10:
        raise ValueError("every_s must be >= 10")
    try:
        probe = run("show-environment")
    except (OSError, subprocess.SubprocessError) as exc:
        probe = None
        why = f"{type(exc).__name__}"
    else:
        why = (probe.stderr or "").strip()[:200]
    if probe is None or probe.returncode != 0:
        raise wave.WaveError(f"no systemd user manager here ({why}); run "
                             "`delfin-agent swarm wave tick --every 60` under any supervisor, "
                             "or `wave guard install` for the scheduler daemon")
    path = _unit_dir() / UNIT
    path.parent.mkdir(parents=True, exist_ok=True)
    text = unit_text(every_s)
    changed = not path.exists() or path.read_text() != text
    path.write_text(text)
    wave.root().mkdir(parents=True, exist_ok=True)
    run("daemon-reload")
    on = run("enable", "--now", UNIT)
    if changed:
        run("restart", UNIT)
    active = run("is-active", UNIT).stdout.strip()
    return {"unit": str(path), "every_s": int(every_s), "active": active,
            "error": (on.stderr or "").strip()[:200] if on.returncode else ""}


def remove_unit(*, systemctl=None) -> bool:
    """Stop, disable and delete the user service. True when one was there.
    ``systemctl`` is injected for the same reason as in
    :func:`install_unit`."""
    run = systemctl or _systemctl
    path = _unit_dir() / UNIT
    if not path.exists():
        return False
    try:
        run("disable", "--now", UNIT)
    except (OSError, subprocess.SubprocessError):
        pass
    path.unlink()
    try:
        run("daemon-reload")
    except (OSError, subprocess.SubprocessError):
        pass
    return True
