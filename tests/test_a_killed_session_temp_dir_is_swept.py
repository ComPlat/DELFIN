"""A killed session's private temp dir dies with it.

``_private_tmp_dir`` is the cage's TMPDIR and the parent of the session
scratch dir; main made it with ``tempfile.mkdtemp`` and handed it to
``atexit``. A killed process runs no atexit handler, so every SIGKILLed
kernel or agent left its whole command tree in the temp root for good --
measured at 78 ``delfin-cmd-tmp-*`` directories on the login node on
2026-12-24, 31 of them older than a day. (The benchmark's scratch home
is the same death class; its tests are in
``test_a_killed_bench_run_sweeps_its_scratch_home.py``.)

The fix is not a better handler; it is the owner mechanism in
``delfin.agent.scratch``: the directory carries a stamp naming its owner
(pid + start + host), and the next session's first call sweeps the
stamped ones whose owner is provably gone. These tests kill the owner the
way the real deaths happen -- ``os._exit``, which runs no handler at all,
exactly like SIGKILL -- and then ask whether a later session can clear
the mess. Each test carries the death control in its first asserts: the
directory must still be there right after the kill, or the sweep assert
that follows would prove nothing about the sweep.

The one-place walk for this prefix is in
``test_process_owned_temp_dirs_live_in_one_place.py``.

The children build everything under a per-test base passed as TMPDIR, so
the real temp root is never a fixture here.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent import scratch

REPO = Path(__file__).resolve().parents[1]

CMD_PREFIX = "delfin-cmd-tmp-"


@pytest.fixture()
def base(tmp_path):
    room = tmp_path / "base"
    room.mkdir()
    return room


def _spawn(code: str, *args, base: Path):
    """A child importing this checkout's delfin, its temp root redirected
    into *base* (TMPDIR), its user state into a private HOME (conftest
    child_env: the suite's in-memory redirect stops at the process
    boundary)."""
    env = child_env(base)
    env["TMPDIR"] = str(base)
    prior = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = os.pathsep.join(
        [str(REPO)] + [p for p in prior.split(os.pathsep) if p])
    return subprocess.Popen([sys.executable, "-c", code, *args],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, env=env, cwd=str(base))


_MAKE_TMP_CHILD = """
import os, sys
from delfin.agent import shell_sandbox
d = shell_sandbox._private_tmp_dir()
# A file like the one a command leaves in the session scratch dir: when
# the directory leaks, this leaks with it.
sd = shell_sandbox._session_scratch_dir()
open(os.path.join(sd, "note.txt"), "w").write("left behind")
open(sys.argv[1], "w").write(d)
os._exit(0)          # the death a killed process has: no handler runs
"""

_KEEP_TMP_CHILD = """
import os, sys
from delfin.agent import shell_sandbox
shell_sandbox._private_tmp_dir()
sys.argv  # hold the import; live until the parent says otherwise
open(sys.argv[1], "w").write(shell_sandbox._private_tmp_dir())
import time
time.sleep(float(sys.argv[2]))   # stays alive: the sweep must spare it
"""

_CLEAN_EXIT_CHILD = """
import os, sys
from delfin.agent import shell_sandbox
open(sys.argv[1], "w").write(shell_sandbox._private_tmp_dir())
sys.exit(0)          # a normal end: the handler gets to run
"""


def _killed_tmp(base):
    """One session, killed by os._exit: returns its private temp dir."""
    proc = _spawn(_MAKE_TMP_CHILD, str(base / "leaked.txt"), base=base)
    out, err = proc.communicate(timeout=120)
    assert proc.returncode == 0, err
    leaked = Path((base / "leaked.txt").read_text(encoding="utf-8"))
    # The control, asserted first: os._exit runs no atexit handler, so
    # the dir is still here -- and the session scratch inside it leaked
    # too, or the sweep question would be about an empty box.
    assert leaked.is_dir(), "the dir vanished without a sweep"
    kids = list(leaked.glob("scratch-*"))
    assert kids and (kids[0] / "note.txt").read_text() == "left behind", (
        "the session scratch inside it must leak too")
    return leaked


def test_the_temp_dir_knows_who_made_it(base):
    """Without the stamp the sweep cannot tell a dead session's dir from
    a live one's, and everything else here is impossible. Red without
    the patch: mkdtemp leaves no stamp for anybody to read."""
    leaked = _killed_tmp(base)
    stamp = leaked / scratch.OWNER_NAME
    assert stamp.is_file(), (
        f"{leaked} carries no owner stamp: nothing can ever sweep it")
    record = json.loads(stamp.read_text(encoding="utf-8"))
    assert record["pid"], record
    assert record["proc_start"], "a recycled pid must not pass for the owner"


def test_a_later_session_sweeps_the_dead_dir_and_spares_the_live_one(base):
    """The product path and the never-worse half in one room. The next
    process's FIRST _private_tmp_dir() call (its session start) clears
    what the killed one left -- red without the patch, which is the half
    main lacked -- and a sweep must never take a directory whose owner is
    running: the live second session keeps its own temp dir while the
    dead one's goes. The last assert pins the half that already worked:
    a clean end still removes the dir right away, with nothing left for
    a later sweep to find."""
    leaked = _killed_tmp(base)

    live = _spawn(_KEEP_TMP_CHILD, str(base / "live.txt"), "30", base=base)
    try:
        # Wait until the live session has made and reported its own dir.
        deadline = 60.0
        while not (base / "live.txt").exists() and deadline > 0:
            import time
            time.sleep(0.1)
            deadline -= 0.1
        assert (base / "live.txt").exists(), "the live session never started"
        theirs = Path((base / "live.txt").read_text(encoding="utf-8"))

        third = _spawn(_CLEAN_EXIT_CHILD, str(base / "gone.txt"), base=base)
        out, err = third.communicate(timeout=120)
        assert third.returncode == 0, err
        assert not leaked.is_dir(), (
            "a session started after the kill left the dead one's temp "
            "dir and everything inside it behind")
        assert theirs.is_dir(), (
            "a sweep took a running session's TMPDIR and would break "
            "every command that session runs")
        made = Path((base / "gone.txt").read_text(encoding="utf-8"))
        assert not made.is_dir(), (
            "atexit was the tidy half all along; stamping must not lose it")
    finally:
        live.terminate()
        live.communicate(timeout=30)

