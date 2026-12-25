"""A killed benchmark run's scratch home dies with it.

``_PristineWorkspace._enter_scratch_home`` made the run's scratch home
(``bench-home-``) with ``tempfile.mkdtemp``; ``__exit__`` and the
SIGTERM-turned-exception trap take it away, but SIGKILL -- a container
stopped, a harness timeout with teeth -- reaches neither, and the home
stayed in the temp root forever.

The owner mechanism in ``delfin.agent.scratch`` covers exactly this death
class: the directory is stamped with its owner (pid + start + host), and
the next attempt's ``_enter_scratch_home`` sweeps the stamped homes whose
owner is provably gone. These tests kill the owner with ``os._exit`` --
which runs no handler at all, exactly like SIGKILL -- and ask whether a
later run clears the mess. Each test carries its own control in the
first asserts: the home must still be there right after the kill, or the
sweep assert that follows would prove nothing. The children run under a
per-test base as TMPDIR, so the real temp root is never a fixture here.

(The cage's private temp dir is the same death class; its tests are in
``test_a_killed_session_temp_dir_is_swept.py``.)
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


@pytest.fixture()
def base(tmp_path):
    room = tmp_path / "base"
    room.mkdir()
    return room


@pytest.fixture()
def ws_root(base):
    """An empty project root: no fixture workspace exists there, so the
    guard takes its scratch home without snapshotting anything."""
    root = base / "ws"
    root.mkdir()
    return root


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


_BENCH_CHILD = """
import os, sys
from delfin.agent.benchmark_runner import _PristineWorkspace
guard = _PristineWorkspace(root=sys.argv[2])
with guard:
    open(sys.argv[1], "w").write(str(guard._scratch_home))
    os._exit(0)      # killed run: neither __exit__ nor the trap runs
"""

_BENCH_CHILD_CLEAN = """
import os, sys
from delfin.agent.benchmark_runner import _PristineWorkspace
guard = _PristineWorkspace(root=sys.argv[2])
with guard:
    open(sys.argv[1], "w").write(str(guard._scratch_home))
sys.exit(0)          # left the with-block normally: __exit__ ran
"""

_BENCH_CHILD_LEARNING = """
import os, sys
from delfin.agent.benchmark_runner import _PristineWorkspace
guard = _PristineWorkspace(root=sys.argv[2], learning_home=sys.argv[3])
with guard:
    open(sys.argv[1], "w").write(str(guard._scratch_home or ""))
sys.exit(0)
"""


def _killed_home(base, ws_root):
    """One attempt, killed by os._exit: returns its scratch home."""
    proc = _spawn(_BENCH_CHILD, str(base / "home.txt"), str(ws_root),
                  base=base)
    out, err = proc.communicate(timeout=180)
    assert proc.returncode == 0, err
    home = Path((base / "home.txt").read_text(encoding="utf-8"))
    # The control, asserted first: SIGKILL reaches neither __exit__ nor
    # the signal trap, so the home is still here. Without this the sweep
    # asserts below would measure nothing.
    assert home.is_dir(), "the home vanished without a sweep"
    return home


def test_the_scratch_home_knows_who_made_it(base, ws_root):
    """Without the stamp the sweep cannot tell a dead run's home from a
    live one's, and everything else here is impossible. Red on the base:
    mkdtemp leaves no stamp for anybody to read."""
    home = _killed_home(base, ws_root)
    stamp = home / scratch.OWNER_NAME
    assert stamp.is_file(), f"{home} carries no owner stamp"
    record = json.loads(stamp.read_text(encoding="utf-8"))
    assert record["pid"], record
    assert record["proc_start"], "a recycled pid must not pass for the owner"


def test_a_later_run_sweeps_the_dead_runs_home(base, ws_root):
    """The product path: the next attempt's _enter_scratch_home sweeps
    the homes whose owner is gone before making its own. Red on the
    base: nothing sweeps bench-home- there. Its last assert pins the
    half that already worked and must not be lost: a clean end takes the
    run's own home right away, leaving nothing for a later sweep."""
    home = _killed_home(base, ws_root)

    second = _spawn(_BENCH_CHILD_CLEAN, str(base / "home2.txt"),
                    str(ws_root), base=base)
    out, err = second.communicate(timeout=180)
    assert second.returncode == 0, err
    assert not home.is_dir(), (
        "a run started after the kill left the dead run's scratch home "
        "in the temp root for good")
    own = Path((base / "home2.txt").read_text(encoding="utf-8"))
    assert not own.is_dir(), "__exit__ used to remove it; it still must"


def test_the_sweep_takes_the_dead_home_and_ignores_a_kept_one(base, ws_root):
    """The sweep's discrimination, in one room: a normal attempt sweeps
    the temp root before making its own home. It must take the killed
    run's STAMPED home (red on the base -- nothing swept there) and leave
    standing any other bench-home-* directory it did not stamp -- here a
    kept learning home wearing the same prefix. An unstamped match is
    'not ours to judge' (scratch.sweep), and taking one would destroy a
    learning measurement. The last two asserts pin the guard half that
    already worked and must not be lost: a kept home passed to the guard
    is never stamped and never removed by the attempt using it."""
    home = _killed_home(base, ws_root)
    kept = base / "bench-home-learning"   # same prefix, no stamp
    kept.mkdir()

    second = _spawn(_BENCH_CHILD_CLEAN, str(base / "home2.txt"),
                    str(ws_root), base=base)
    out, err = second.communicate(timeout=180)
    assert second.returncode == 0, err
    assert not home.is_dir(), (
        "a sweeping attempt left the dead run's stamped home behind")
    assert kept.is_dir(), (
        "the sweep took an unstamped bench-home-* it never owned")
    assert not (kept / scratch.OWNER_NAME).exists()

    third = _spawn(_BENCH_CHILD_LEARNING, str(base / "home3.txt"),
                   str(ws_root), str(kept), base=base)
    out, err = third.communicate(timeout=180)
    assert third.returncode == 0, err
    assert kept.is_dir(), "the guard removed the learning home it was given"
    assert not (kept / scratch.OWNER_NAME).exists(), (
        "a stamped learning home could be swept when its owner exits")
