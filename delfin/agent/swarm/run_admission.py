"""Host-wide admission for test runs: a slot semaphore and the load light.

Many processes on one host may start a pytest run at the same moment (a
swarm's members each running ``delfin-dev precheck``, the lander's test
duty). Each run walks thousands of files, and enough of them at once fill a
shared filesystem's metadata cache: measured 2026-12-26, a host's home
filesystem stalled for 16 minutes with 70-100 runs in flight. This module is
the one admission step every test-run launch passes through
(:func:`admitted_test_run`):

* **Slots.** ``DELFIN_TEST_SLOTS_DIR`` names a directory shared by every
  process of the host; ``DELFIN_TEST_SLOTS_MAX`` (default 30) is the number
  of slot files in it. A run holds an exclusive ``flock`` on one slot file
  for its duration. The kernel drops the lock when the holder's last
  descriptor closes, so a killed run frees its slot without any cleanup.
  All slots held: the caller waits, rechecking every :data:`SLOT_POLL_S`.
* **Load light.** ``DELFIN_LOAD_LIGHT`` names a file whose first word is
  ``GRUEN``, ``GELB`` or ``ROT``, rewritten by a host monitor every minute.
  GRUEN admits. ROT waits without bound (the filesystem is already stalled;
  one more run makes it worse), logging every recheck. GELB, an unreadable
  word, and a file missing or older than :data:`STALE_AFTER_S` wait at most
  :data:`WAIT_BOUND_S`, then the run proceeds with a loud line: a monitor
  that died must not stop every test run on the host for good.

Unset variables make the step a no-op, so a host without either file runs
exactly as before. Neither step changes which tests a run selects or how
they run; it only decides when the run starts. A run already going is never
paused. Re-entrant: a nested call in the same process, a child of an
admitted process (``DELFIN_TEST_ADMITTED``), and a call from inside a
running test (``PYTEST_CURRENT_TEST``: a test that exercises a launch site)
hold nothing more, so an admitted run can never wait on itself.
"""
from __future__ import annotations

import contextlib
import os
import sys
import threading
import time
from pathlib import Path
from typing import Callable, Iterator, Mapping

ENV_DIR = "DELFIN_TEST_SLOTS_DIR"
ENV_MAX = "DELFIN_TEST_SLOTS_MAX"
ENV_LIGHT = "DELFIN_LOAD_LIGHT"
#: Set while a process holds its admission, so the runs it starts (pytest and
#: the checks inside it) count as part of it and do not queue a second time.
ENV_ADMITTED = "DELFIN_TEST_ADMITTED"
DEFAULT_MAX = 30
#: Seconds between two tries for a slot while all are held.
SLOT_POLL_S = 15.0
#: Seconds between two reads of a light that does not admit.
LIGHT_POLL_S = 180.0
#: A light file not rewritten for this long says nothing about the host.
STALE_AFTER_S = 300.0
#: Longest wait on GELB / stale / missing before the run proceeds anyway.
WAIT_BOUND_S = 7200.0

_depth = 0
_depth_lock = threading.Lock()


def _say(line: str) -> None:
    print(f"test slots: {line}", file=sys.stderr, flush=True)


def slot_count(env: Mapping[str, str]) -> int:
    """``DELFIN_TEST_SLOTS_MAX`` as a positive int, else the default."""
    try:
        n = int(str(env.get(ENV_MAX, "")).strip())
    except ValueError:
        return DEFAULT_MAX
    return n if n > 0 else DEFAULT_MAX


def light_state(path: Path, now: float) -> str:
    """``GRUEN``/``GELB``/``ROT``, or ``MISSING``, ``STALE``, ``UNKNOWN``.

    Staleness is the file's modification time against ``now`` (wall clock),
    which holds whatever format the line's own timestamp has."""
    try:
        age = now - path.stat().st_mtime
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return "MISSING"
    if age > STALE_AFTER_S:
        return "STALE"
    word = (text.split() or [""])[0].upper()
    return word if word in ("GRUEN", "GELB", "ROT") else "UNKNOWN"


def wait_for_light(env: Mapping[str, str], *, clock: Callable[[], float],
                   wall: Callable[[], float], sleep: Callable[[float], None],
                   say: Callable[[str], None] = _say) -> str:
    """Block until the load light admits a run; return the state it ended on.

    ``"NONE"`` when no light is configured."""
    name = str(env.get(ENV_LIGHT, "") or "").strip()
    if not name:
        return "NONE"
    path = Path(name).expanduser()
    started = clock()
    last = ""
    while True:
        state = light_state(path, wall())
        if state == "GRUEN":
            if last:
                say(f"load light GRUEN after {clock() - started:.0f} s; starting")
            return state
        waited = clock() - started
        if state == "ROT":
            say(f"LOAD LIGHT ROT: host storage under stress, test run held "
                f"({waited:.0f} s so far, no upper bound on ROT)")
        elif waited >= WAIT_BOUND_S:
            say(f"LOAD LIGHT {state} for {waited:.0f} s, past the "
                f"{WAIT_BOUND_S:.0f} s bound: STARTING THE TEST RUN ANYWAY")
            return state
        elif state != last:
            say(f"load light {state}: waiting before the test run starts "
                f"(rechecking every {LIGHT_POLL_S:.0f} s)")
        last = state
        sleep(LIGHT_POLL_S)


def _open_slot(path: Path) -> int | None:
    for flags in (os.O_RDWR | os.O_CREAT, os.O_RDONLY):
        try:
            return os.open(path, flags | getattr(os, "O_CLOEXEC", 0), 0o644)
        except OSError:
            continue
    return None


def acquire_slot(env: Mapping[str, str], *, sleep: Callable[[float], None],
                 say: Callable[[str], None] = _say) -> int | None:
    """A descriptor holding one slot's exclusive lock, or ``None`` when no
    slot directory is configured or none of its slot files can be opened
    (a read-only view without the files: the run is not blocked)."""
    name = str(env.get(ENV_DIR, "") or "").strip()
    if not name:
        return None
    try:
        import fcntl
    except ImportError:
        return None
    root = Path(name).expanduser()
    with contextlib.suppress(OSError):
        root.mkdir(parents=True, exist_ok=True)
    n = slot_count(env)
    waiting = False
    while True:
        opened = 0
        for i in range(n):
            fd = _open_slot(root / f"slot-{i:03d}")
            if fd is None:
                continue
            opened += 1
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                os.close(fd)
                continue
            with contextlib.suppress(OSError):
                os.ftruncate(fd, 0)
                os.write(fd, f"{os.getpid()}\n".encode())
            return fd
        if not opened:
            say(f"no slot file usable under {root}; running without a slot")
            return None
        if not waiting:
            say(f"all {n} test slots held; waiting (rechecking every "
                f"{SLOT_POLL_S:.0f} s)")
            waiting = True
        sleep(SLOT_POLL_S)


@contextlib.contextmanager
def admitted_test_run(label: str = "test run", *, env: Mapping[str, str] | None = None,
                  clock: Callable[[], float] = time.monotonic,
                  wall: Callable[[], float] = time.time,
                  sleep: Callable[[float], None] = time.sleep,
                  say: Callable[[str], None] = _say) -> Iterator[float]:
    """Admit one test run: wait for the load light, then hold a slot until
    the block ends. Yields the seconds spent waiting (``clock``).

    Only the HEAVY launch sites call this -- a full precheck (invariant
    suites, collection, a CI shard), the lander's test duty and its
    self-check with the mutation proof. A targeted run of a few files goes
    straight to pytest: it is not what fills a filesystem's cache, and
    queueing it behind full suites would only slow the edit loop.

    A wait never fails a run: no exception leaves this block for a full
    slot or a light, ROT waits without bound, and the only timeout (GELB,
    stale, missing past :data:`WAIT_BOUND_S`) starts the run. A caller
    whose budget is a clock excludes the yielded wait from it, so the host's
    load is never read as the run's own slowness."""
    global _depth
    env = os.environ if env is None else env
    tell = say

    def say(line: str) -> None:
        tell(f"{label}: {line}")
    with _depth_lock:
        nested = (_depth > 0 or bool(env.get(ENV_ADMITTED))
                  or bool(env.get("PYTEST_CURRENT_TEST")))
        _depth += 1
    fd = None
    marked = False
    t0 = clock()
    try:
        if not nested:
            wait_for_light(env, clock=clock, wall=wall, sleep=sleep, say=say)
            fd = acquire_slot(env, sleep=sleep, say=say)
            if env is os.environ:
                os.environ[ENV_ADMITTED] = str(os.getpid())
                marked = True
        yield clock() - t0
    finally:
        if marked:
            os.environ.pop(ENV_ADMITTED, None)
        if fd is not None:
            os.close(fd)
        with _depth_lock:
            _depth -= 1
