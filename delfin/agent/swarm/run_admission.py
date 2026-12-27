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
  GRUEN admits. ROT never lets a run start (the filesystem is already
  stalled; one more run makes it worse): it waits, logging every recheck,
  and after :data:`ROT_WAIT_MAX_S` the run ENDS WITHOUT RUNNING as an
  infra wait (:class:`AdmissionTimeout`). GELB, an unreadable word, and a
  file missing or older than :data:`STALE_AFTER_S` wait at most
  :data:`WAIT_BOUND_S`, then the run proceeds with a loud line: a monitor
  that died must not stop every test run on the host for good.

An infra wait is the host's state, never a test result: the precheck exits
:data:`INFRA_WAIT_EXIT` saying so, the lander's test duty answers
``infra_wait``, and the self-check writes no record but a marker the stage
reads as "not a verdict, run again" (:func:`note_infra_wait`,
:func:`take_infra_wait`), so no rework round and no hold follow from it.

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
#: Longest wait on ROT, and for a free slot, before the run ends unrun.
ROT_WAIT_MAX_S = 6 * 3600.0
SLOT_WAIT_MAX_S = 6 * 3600.0
#: The precheck's exit status for a run the host never admitted (EX_TEMPFAIL).
INFRA_WAIT_EXIT = 75


class AdmissionTimeout(RuntimeError):
    """The host did not admit the run in time: an infra wait, not a result."""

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
    deadline = started + ROT_WAIT_MAX_S
    last = ""
    while True:
        state = light_state(path, wall())
        if state == "GRUEN":
            if last:
                say(f"load light GRUEN after {clock() - started:.0f} s; starting")
            return state
        waited = clock() - started
        if state == "ROT":
            if clock() >= deadline:
                raise AdmissionTimeout(
                    f"load light ROT for {waited:.0f} s: the test run was NOT "
                    f"started (infra wait, not a test result)")
            say(f"LOAD LIGHT ROT: host storage under stress, test run held "
                f"({waited:.0f} s so far; it never starts on ROT)")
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
    """A descriptor on one slot file, created 0600 when missing. The file
    holds no data: it is only an ``flock`` target, and every run that
    contends for it runs as the same user, so no other user needs to read
    it. The read-only fallback opens a slot file that exists in a view the
    run cannot write; ``flock`` takes an exclusive lock on a read-only
    descriptor too."""
    for flags in (os.O_RDWR | os.O_CREAT, os.O_RDONLY):
        try:
            return os.open(path, flags | getattr(os, "O_CLOEXEC", 0), 0o600)
        except OSError:
            continue
    return None


def acquire_slot(env: Mapping[str, str], *, sleep: Callable[[float], None],
                 clock: Callable[[], float] = time.monotonic,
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
    deadline = clock() + SLOT_WAIT_MAX_S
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
        if clock() >= deadline:
            raise AdmissionTimeout(
                f"all {n} test slots held for {SLOT_WAIT_MAX_S:.0f} s: the "
                f"test run was NOT started (infra wait, not a test result)")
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

    A wait never fails a run. GELB, stale or missing past
    :data:`WAIT_BOUND_S` starts the run; ROT past :data:`ROT_WAIT_MAX_S` and
    a full host past :data:`SLOT_WAIT_MAX_S` raise :class:`AdmissionTimeout`
    BEFORE anything runs, which each caller reports as an infra wait. A
    caller whose budget is a clock excludes the yielded wait from it, so the
    host's load is never read as the run's own slowness."""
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
            fd = acquire_slot(env, sleep=sleep, clock=clock, say=say)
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


def _infra_marker(run: str, tid: str) -> Path:
    from . import wave
    return wave.run_dir(run) / f"{tid}.landtest_infra_wait"


def note_infra_wait(run: str, tid: str, result: dict, exc: Exception) -> dict:
    """The self-check's answer to :class:`AdmissionTimeout`: ``result`` with
    ``infra_wait`` set, a marker for the stage, an event in the run's log --
    and deliberately NO record, so nothing reads it as a verdict."""
    result["infra_wait"] = str(exc)
    if run and tid:
        with contextlib.suppress(Exception):
            from . import wave
            _infra_marker(run, tid).write_text(str(exc) + "\n")
            wave.record(run, "land_selfcheck_infra_wait", tid, why=str(exc))
    return result


def take_infra_wait(run: str, tid: str) -> str:
    """The reason a self-check ended unrun on an infra wait, consumed once;
    ``""`` when it did not. The stage asks this for a duty that left no
    record, before counting it as a failed duty."""
    marker = _infra_marker(run, tid)
    try:
        why = marker.read_text().strip()
        marker.unlink()
    except OSError:
        return ""
    return why or "infra wait"
