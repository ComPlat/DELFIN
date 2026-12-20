"""A pid is a number the system hands out again — and four places asked.

``where.py`` asked first, about the dashboard note. Then ``lifeline``,
then ``bash_jobs``, each with its own copy of the same eleven lines. Then
the job status tab, which wrote its own and wrote it wrongly:

    stat = f.read().split()
    start_ticks = int(stat[21])          # "field 22"

Field 2 of ``/proc/<pid>/stat`` is the command name, in brackets, and it
may contain spaces. Every other reader in this codebase splits after the
LAST closing bracket for exactly that reason. Measured against a binary
named ``a b``: the whole-line split answered 0 — the boot moment — where
the true value was 26055418, and the tab turned that into an elapsed time
of three days for a process one second old.

So there is one reader now, and this file pins it. The duplication was
not the bug; it was what let the bug live in only one of the copies.
"""

from __future__ import annotations

import os
import pathlib
import re
import shutil
import subprocess
import time

import pytest

from delfin.agent import proc_identity


def _start_time_readers(read):
    """Files that take field 22 out of a stat line, however they spell it.

    Not ``split()[19]``: two of the four readers parsed in two steps and
    a pattern tied to one spelling found only the other two. The field
    index is what they all have in common, so the index is what is looked
    for — inside the passage that has just read a stat line.
    """
    found = []
    for name, text in read():
        for match in re.finditer(r"/proc/.{0,24}stat", text):
            window = text[match.end():match.end() + 400]
            if re.search(r"\[\s*(19|21)\s*\]", window):
                found.append(name)
                break
    return sorted(set(found))


def _start_dates(read):
    """Files that turn a tick count into a date themselves.

    The other half of the same mechanism, and the half no test covered.
    ``_start_time_readers`` above asks who splits the stat line; a file can
    stop splitting it and still keep the conversion — read the ticks through
    ``proc_identity`` and then add ``btime`` itself. That is exactly what
    shipped: at 3b67d1e2d, benchmark.py and stop_all.py each added the boot
    moment to someone else's ticks, and the reading test reported only
    ``['proc_identity.py']``.

    The fingerprint is the pair a conversion cannot avoid: a quoted
    ``btime`` literal (the boot moment) and a tick rate in the same file.
    Both are needed, so CPU accounting — which reads a tick rate and never a
    boot moment — is not a false positive (hpc_guard, session_load,
    process_budget, swarm/guard all read ``SC_CLK_TCK`` and none names
    ``btime``). Only the string ``btime`` counts as a mention: it also
    appears in prose comments (paired_compare, swarm/wave) and in a regex
    that matches ``time.sleep`` (edit_signals), and neither converts.
    """
    found = []
    boot = re.compile(r"""['"]btime\b""")
    rate = re.compile(r"SC_CLK_TCK|CLK_TCK|_TICKS_PER_SECOND")
    for rel, text in read():
        if boot.search(text) and rate.search(text):
            found.append(rel)
    return sorted(found)


def test_there_is_one_reader_of_a_process_start_time():
    root = pathlib.Path(proc_identity.__file__).parent.parent      # delfin/

    def _read():
        for path in sorted(root.rglob("*.py")):
            yield path.name, path.read_text(encoding="utf-8",
                                            errors="replace")

    readers = _start_time_readers(_read)
    assert readers == ["proc_identity.py"], (
        f"more than one place reads a process start time: {readers}")


def test_there_is_one_conversion_of_a_start_tick_into_a_date():
    """The split was one half of the mechanism; the conversion is the other.

    A file that keeps the conversion while delegating the split is still a
    second implementation of the same answer, and the test above cannot see
    it. This one can: it must name proc_identity.py and nothing else.
    """
    root = pathlib.Path(proc_identity.__file__).parent.parent      # delfin/

    def _read():
        for path in sorted(root.rglob("*.py")):
            yield path.relative_to(root.parent).as_posix(), path.read_text(
                encoding="utf-8", errors="replace")

    conversions = _start_dates(_read)
    assert conversions == ["delfin/agent/proc_identity.py"], (
        "more than one place turns a start tick into a date: "
        f"{conversions} -- add btime to proc_identity.start_epoch instead")


def test_the_conversion_guard_catches_a_duplicate_that_shipped():
    """The detector must trip on the real text, not on a pattern I invented.

    At 3b67d1e2d two files each added ``btime`` to ticks read elsewhere and
    the existing reader test passed them. This plants that exact text — the
    lines as they shipped — in a temporary tree and asserts the guard names
    both files. It is red before the extension exists (``_start_dates`` is
    not there) and green after, and it fails if the fingerprint is ever
    loosened back to "reads a stat line".
    """
    tree = {
        "delfin/agent/benchmark.py":
            'ticks = _pi.start_ticks(os.getpid())\n'
            'hz = os.sysconf("SC_CLK_TCK")\n'
            'for line in Path("/proc/stat").read_text().splitlines():\n'
            '    if line.startswith("btime "):\n'
            '        return round(int(line.split()[1]) + ticks / hz, 1)\n',
        "delfin/agent/stop_all.py":
            'for line in Path("/proc/stat").read_text().splitlines():\n'
            '    if line.startswith("btime "):\n'
            '        return float(line.split()[1])\n'
            '...\n'
            'hz = os.sysconf("SC_CLK_TCK")\n',
        # Reads a tick rate for CPU accounting and never a boot moment:
        # this one must NOT be reported.
        "delfin/agent/session_load.py":
            '_TICKS_PER_SECOND = os.sysconf("SC_CLK_TCK")\n'
            'cpu_seconds = ticks / _TICKS_PER_SECOND\n',
        # Mentioned in prose only: must NOT be reported.
        "delfin/agent/paired_compare.py":
            '# /proc/stat\'s btime is whole seconds, so a slack covers it.\n',
    }
    found = _start_dates(lambda: list(tree.items()))
    assert found == ["delfin/agent/benchmark.py", "delfin/agent/stop_all.py"], (
        "the guard must name the two files that convert, and only those: "
        f"{found}")


def test_where_still_answers_through_it():
    from delfin.agent import where
    pid = os.getpid()
    assert where._process_start(pid) == proc_identity.process_start(pid)


def test_the_job_ledger_and_the_lifeline_answer_through_it():
    from delfin.agent import bash_jobs, lifeline
    assert bash_jobs._proc_start_ticks is proc_identity.start_ticks
    assert lifeline._start_ticks is proc_identity.start_ticks


def test_a_missing_process_has_no_start_time(gone_pid):
    assert proc_identity.start_ticks(gone_pid) is None
    assert proc_identity.start_ticks(0) is None
    assert proc_identity.start_ticks("not a pid") is None


def test_a_live_process_is_alive_and_a_gone_one_is_not(gone_pid):
    assert proc_identity.alive(os.getpid(),
                               proc_identity.process_start(os.getpid()))
    assert proc_identity.alive(gone_pid, "1") is False


def test_a_pid_from_another_machine_is_not_answered():
    assert proc_identity.alive(os.getpid(), "", "somewhere-else") is None


def test_a_command_name_with_a_space_does_not_shift_the_field(tmp_path):
    """The case the job status tab got wrong, driven for real."""
    if not os.path.isdir("/proc/self"):
        pytest.skip("no /proc to read")
    sleeper = shutil.which("sleep")
    if not sleeper:
        pytest.skip("no sleep to run")
    spaced = tmp_path / "a b"
    shutil.copy(sleeper, spaced)

    proc = subprocess.Popen([str(spaced), "30"])
    try:
        for _ in range(50):
            if os.path.exists(f"/proc/{proc.pid}/stat"):
                break
            time.sleep(0.02)
        line = open(f"/proc/{proc.pid}/stat", encoding="utf-8").read()
        assert " " in line[line.index("(") + 1:line.rindex(")")], (
            f"this process was supposed to have a space in its name: "
            f"{line[:60]!r}")
        truth = int(line[line.rindex(")") + 1:].split()[19])
        assert proc_identity.start_ticks(proc.pid) == truth
        assert str(truth) != line.split()[21], (
            "the whole-line split was supposed to read a different field "
            "here — without that the case proves nothing")
    finally:
        proc.kill()
        proc.wait(timeout=5)


def test_an_exited_child_is_dead_before_its_parent_reaps_it():
    """A zombie still has a PID/start time, but cannot serve a preview port."""
    import sys
    if not pathlib.Path('/proc/self/stat').exists():
        pytest.skip('Linux process state required')
    proc = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(.1)'])
    try:
        fingerprint = proc_identity.process_start(proc.pid)
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            stat = pathlib.Path(f'/proc/{proc.pid}/stat').read_text()
            if stat[stat.rindex(')') + 1:].split()[0] == 'Z':
                break
            time.sleep(.01)
        else:
            pytest.fail('child never exited')
        # Do not call poll/wait before the assertion: that hides the bug.
        assert proc_identity.alive(proc.pid, fingerprint) is False
    finally:
        proc.wait(timeout=5)


def _benchmark_stamp(tmp_path):
    """The provenance the benchmark writes, through its real entry point.

    ``write_run`` is what the CLI and the nightly runner call; it fills the
    header through ``run_provenance``, which is where the start time is
    published. Asking ``_process_start_time`` directly would only show that
    the function exists.
    """
    from delfin.agent import benchmark as bm

    result = bm.BenchmarkResult(task_id="t", task_class="generalist",
                                model="m")
    path = bm.write_run([result], model="m", runs_dir=tmp_path)
    return bm.read_run_header(path)


def test_the_benchmark_publishes_the_one_readers_answer(tmp_path):
    """The value in a run file is the shared answer, to its published rounding.

    ``process_start`` is written rounded to a tenth of a second so two stamps
    of one run compare equal; the reader answers to the tick. The claim is
    that the benchmark computes nothing of its own here, so its value must be
    exactly the shared one at that rounding — and must not be None, which is
    what a second, failing implementation would leave behind.
    """
    head = _benchmark_stamp(tmp_path)
    shared = proc_identity.start_epoch(os.getpid())
    assert shared is not None, (
        "this host cannot read a process start time; the case below is then "
        "untestable and says so rather than passing")
    assert head["process_start"] == round(shared, 1), (
        f"the run file carries {head['process_start']!r}, the one reader "
        f"answers {shared!r}")


def test_a_gone_pid_has_no_start_date(gone_pid):
    """A pid whose process ended and was reaped: no date, from either name.

    This is the answer the benchmark would publish if it were asked about a
    dead process, and the answer every caller of the shared reader gets. It
    is also what stops a stale record being vouched for.
    """
    assert proc_identity.start_epoch(gone_pid) is None
    assert proc_identity.start_ticks(gone_pid) is None


def test_a_reused_pid_is_not_the_process_the_record_names():
    """The answer a reused pid needs: same number, wrong life, said plainly.

    A pid cannot be made to wrap on demand, so the reuse is stated the way a
    caller meets it — a record holding a fingerprint plus a live pid whose
    fingerprint differs. That is exactly what the system hands out when it
    reissues a number, and ``alive`` must answer False rather than "running":
    the emergency stop signalled five members that had ended days before
    because a plain ``kill(pid, 0)`` said yes to whoever held the number now.

    The control is the same live pid with its own fingerprint, which must
    answer True — without that the case proves only that a function exists.
    """
    me = os.getpid()
    real = proc_identity.process_start(me)
    assert real, "this host cannot fingerprint a process; the case is void"

    # The control: the pid with the fingerprint it really has.
    assert proc_identity.alive(me, real) is True

    # The same pid, as a record written in a previous life would carry it.
    stale = str(int(real) - 1)
    assert stale != real
    assert proc_identity.alive(me, stale) is False, (
        "a pid whose number is in use but whose start differs is a later "
        "process, and must not be reported as the one a record names")
