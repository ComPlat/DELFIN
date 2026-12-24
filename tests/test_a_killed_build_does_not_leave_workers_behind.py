"""A build killed on the clock must not leave its workers running.

``subprocess.run(timeout=)`` kills the direct child and nothing else.  The
build child is not a leaf: ``smiles_converter`` opens a ProcessPoolExecutor for
batch UFF with up to ``DELFIN_MAX_PROCESS_WORKERS`` (64) workers.  Killing only
the parent reparents those to init, where they hold RAM until somebody notices
-- measured elsewhere in this tree as 128 orphans alive for three to five hours
after one such kill.

The second thing pinned here is the timeout itself.  It was hard-coded at
1800 s and nothing ever set it, and a cut build returns *nothing* rather than a
smaller answer.  Measured over 2000 systems at extreme with max_isomers=0,
1800 s cut 9.6 % of 51-80 atom complexes and 39.6 % of those above 80 atoms --
the band that holds porphyrins, terpyridines and cyclams, which is what this
pipeline exists to build.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time

import pytest

from delfin.dashboard import input_processing


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except (OSError, ProcessLookupError):
        return False
    return True


def test_killing_a_build_takes_its_children_with_it(tmp_path):
    # A parent that spawns a long-lived child and then hangs, standing in for
    # the builder and its UFF pool.
    marker = tmp_path / "child.pid"
    script = (
        "import os, subprocess, sys, time\n"
        f"kid = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(300)'])\n"
        f"open({str(marker)!r}, 'w').write(str(kid.pid))\n"
        "time.sleep(300)\n"
    )
    proc = subprocess.Popen([sys.executable, "-c", script],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            start_new_session=True)
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline and not marker.exists():
        time.sleep(0.05)
    assert marker.exists(), "the stand-in never spawned its child"
    child_pid = int(marker.read_text().strip())
    assert _alive(child_pid)

    input_processing._kill_process_group(proc)

    deadline = time.monotonic() + 10
    while time.monotonic() < deadline and (_alive(child_pid) or proc.poll() is None):
        time.sleep(0.05)
    assert proc.poll() is not None, "the build itself survived"
    assert not _alive(child_pid), (
        f"pid {child_pid} outlived the build it belonged to; that is the "
        "orphan this guards against")


def test_killing_something_already_gone_is_not_an_error():
    proc = subprocess.Popen([sys.executable, "-c", "pass"], start_new_session=True)
    proc.wait()
    input_processing._kill_process_group(proc)      # must not raise


def test_the_build_timeout_is_not_the_one_that_cut_the_porphyrins():
    # 1800 s returned nothing for 39.6 % of complexes above 80 atoms.
    assert input_processing._UI_ISOLATE_TIMEOUT >= 3600


def test_the_timeout_can_still_be_switched_off_entirely():
    # A complete manifold on a heavily substituted macrocycle is a long
    # deterministic construction, not a hang, and has to be allowed to finish.
    assert "DELFIN_UI_ISOLATE_TIMEOUT" in open(
        input_processing.__file__, encoding="utf-8").read()


def test_the_control_key_reaches_the_enforcement_point():
    """MANTA_TIME_BUDGET was parsed, defaulted, documented -- and never read.

    It was removed on the grounds that the builder has no interruption point,
    which was wrong: the build already runs in an isolated subprocess, and that
    subprocess is exactly the interruption point. The key now sets the timeout
    that subprocess is killed on.
    """
    from delfin.common.manta_settings import apply_construction_env

    applied = {}
    apply_construction_env({"MANTA_TIME_BUDGET": "7200"}, applied)
    assert applied["DELFIN_UI_ISOLATE_TIMEOUT"] == "7200"

    # 0 means no limit, and has to survive as 0 rather than becoming a default
    applied = {}
    apply_construction_env({"MANTA_TIME_BUDGET": "0"}, applied)
    assert applied["DELFIN_UI_ISOLATE_TIMEOUT"] == "0"

    # unset leaves the module default alone rather than pinning it
    applied = {}
    apply_construction_env({}, applied)
    assert "DELFIN_UI_ISOLATE_TIMEOUT" not in applied


def test_the_template_ships_the_budget_it_documents():
    # The old head writes the budget; the shipped head (23.12.2026) leaves
    # the line out, and a CONTROL file without it reads the same 3600 s from
    # the defaults (delfin/config.py, CONTROL_TEMPLATE = define.OLD_TEMPLATE).
    from delfin import define
    from delfin.config import _load_template_defaults

    assert "MANTA_TIME_BUDGET=3600" in define.OLD_TEMPLATE
    assert "MANTA_TIME_BUDGET" not in define.TEMPLATE
    assert float(_load_template_defaults()["MANTA_TIME_BUDGET"]) == 3600.0


# --- the budget has to be read when it is used, not when the module loads ---

def test_the_budget_is_read_at_call_time_not_at_import(monkeypatch):
    """A module-level env read freezes the value at first import.

    CONTROL sets DELFIN_UI_ISOLATE_TIMEOUT from MANTA_TIME_BUDGET. If anything
    imports this module first -- and plenty does -- a user who asked for 7200 s
    was killed at the default and nothing said so. The same shape as a
    provenance record written from a second environment lookup: it does not
    raise, it quietly does something else.
    """
    monkeypatch.setenv("DELFIN_UI_ISOLATE_TIMEOUT", "7200")
    assert input_processing._resolve_isolate_timeout() == 7200

    monkeypatch.setenv("DELFIN_UI_ISOLATE_TIMEOUT", "900")
    assert input_processing._resolve_isolate_timeout() == 900


def test_zero_means_no_limit_and_survives_as_zero(monkeypatch):
    # `timeout or default` cannot tell 0 from unset, so an explicit "no limit"
    # used to fall through to the default. A complete manifold on a heavy
    # macrocycle is a long deterministic construction, not a hang.
    monkeypatch.setenv("DELFIN_UI_ISOLATE_TIMEOUT", "0")
    assert input_processing._resolve_isolate_timeout() is None
    assert input_processing._resolve_isolate_timeout(0) is None


def test_nonsense_falls_back_rather_than_crashing_the_build(monkeypatch):
    monkeypatch.setenv("DELFIN_UI_ISOLATE_TIMEOUT", "soon")
    assert input_processing._resolve_isolate_timeout() == input_processing._UI_ISOLATE_TIMEOUT


def test_inline_mode_says_the_budget_cannot_be_enforced(monkeypatch, capsys):
    # DELFIN_UI_INLINE=1 runs the build in-process, which removes the only
    # place a timeout can be applied. Inheriting the variable is enough to do
    # it, so a run that asked for a budget and cannot have one is told.
    monkeypatch.setenv("DELFIN_UI_INLINE", "1")
    monkeypatch.setenv("DELFIN_UI_ISOLATE_TIMEOUT", "7200")
    assert input_processing._isolation_wanted() is False
    assert "cannot be enforced" in capsys.readouterr().err


def test_isolation_is_on_by_default(monkeypatch):
    monkeypatch.delenv("DELFIN_UI_INLINE", raising=False)
    assert input_processing._isolation_wanted() is True


# --- the builder stays inside the allocation it was given --------------------

def test_the_uff_pool_is_bounded_by_pal_not_by_the_machine(monkeypatch):
    """The batch-UFF pool is capped by os.cpu_count() and 64, never by PAL.

    On a 384-core node a run allocated PAL=8 would spawn up to 64 UFF
    processes, eight times its share, and on a shared node that is somebody
    else's job it is taking.
    """
    from delfin.common.manta_settings import apply_construction_env

    monkeypatch.delenv("DELFIN_MAX_PROCESS_WORKERS", raising=False)
    applied = {}
    apply_construction_env({"PAL": "8"}, applied)
    assert applied["DELFIN_MAX_PROCESS_WORKERS"] == "8"


def test_an_explicit_worker_cap_is_left_alone(monkeypatch):
    from delfin.common.manta_settings import apply_construction_env

    monkeypatch.setenv("DELFIN_MAX_PROCESS_WORKERS", "1")
    applied = {}
    apply_construction_env({"PAL": "64"}, applied)
    assert "DELFIN_MAX_PROCESS_WORKERS" not in applied
