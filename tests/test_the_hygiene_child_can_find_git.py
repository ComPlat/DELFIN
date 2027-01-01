"""CI's ``pr_hygiene.py`` is started with an environment that can find ``git``.

``delfin-dev precheck --shard N`` runs CI's pull-request hygiene script after a
verified shard, because CI's ``test`` job runs it beside the shards. The script
shells out to ``git``, and the child was started with ``PR_BODY`` alone -- no
``PATH``. Whether that finds ``git`` was then a property of CPython's confstr
fallback rather than of the environment the caller handed the child: measured
2026-12-08, the pre-fix tree still passes on this host with ``PATH`` removed
from the caller, which means the check could not tell the two apart.

The child now gets ``PATH`` (the caller's, or ``os.defpath``) and
``SYSTEMROOT``; an unstartable interpreter is a NAMED failure rather than an
exception out of the entry point; and the interpreter is the one this run
measures with (``--python``), not always this process's.

RED on the base, for the reason each test states: the child's environment there
is ``PR_BODY`` alone (so no ``PATH`` is handed over), ``_run_pr_hygiene`` takes
no ``exe``, and an empty ``sys.executable`` raises
``PermissionError: [Errno 13] Permission denied: ''`` out of the call.
"""

from __future__ import annotations

import subprocess
import sys

import delfin.dev_precheck as dev_precheck


def _capture(monkeypatch) -> dict:
    """Record the hygiene child's argv and environment, then really run it.

    ``dev_precheck.subprocess`` is the process-wide ``subprocess`` module, so
    the patch also sees every other ``subprocess.run`` in this worker -- a
    thread an earlier test left running, for instance. Only the call that
    starts ``pr_hygiene.py`` is recorded: on CI another thread's call, made
    with the whole (``PATH``-less) environment, overwrote the record and the
    test blamed the hygiene child for it.
    """
    seen: dict = {}
    real = subprocess.run

    def _run(argv, **kwargs):
        if any(str(a).endswith("pr_hygiene.py") for a in argv):
            seen["argv"] = list(argv)
            seen["env"] = dict(kwargs.get("env") or {})
            seen["calls"] = seen.get("calls", 0) + 1
        return real(argv, **kwargs)

    monkeypatch.setattr(dev_precheck.subprocess, "run", _run)
    return seen


def test_the_hygiene_child_is_started_with_a_path(monkeypatch):
    seen = _capture(monkeypatch)
    monkeypatch.delenv("PATH", raising=False)
    failures: list[str] = []
    dev_precheck._run_pr_hygiene("HEAD..HEAD", failures)
    assert seen.get("calls") == 1, seen
    assert seen["env"].get("PATH"), seen["env"]
    assert failures == [], failures


def test_the_caller_s_path_is_kept_and_nothing_else_of_the_environment(
        monkeypatch):
    """Control case on the environment: ``PATH`` is passed through, the rest
    of it is not -- the child's verdict must not depend on the caller's
    tokens, and a fixed ``PATH`` would be a different git for a different
    host."""
    seen = _capture(monkeypatch)
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    monkeypatch.setenv("DELFIN_A_SECRET_FOR_THIS_TEST", "x")
    failures: list[str] = []
    dev_precheck._run_pr_hygiene("HEAD..HEAD", failures)
    assert seen["env"]["PATH"] == "/usr/bin:/bin", seen["env"]
    assert "DELFIN_A_SECRET_FOR_THIS_TEST" not in seen["env"], seen["env"]


def test_an_unstartable_interpreter_is_a_named_failure(monkeypatch):
    """Fail closed: the step fails by name, it does not raise out of the run.

    On the base the child is started with ``sys.executable`` unconditionally,
    so an empty one is ``PermissionError: [Errno 13] Permission denied: ''``
    out of ``_run_pr_hygiene`` -- the exception the measurement in the
    docstring hit.
    """
    monkeypatch.setattr(dev_precheck.subprocess, "run",
                        lambda *a, **k: (_ for _ in ()).throw(
                            AssertionError("a child was started anyway")))
    monkeypatch.setattr(dev_precheck.sys, "executable", "")
    failures: list[str] = []
    dev_precheck._run_pr_hygiene("HEAD..HEAD", failures)
    assert failures == ["pull request hygiene (CI's pr_hygiene.py)"], failures


def test_the_child_runs_the_interpreter_this_run_measures_with(
        monkeypatch, tmp_path):
    """``--python`` decides the whole run, the hygiene child included.

    On the base the child always ran ``sys.executable``, so a precheck started
    with ``--python`` measured the shard on one interpreter and the pull
    request's hygiene on another -- the refusal this module states ("a suite
    result here is not a result for CI") applied to one step and not the next.

    The interpreter here is a symlink to this process's own, so the child is a
    real, startable interpreter that is a DIFFERENT path -- the assertion
    cannot be satisfied by the base's ``sys.executable``.
    """
    elsewhere = tmp_path / "python"
    elsewhere.symlink_to(sys.executable)
    seen = _capture(monkeypatch)
    failures: list[str] = []
    dev_precheck._run_pr_hygiene("HEAD..HEAD", failures, exe=str(elsewhere))
    assert seen["argv"][0] == str(elsewhere), seen["argv"]
    assert seen["argv"][0] != sys.executable, seen["argv"]
    assert failures == [], failures
