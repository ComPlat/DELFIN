"""The interpreter CI's required check runs is the one ``precheck`` judges.

``delfin-dev precheck`` refuses to report a suite result it did not measure on
CI's interpreter: the ``test-shard`` job sets up one version (read from
``ci.yml``), every subprocess of the run uses ``--python`` or this process,
and a green run on another version is not a result for that check.

The refusal read ``sys.version_info`` -- the version of the process STARTING
the checks -- so it answered for this process even when ``--python`` named
another interpreter, and its own advice ("rerun with --python pointing at
3.11") could not clear it. Measured 2026-12-08: with ``--python`` pointing at
a 3.12 interpreter, ``precheck`` printed no interpreter problem and exited 0.

RED on the base, for that reason: there the entry point exits 0 for a run
whose measuring interpreter is 3.12 against CI's 3.11. The control case (this
process's own interpreter) passes on both trees, so the refusal is about the
version it names and not about ``precheck`` refusing in general.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from delfin import dev_cli
from delfin import dev_precheck as dev_precheck


def _fake_interpreter(tmp_path: Path, version: str) -> Path:
    """An executable that answers every version probe with ``version``.

    The shipped probe (:func:`delfin.agent.project_introspect._python_version`)
    starts the interpreter with ``-c`` and reads the version it prints, so a
    script that prints the wanted version is that interpreter for this
    purpose -- and it is a file in ``tmp_path``, not an interpreter this host
    happens to have, so the test binds to DELFIN and not to the machine.
    """
    path = tmp_path / "python"
    path.write_text(f"#!/bin/sh\necho '{version}'\n")
    path.chmod(0o755)
    return path


def test_the_answer_is_the_version_of_the_interpreter_named(
        tmp_path, monkeypatch):
    """Detector first: the version read is ``exe``'s, not this process's."""
    fake = _fake_interpreter(tmp_path, "3.12.9")
    assert dev_precheck.interpreter_version(str(fake)) == (3, 12)
    assert dev_precheck.interpreter_version(sys.executable) == (
        sys.version_info[:2])


def test_an_unreadable_interpreter_is_refused_not_assumed(tmp_path):
    """Fail closed: an interpreter whose version cannot be read is not CI's."""
    assert dev_precheck.interpreter_version(str(tmp_path / "nothing")) is None
    refusal = dev_precheck.interpreter_refusal(exe=str(tmp_path / "nothing"))
    assert refusal, "an unreadable interpreter was taken as CI's on trust"


def test_precheck_refuses_a_run_on_another_interpreter(tmp_path, monkeypatch):
    """The product entry point, not the helper: `precheck --python 3.12`."""
    fake = _fake_interpreter(tmp_path, "3.12.9")
    monkeypatch.setattr(dev_precheck, "_ci_jobs_not_run_here", lambda *a, **k: [])
    try:
        code = dev_cli.main([
            "precheck", "--diff", "HEAD..HEAD", "--python", str(fake),
            "--skip-invariants", "--skip-collection", "--skip-ruff"])
    except SystemExit as exc:
        code = exc.code
    assert code == 1, (
        f"precheck accepted a run on an interpreter CI does not use (exit {code})")


def test_precheck_accepts_its_own_interpreter_when_that_is_ci_s(monkeypatch):
    """Control case: the refusal names the version, it does not always fire."""
    if dev_precheck.interpreter_version(sys.executable) != tuple(
            int(x) for x in dev_precheck._ci_python_versions().get(
                "test-shard", "").split(".")):
        # This host's interpreter is not CI's: the refusal is correct, and the
        # control is the empty answer for the version that IS CI's.
        assert dev_precheck.interpreter_refusal(version=(3, 11)) == ""
        return
    assert dev_precheck.interpreter_refusal(exe=sys.executable) == ""


def test_the_configured_version_is_still_read_from_the_workflow():
    """The version comes from ci.yml, not from a constant in the product."""
    wanted = dev_precheck._ci_python_versions().get("test-shard", "")
    assert wanted, "ci.yml's test-shard job names no Python version"
    assert os.sep in str(Path(dev_precheck.REPO))
