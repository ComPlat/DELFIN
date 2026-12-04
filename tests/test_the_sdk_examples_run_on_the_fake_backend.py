"""The SDK examples run against the fake backend, through the real worker.

Each example under ``examples/sdk/`` is run as a subprocess with
``--fake`` and a private HOME (conftest.child_env), so no model, key or
network is needed. The assertions check the line each example must print:
the scripted answer's text and the state the example reports. This is the
package's PROOF test: on ``origin/main`` the examples do not exist, so
every case is red there for the reason it names (file missing).

The fourth example (``over_the_service.py``) drives the agent service
itself. Its service always starts and its hello handshake always
completes -- asserted in every context. What follows depends on who the
service is answering: a connection from an agent session's own process
may watch, not act (supervisor._from_an_agent, keyed on the
``DELFIN_AGENT_SESSION`` marker a session exports), so under a suite run
from inside an agent session the documented outcome is the refusal the
example prints; in CI and the land gate, where the marker is not in the
environment, the full hosted round-trip must complete. The test asserts
each context's documented line -- neither branch can pass silently.

Run from the repository root:

    pytest -q tests/test_the_sdk_examples_run_on_the_fake_backend.py
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
EXAMPLES = REPO / "examples" / "sdk"

# (example, argv after --fake, expected substrings of stdout)
CASES = [
    ("one_shot.py", [], ["session ", "## Summary", "exit: 0"]),
    ("streaming_with_approvals.py", [],
     ["[permission asked", "The parser now reads the energy"]),
    ("resume_and_fork.py", [],
     ["saved session ", "same id: True", "new id: True"]),
    ("over_the_service.py", [],
     ["hosted session ", "turn ended: the service hosted and answered"]),
]


def _run(example: str, extra: list[str], tmp_path, timeout: float):
    """One example as a person runs it: subprocess, private HOME, cwd the
    repo root. The repo root goes on PYTHONPATH so the example imports
    THIS checkout's delfin, never an installed copy."""
    from conftest import child_env

    path = EXAMPLES / example
    assert path.is_file(), f"{path} does not exist"
    env = child_env(tmp_path)
    env["PYTHONPATH"] = os.pathsep.join(
        [str(REPO), env.get("PYTHONPATH", "")]).rstrip(os.pathsep)
    return subprocess.run(
        [sys.executable, str(path), *extra],
        capture_output=True, text=True, timeout=timeout,
        cwd=str(REPO), env=env)


@pytest.mark.parametrize("example,extra,expected",
                         CASES[:3], ids=[c[0] for c in CASES[:3]])
def test_a_worker_example_streams_its_scripted_turn(example, extra, expected,
                                                    tmp_path):
    proc = _run(example, ["--fake"] + extra, tmp_path, timeout=90)
    assert proc.returncode == 0, (
        f"{example} exited {proc.returncode}:\n{proc.stdout}\n{proc.stderr}")
    for line in expected:
        assert line in proc.stdout, (
            f"{example} did not print {line!r}; stdout was:\n{proc.stdout}")


@pytest.mark.parametrize("example,extra,expected",
                         CASES[3:], ids=[c[0] for c in CASES[3:]])
def test_the_service_example_hosts_a_session_over_the_wire(example, extra,
                                                           expected, tmp_path):
    proc = _run(example, ["--fake"] + extra, tmp_path, timeout=120)
    assert proc.returncode == 0, (
        f"{example} exited {proc.returncode}:\n{proc.stdout}\n{proc.stderr}")
    # The service came up on its own socket and completed the protocol
    # handshake -- true in every context, and it fails if the service
    # never starts. The line carries the service's own verdict on this
    # connection (hello's mayAct), which the rest branches on.
    assert "service up: protocol" in proc.stdout, (
        f"{example} never reached a live service; stdout was:\n{proc.stdout}")
    if "mayAct=False" in proc.stdout:
        # The service answered this connection as a watcher: a process
        # from an agent session's own process tree may watch, not act
        # (supervisor._from_an_agent -- a suite run from inside an agent
        # session is such a process). The documented outcome here is the
        # refusal the example reports.
        assert "watch, not act" in proc.stdout, (
            f"{example} did not report the watching-only refusal; "
            f"stdout was:\n{proc.stdout}")
    else:
        for line in expected:
            assert line in proc.stdout, (
                f"{example} did not print {line!r}; stdout was:\n{proc.stdout}")


def test_the_service_example_leaves_no_temporary_dir_behind(tmp_path):
    """Item 2: over_the_service.py removes its sdk-service-example-* dir.

    RED on the base (origin/land/w115, measured in a control worktree):
    the example creates the directory with mkdtemp and never deletes it,
    so every run leaves one sdk-service-example-* entry behind.
    GREEN with the try/finally cleanup in the example.

    The scan diffs the inherited TMPDIR before and after the run, so
    leftovers from earlier runs are not counted against this one, and
    the example's environment is not modified (a private TMPDIR stops
    the service from starting: RuntimeError exit 1, measured).
    """
    shared_tmp = Path(os.environ.get("TMPDIR", "/tmp"))
    before = {p.name for p in shared_tmp.iterdir()
              if p.name.startswith("sdk-service-example-")}
    proc = _run("over_the_service.py", ["--fake"], tmp_path, timeout=120)
    assert proc.returncode == 0, (
        f"over_the_service.py exited {proc.returncode}:\n"
        f"{proc.stdout}\n{proc.stderr}")
    after = {p.name for p in shared_tmp.iterdir()
             if p.name.startswith("sdk-service-example-")}
    leaked = sorted(after - before)
    assert leaked == [], (
        "the example left its temporary directory behind: "
        + ", ".join(leaked))


def test_the_examples_are_listed_and_documented():
    """docs/SDK.md names every example, so the page cannot drift from the
    folder silently."""
    doc = (REPO / "docs" / "SDK.md").read_text(encoding="utf-8")
    for example, _, _ in CASES:
        assert example in doc, f"docs/SDK.md never mentions {example}"
        assert (EXAMPLES / example).is_file()
