"""The SDK examples run as real programs, through the python entry point.

``examples/sdk/*.py`` are the first thing a person who embeds the SDK
reads, so each one must RUN — not be importable, be run: ``sys.executable
<example>`` with the repository on ``PYTHONPATH``, against the fake
backend, inside a child whose HOME is its own (the conftest's
``child_env`` contract: a suite child must never reach a real
``~/.delfin``).

Red on a tree without the examples because the files are not there; and
red on any tree where an example stops printing its contract, because
every assertion below reads the child's stdout, exit code, or the files it
wrote — an example that prints "done" while doing nothing fails.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

REPO = Path(__file__).resolve().parents[1]
EXAMPLES = REPO / "examples" / "sdk"

# Every example ships these; the names are what the catalog test pins.
SHIPPED = ("one_shot.py", "streaming_with_approvals.py", "resume_and_fork.py")


def _run(example: str, *args: str, env: dict, timeout: int = 180):
    """Run one example as its own program; never through a helper."""
    return subprocess.run(
        [sys.executable, str(EXAMPLES / example), *args],
        capture_output=True, text=True, timeout=timeout, env=env,
        cwd=str(REPO))


@pytest.fixture
def example_env(tmp_path):
    """The isolated child environment with the repository importable."""
    env = dict(child_env(tmp_path))
    repo = str(REPO)
    existing = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = repo + (":" + existing if existing else "")
    return env


@pytest.mark.parametrize("name", SHIPPED)
def test_every_shipped_example_is_there_and_documented(name):
    """The file exists, opens with a runnable shebang line, and says how to
    run it in its own docstring — the part a person reads first."""
    path = EXAMPLES / name
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise AssertionError(
            f"examples/sdk/{name} is missing: the SDK advertises it and "
            "the suite runs it") from None
    # lstrip, as tests/test_t6_build_job.py does: the shebang's meaning is the
    # first line WHEN there is no leading blank, and a blank line at the top
    # of the file is not a change to the program (landcheck._drift inserts one).
    assert text.lstrip().startswith("#!/usr/bin/env python"), \
        "not a runnable program"
    assert "python examples/sdk/" in text, (
        f"{name} does not show its own run command")
    assert 'backend="fake"' in text, (
        f"{name} must run on the fake backend: an example a test cannot "
        "run is an example nobody checks")


def test_one_shot_answers_and_names_its_tools(example_env, tmp_path):
    """run() -> a Result: the example prints the answer, the tools, the ok."""
    ws = tmp_path / "ws"
    ws.mkdir()
    proc = _run("one_shot.py", "--workspace", str(ws), env=example_env)
    assert proc.returncode == 0, proc.stderr[-800:]
    assert "tools called:" in proc.stdout, proc.stdout[-400:]
    assert "read_file" in proc.stdout, (
        "the scripted turn reads README.md; the example lost tool_names: "
        + proc.stdout[-400:])
    assert "ok: True" in proc.stdout, proc.stdout[-400:]


def test_streaming_answers_the_question_it_is_asked(example_env, tmp_path):
    """stream() -> a live permission.asked, answered with an offered key."""
    ws = tmp_path / "ws"
    ws.mkdir()
    proc = _run("streaming_with_approvals.py", "--workspace", str(ws),
                env=example_env)
    assert proc.returncode == 0, proc.stderr[-800:]
    assert "asked 1," in proc.stdout, proc.stdout[-500:]
    assert "answered with an offered key: True" in proc.stdout, \
        proc.stdout[-500:]


def test_resume_and_fork_moves_the_conversation_between_programs(example_env,
                                                                 tmp_path):
    """Save in one program, resume and fork in another: the store is the
    product's own, so the conversation crosses the process boundary."""
    ws = tmp_path / "ws"
    ws.mkdir()
    home = tmp_path / "home"
    first = _run("resume_and_fork.py", "--workspace", str(ws), "--home",
                 str(home), env=example_env)
    assert first.returncode == 0, first.stderr[-800:]
    assert "saved session" in first.stdout, first.stdout[-400:]
    assert "forked to" in first.stdout, first.stdout[-400:]
    # A fork differs from its original: two distinct ids in the output.
    ids = [line.split()[2] for line in first.stdout.splitlines()
           if line.startswith(("saved session", "forked to"))]
    assert len(ids) == 2 and ids[0] != ids[1], first.stdout

    # And the saved session is a record the CLI route can find: the store
    # directory under the example's --home holds it (not this developer's).
    store = home / ".delfin"
    written = [p for p in store.rglob("*") if p.is_file()]
    assert written, (
        "resume_and_fork wrote nothing under its own --home: it saved "
        "somewhere else, which is the real-user leak this must refuse")


def test_the_examples_refuse_a_workspace_that_is_not_there(example_env,
                                                           tmp_path):
    """Fail closed, as a program: a missing workspace is an error exit, not
    a stack trace claiming success. Agent() refuses a workspace that is not
    a directory; the example lets that surface as a non-zero exit."""
    missing = tmp_path / "no" / "such"
    proc = _run("one_shot.py", "--workspace", str(missing), env=example_env)
    assert proc.returncode != 0, (
        "the example exited 0 on a workspace that does not exist")
    assert "no such workspace" in proc.stderr, (
        "the example did not NAME its refusal; a crash is not a refusal: "
        + proc.stderr[-400:])
    assert "Traceback" not in proc.stdout
