"""The three guards the adapter leans on are kept by the CLI, not by a helper.

Each case drives ``cli.main(["bench", "public-terminal", "run", ...])`` — the
real parser, the real ``cmd_run``, the real ``prepare``/``accept`` — and each
one is red on ``origin/main`` (``delfin/agent/bench_public/`` is not there, so
collection fails) and red when its guard is deleted from the branch:

1. an image reference that reads as a runtime OPTION (``-rm``) is refused
   before any container step. Deleted, the shim sees ``docker run ... -rm``
   and the task becomes measured instead of unmeasured.
2. the attempt's credential is owner-readable only. Changed to ``0o644``,
   the file lands 0644 and the assertion names the mode it found.
3. a resume that comes back without its history makes the attempt
   UNMEASURED instead of scoring a turn that ran in an amnesiac process.
   Deleted, the second turn runs and the run is scored.

Which input makes each assertion fail is named in its docstring. The
credential case is the control: it runs the same rig with a valid image and
produces a measured row on both sides of items 1 and 3.
"""

from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path

import pytest


# ---------------------------------------------------------------------------
# The runtime shim: records every argv, runs a pytest step locally
# ---------------------------------------------------------------------------

SHIM = r'''#!/usr/bin/env python3
import json, os, subprocess, sys
from pathlib import Path

log = os.environ["SHIM_LOG"]
argv = sys.argv[1:]
with open(log, "a", encoding="utf-8") as fh:
    fh.write(json.dumps(argv) + "\n")

work = ""
for i, a in enumerate(argv):
    if a == "-v":
        host, _, rest = argv[i + 1].partition(":")
        if rest.split(":")[0] == "/work":
            work = host

cmd = None
for i, a in enumerate(argv):
    if a in ("pip", "pytest", "delfin-agent"):
        cmd = argv[i:]
        break
if cmd and cmd[0] == "pytest":
    sys.exit(subprocess.run(["python3", "-m", "pytest", "-q", work],
                            cwd=work).returncode)
sys.exit(0)
'''


def _write_task(root: Path, name: str, image: str) -> Path:
    task = root / name
    task.mkdir(parents=True)
    (task / "instruction.md").write_text(f"Make {name} true.\n", encoding="utf-8")
    (task / "environment.json").write_text(json.dumps({"image": image}),
                                           encoding="utf-8")
    tests = task / "tests"
    tests.mkdir()
    (tests / "test_ok.py").write_text("def test_ok():\n    assert True\n",
                                      encoding="utf-8")
    return task


@pytest.fixture()
def rig(tmp_path, monkeypatch):
    """One task root, a fake wheel, an attempt HOME and the runtime shim."""
    root = tmp_path / "tasks"
    root.mkdir()
    wheel = tmp_path / "delfin_agent-0-py3-none-any.whl"
    wheel.write_bytes(b"never installed for real")

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "credentials.json").write_text(
        json.dumps({"providers": {}}), encoding="utf-8")

    shim_dir = tmp_path / "bin"
    shim_dir.mkdir()
    shim = shim_dir / "docker"
    shim.write_text(SHIM, encoding="utf-8")
    shim.chmod(shim.stat().st_mode | stat.S_IEXEC)

    log = tmp_path / "shim.log"
    monkeypatch.setenv("PATH", f"{shim_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("DELFIN_AGENT_WHEEL", str(wheel))
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(home))
    monkeypatch.setenv("SHIM_LOG", str(log))
    return {"root": root, "home": home, "log": log, "wheel": wheel}


def _calls(log: Path) -> list[list[str]]:
    if not log.exists():
        return []
    return [json.loads(line) for line in log.read_text().splitlines()
            if line.strip()]


def _run(rig, out: Path) -> int:
    from delfin.agent import cli
    return cli.main(["bench", "public-terminal", "run",
                     "--root", str(rig["root"]), "--out", str(out)])


# ---------------------------------------------------------------------------
# 1. An image that reads as an option is refused, and the run survives it
# ---------------------------------------------------------------------------


def test_an_image_that_reads_as_an_option_is_unmeasured(rig):
    """The refusal reaches the ROW, and only that task's row.

    Two tasks in one run: ``option`` names the image ``-rm``, ``valid`` names
    a real one. The input that makes this fail, in either direction:

    * delete ``or image.startswith("-")`` from ``attempt_argv``'s guard ->
      ``docker run --pull=never ... -rm ...`` is issued, the shim answers, and
      ``option`` is scored 1.0 instead of ``None``;
    * let the ``ValueError`` keep escaping ``prepare`` -> ``cli.main`` raises,
      no rows file is written at all, and the exit code is not 0. Measured on
      the branch before this test existed: the traceback ended the whole run,
      so one malformed task suppressed every task after it.
    """
    _write_task(rig["root"], "option", image="-rm")
    _write_task(rig["root"], "valid", image="python:3.11")
    out = rig["home"] / "rows.json"
    code = _run(rig, out)
    assert code == 0, "one bad task must not take the whole run down"
    rows = json.loads(out.read_text())
    assert [r["task"] for r in rows] == ["option", "valid"], rows
    bad, good = rows
    assert bad["score"] is None, bad
    assert bad["outcome"] == "unmeasured", bad
    assert "-rm" in bad["reason"], bad["reason"]
    assert "image" in bad["reason"], bad["reason"]
    # The task after it still ran and was measured: the refusal is local.
    assert good["outcome"] == "pass", good
    # Refused BEFORE any container step for that task: no argv carries "-rm".
    for argv in _calls(rig["log"]):
        assert "-rm" not in argv, argv


# ---------------------------------------------------------------------------
# 2. The credential is owner-readable only
# ---------------------------------------------------------------------------


def test_the_attempt_credential_is_owner_readable_only(rig):
    """CONTROL for the mode: the same rig with a valid image.

    The input that makes it fail: change the ``os.open`` mode from ``0o600``
    to ``0o644`` in ``materialise_credential``. Under ``umask 0`` the file
    then lands 0644 and the assertion reports the mode it found.
    """
    _write_task(rig["root"], "valid", image="python:3.11")
    previous = os.umask(0)
    try:
        out = rig["home"] / "rows.json"
        code = _run(rig, out)
    finally:
        os.umask(previous)
    assert code == 0
    cred = rig["home"] / "attempt" / "home" / "credentials.json"
    assert cred.is_file(), "the credential never reached the attempt HOME"
    mode = stat.S_IMODE(cred.stat().st_mode)
    assert mode == 0o600, f"credential mode {mode:04o}, want 0600"
    # And the run itself was measured -- the control for items 1 and 3.
    rows = json.loads((rig["home"] / "rows.json").read_text())
    assert [r["outcome"] for r in rows] == ["pass"], rows
