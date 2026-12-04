"""A terminal-task suite runs the agent INSIDE the task's own container.

Red on ``origin/main``: ``delfin/agent/bench_public/`` does not exist there,
so the import below fails at collection. Green on the branch: the whole
package runs through the real entry point ``cli.main(["bench",
"public-terminal", "run", ...])`` with a fake ``docker`` on PATH.

The shim is the instrument: it records every argv the harness builds and
runs the ``pytest`` step LOCALLY against the attempt work dir, so the pass/
fail score in the rows file is produced by the task's own tests, not by the
test asserting it. The wheel-install and agent-run steps are recorded and
answered 0 (a fake wheel cannot really pip-install); what is proven is that
the harness issued them, in order, with the wheel path from
``$DELFIN_AGENT_WHEEL`` and the real ``delfin-agent run --unattended --json``
inside the container argv.

Rule 5 — which inputs make each assertion fail:
* shim never sees the pip step          -> wheel-install assertion fails
* the agent argv lacks the run command  -> run-command assertion fails
* a failing test/ is scored None        -> the score-0 assertion fails
* exit 125 folded into 0.0              -> the unmeasured assertion fails
* --arm plain fell back to the agent    -> the refusal assertion fails
"""

from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path

import pytest

from delfin.agent.bench_public import terminal_task_suite as suite

SHIM = """#!/usr/bin/env python3
import json, os, subprocess, sys
from pathlib import Path

log = os.environ["SHIM_LOG"]
argv = sys.argv[1:]
with open(log, "a", encoding="utf-8") as fh:
    fh.write(json.dumps(argv) + "\\n")

if os.environ.get("SHIM_FAIL") == "1":
    sys.exit(125)

# Map the container work dir back onto the host side of the mount so the
# tests really run against the tree the agent (here: nothing) edited.
work = ""
for a in argv:
    if a.startswith("-v") or True:
        pass
mounts = [argv[i + 1] for i, a in enumerate(argv) if a == "-v"]
for m in mounts:
    host, _, rest = m.partition(":")
    if rest.split(":")[0] == "/work":
        work = host

# The command is everything after the image name: find the pip/delfin-agent/
# pytest token and take its tail.
cmd = None
for i, a in enumerate(argv):
    if a in ("pip", "pytest") or a == "delfin-agent":
        cmd = argv[i:]
        break
    if a == "delfin-agent":
        cmd = argv[i:]
        break
if cmd and cmd[0] == "pytest":
    cmd = ["python3", "-m", "pytest", "-q", work]
    sys.exit(subprocess.run(cmd, cwd=work).returncode)
sys.exit(0)  # recorded install / run steps answer success
"""


def _write_task(root: Path, name: str, *, tests_pass: bool) -> Path:
    task = root / name
    task.mkdir(parents=True)
    (task / "instruction.md").write_text(
        f"Make {name} true.\n", encoding="utf-8")
    (task / "environment.json").write_text(
        json.dumps({"image": "python:3.11"}), encoding="utf-8")
    tests = task / "tests"
    tests.mkdir()
    verdict = "True" if tests_pass else "False"
    (tests / f"test_{name}.py").write_text(
        f"def test_{name}():\n    assert {verdict}\n", encoding="utf-8")
    return task


@pytest.fixture()
def rig(tmp_path, monkeypatch):
    """A two-task root, a fake wheel, an attempt HOME and the docker shim."""
    root = tmp_path / "tasks"
    root.mkdir()
    _write_task(root, "alpha", tests_pass=True)
    _write_task(root, "beta", tests_pass=False)

    wheel = tmp_path / "delfin_agent-0-py3-none-any.whl"
    wheel.write_bytes(b"not a real wheel, never installed for real")

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "credentials.json").write_text(
        json.dumps({"providers": {}}), encoding="utf-8")
    # 0700: the attempt home holds the attempt's credential, and a directory
    # group or others can read is refused by ``_attempt_home`` (a planted or
    # shared attempt home is the defect that check exists for).
    home.chmod(0o700)

    shim_dir = tmp_path / "bin"
    shim_dir.mkdir()
    shim = shim_dir / "docker"
    shim.write_text(SHIM, encoding="utf-8")
    shim.chmod(shim.stat().st_mode | stat.S_IEXEC)

    monkeypatch.setenv("PATH", f"{shim_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("DELFIN_AGENT_WHEEL", str(wheel))
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(home))
    monkeypatch.delenv("SHIM_FAIL", raising=False)
    log = tmp_path / "shim.log"
    monkeypatch.setenv("SHIM_LOG", str(log))
    return {"root": root, "home": home, "log": log, "wheel": wheel}


def _shim_calls(log: Path) -> list[list[str]]:
    if not log.exists():
        return []
    return [json.loads(line) for line in log.read_text().splitlines() if line.strip()]


def test_load_tasks_and_subset_are_deterministic(rig):
    tasks = suite.load_tasks(rig["root"])
    assert [t.id for t in tasks] == ["alpha", "beta"]
    # A directory missing any of the three pieces is not a task.
    (rig["root"] / "half").mkdir()
    assert [t.id for t in suite.load_tasks(rig["root"])] == ["alpha", "beta"]
    assert [t.id for t in suite.select_subset(tasks, 7, 1)] == \
           [t.id for t in suite.select_subset(tasks, 7, 1)]
    assert suite.select_subset(tasks, 7, 0) == []
    assert suite.to_tasks(tasks)[0].task_class == "public_terminal"


def test_run_command_reaches_setup_and_accept_through_the_cli(rig):
    from delfin.agent import cli

    out = rig["home"] / "rows.json"
    code = cli.main(["bench", "public-terminal", "run",
                     "--root", str(rig["root"]), "--out", str(out)])
    assert code == 0, "the run action must exit 0"
    rows = json.loads(out.read_text())
    by = {r["task"]: r for r in rows}
    assert set(by) == {"alpha", "beta"}
    # alpha's tests pass -> 1; beta's tests fail -> 0 (scored, not skipped).
    assert by["alpha"]["score"] == 1.0 and by["alpha"]["outcome"] == "pass"
    assert by["beta"]["score"] == 0.0 and by["beta"]["outcome"] == "fail"

    calls = _shim_calls(rig["log"])
    flat = [" ".join(c) for c in calls]
    assert any("pip install" in f and str(rig["wheel"].name) in f
               for f in flat), f"no wheel install in shim log: {flat}"
    assert any("delfin-agent run --unattended --json" in f for f in flat), \
        f"no agent run in shim log: {flat}"
    assert any("pytest" in f for f in flat), f"no tests run in shim log: {flat}"
    # The credential is mounted into a RUNNING container (-v), never baked
    # into the image: the shim never sees a build step naming it.
    assert not any("build" in f and "credentials" in f for f in flat)


def test_runtime_refusal_is_unmeasured_never_zero(rig, monkeypatch):
    monkeypatch.setenv("SHIM_FAIL", "1")
    out = rig["home"] / "rows2.json"
    from delfin.agent import cli
    cli.main(["bench", "public-terminal", "run",
              "--root", str(rig["root"]), "--out", str(out)])
    rows = json.loads(out.read_text())
    assert all(r["score"] is None and r["outcome"] == "unmeasured"
               for r in rows), \
        "exit 125 (the runtime speaking) must never be folded into 0.0"


def test_plain_arm_refuses_while_its_module_is_absent(rig, capsys):
    from delfin.agent import cli
    code = cli.main(["bench", "public-terminal", "run",
                     "--root", str(rig["root"]), "--arm", "plain"])
    assert code == 2
    err = capsys.readouterr().err
    assert "plain" in err and "Refusing" in err
    # The refusal happened before any container step was issued.
    assert _shim_calls(rig["log"]) == []
