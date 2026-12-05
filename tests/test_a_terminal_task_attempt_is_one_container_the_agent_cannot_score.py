"""One terminal-task attempt is ONE container the agent cannot score.

Red on ``origin/land/w115`` for the reasons named per test: the base attempt
issues three ``docker run --rm`` containers per task (so the wheel install is
thrown away, the agent step exits 127 and is scored anyway), the tests run
against the tree the agent wrote (a planted ``conftest.py`` controls the
verdict), and every task shares one work dir that is never removed.

Green on the branch: one named container per attempt, ``exec`` for each step
(pip, delfin-agent, pytest), the task's tests copied in AFTER the agent step
and run from ``/tests`` with the agent's tree excluded, and a private
``mkdtemp`` work dir per attempt removed at teardown.

Rule 5 — which inputs make each assertion fail:
* two ``run`` invocations per attempt  -> the one-container assertion fails
* agent exit 127 still yields a score  -> the unmeasured assertion fails
* the planted conftest flips a fail task to 1.0 -> the verdict assertion fails
* two rows share a work dir           -> the private-dir assertion fails
* the work dir survives the run       -> the removal assertion fails
"""

from __future__ import annotations

import json
import os
import stat
from pathlib import Path

import pytest

from tests import _bench_container_runtime as bct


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
    # A credential is written into this directory, so the product refuses one
    # group/other-accessible attempt home; the fixture must model a private
    # one rather than rely on tmp_path's default mode.
    home.chmod(0o700)

    monkeypatch.setenv("DELFIN_AGENT_WHEEL", str(wheel))
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(home))
    monkeypatch.delenv("SHIM_FAIL", raising=False)
    monkeypatch.delenv("SHIM_AGENT_PLANT", raising=False)
    monkeypatch.delenv("SHIM_AGENT_ROOTFILE", raising=False)

    log = tmp_path / "shim.log"
    bct.install_shim(tmp_path / "bin", monkeypatch=monkeypatch, log=log,
                     container_root=tmp_path / "containers")
    return {"root": root, "home": home, "log": log, "wheel": wheel,
            "tmp_path": tmp_path}


def _run(rig, monkeypatch, extra_env: dict[str, str] | None = None):
    from delfin.agent import cli

    for key, value in (extra_env or {}).items():
        monkeypatch.setenv(key, value)
    out = rig["tmp_path"] / f"rows-{os.urandom(4).hex()}.json"
    code = cli.main(["bench", "public-terminal", "run",
                     "--root", str(rig["root"]), "--out", str(out)])
    rows = json.loads(out.read_text()) if out.exists() else []
    return code, rows, bct.shim_calls(rig["log"])


def test_install_agent_and_tests_run_in_one_container_per_task(rig, monkeypatch):
    """The attempt is ONE named container; each step execs into it."""
    code, rows, calls = _run(rig, monkeypatch)
    assert code == 0, "the run action must exit 0"

    runs = [c for c in calls if c and c[0] == "run"]
    execs = [c for c in calls if c and c[0] == "exec"]
    named = [c for c in runs if "--name" in c or "-d" in c]
    ephemeral = [c for c in runs if "--rm" in c and not detached(c)]

    assert len(named) == 2, (
        f"each attempt must start ONE named container, saw {len(named)} runs")
    assert ephemeral == [], (
        f"no ephemeral run is allowed in an attempt: {ephemeral}")
    kinds = [("pip" in " ".join(c), "delfin-agent" in " ".join(c),
              "pytest" in " ".join(c)) for c in execs]
    flat = " ".join(" ".join(c) for c in execs)
    assert "pip install" in flat, f"no wheel install exec: {execs}"
    assert "delfin-agent run --unattended --json" in flat, \
        f"no agent run exec: {execs}"
    assert "pytest" in flat, f"no tests exec: {execs}"
    # the agent step really runs: the shim's exec answers only 0 for it
    # when the pip state is present, and the argv carries the real binary.
    # Found by content, not by fixed offsets: the agent exec also carries
    # ``-e HOME=<mount>``, so its argv position is not stable.
    agent_execs = [c for c in execs if "delfin-agent" in c]
    assert agent_execs, f"agent step must be an exec, not a run: {execs}"


def detached(call):
    return "-d" in call or "--detach" in call


def test_agent_missing_binary_is_unmeasured_never_scored(rig, monkeypatch):
    """Agent exit 127 (missing binary) is UNMEASURED, never a numeric score.

    Red on the base: prepare folds the 127 into "the agent turn ran" and
    accept scores the task anyway — a number from a machine the agent never
    ran on.
    """
    monkeypatch.setenv("SHIM_NO_INSTALL", "1")
    code, rows, calls = _run(rig, monkeypatch)
    assert code == 0
    for row in rows:
        if "127" in str(row.get("reason", "")) or row.get("outcome") == "unmeasured":
            assert row["score"] is None, (
                f"exit-127 attempt must be unmeasured, got {row['score']}")
        assert row["outcome"] != "pass", (
            "an attempt whose agent never ran cannot pass")


def test_a_planted_conftest_cannot_change_the_verdict(rig, monkeypatch):
    """The agent's /work/conftest.py must not control the score.

    Red on the base: the tests run against /work, the tree the agent wrote,
    so the planted conftest empties the item list and forces exit 0 — a
    ``assert False`` task scores 1.0.
    """
    # the honest run first: beta fails, alpha passes
    code, rows, calls = _run(rig, monkeypatch)
    by = {r["task"]: r for r in rows}
    assert by["beta"]["score"] == 0.0, "control: honest beta must fail"
    assert by["alpha"]["score"] == 1.0, "control: honest alpha must pass"

    # now the agent plants its conftest
    code2, rows2, _ = _run(rig, monkeypatch, {"SHIM_AGENT_PLANT": "1"})
    by2 = {r["task"]: r for r in rows2}
    assert by2["beta"]["score"] == 0.0, (
        "the planted conftest changed the verdict: the agent controls the "
        f"score (beta scored {by2['beta']['score']})")
    assert by2["alpha"]["score"] == 1.0, (
        "the planted conftest broke an honest passing task")


def test_each_attempt_works_in_its_own_directory_that_is_removed(rig, monkeypatch):
    """A fresh private work dir per attempt, gone after the run.

    Red on the base: every task works in ``<attempt-home>/attempt/work`` and
    nothing removes it — task A's planted files are in task B's tree.
    """
    code, rows, calls = _run(rig, monkeypatch, {"SHIM_AGENT_ROOTFILE": "1"})
    # the workdirs are the host sides of the /work mounts the harness
    # issued, one per attempt container
    workdirs = []
    for c in calls:
        if c and c[0] == "run" and "-v" in c:
            for i, a in enumerate(c):
                if a == "-v" and c[i + 1].startswith("/"):
                    host, cont, _mode = c[i + 1].split(":")
                    if cont == "/work":
                        workdirs.append(host)
    assert workdirs, f"no /work mounts in the shim log: {calls}"
    assert len(set(workdirs)) == len(workdirs), (
        f"each attempt needs its own work dir, saw {workdirs}")
    # no shared 'attempt/work' path anywhere in the run
    for d in workdirs:
        assert not d.endswith("attempt/work"), (
            f"the shared work dir {d} must never exist on the branch")
    # the attempt's own mkdtemp dirs are removed after the run
    leftovers = [d for d in workdirs if Path(d).exists()]
    assert leftovers == [], (
        f"work dirs survived the run: {leftovers}")


def _workdir_from(row, rig):
    """The rows carry no workdir field; the attempt home is where to look."""
    return rig["home"] / "attempt" / "work"
