"""A real-run probe of a repository gets the variables its land tests get.

``realrun.probe_python`` asks the land gate's resolvers for a probe's
repository: ``land_routes.test_python`` (the interpreter) and
``land_routes.test_cage`` (``agent.swarm.test_env_by_repo``: the variables
bwrap sets for the command and the paths it binds read-only). The two are one
environment. A probe that ran a project's interpreter without the project's
variables (an SQC wave without ``SQC_TBLITE``) measured an environment none of
that repository's land tests ever sees.

Driven through ``realrun.run`` -- the stage's entry -- with the cage
(``branch_cage.run``) replaced by a recorder of what it is handed; the cage's
own handling of ``setenv``/``read`` has its own suites. Three cases:

1. no mapping: the cage is called exactly as before (``read`` is the code copy
   alone, no ``setenv``), so every existing real run is unchanged;
2. a mapping for the run's repository: every cage call of both sides gets the
   variables, and the absolute path is bound read-only;
3. a mapping and no run, or a run whose state names no repository: the probe
   is not started and nothing runs in the cage.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, land, realrun, wave

TID = "m1"
RUN = "w-rrenv"


def _git(*args, cwd) -> str:
    r = subprocess.run(["git", "-c", "user.name=Test", "-c",
                        "user.email=test@example.invalid", *args],
                       cwd=str(cwd), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


@pytest.fixture
def world(tmp_path, monkeypatch):
    repo = tmp_path / "project"
    repo.mkdir()
    _git("init", "-q", "--template=", "-b", "main", cwd=repo)
    (repo / "README").write_text("a project\n")
    _git("add", "README", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    member = tmp_path / "member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(member), "main", cwd=repo)
    (member / "work.txt").write_text("the member's change\n")
    _git("add", "work.txt", cwd=member)
    _git("commit", "-qm", "work", cwd=member)
    (member / "scratch").mkdir()
    (member / "scratch" / "realrun.json").write_text(json.dumps(
        {"probes": [{"name": "p", "prompt": "say hello"}]}))
    tool = tmp_path / "tools" / "tblite"
    tool.parent.mkdir()
    tool.write_text("#!/bin/sh\necho tool\n")
    tool.chmod(0o755)

    state = {"agents": {TID: {"worktree": str(member),
                              "task": {"model": "m", "provider": "kit", "base": "main"}}},
             "repo": str(repo)}
    calls: list[dict] = []

    def cage(cmd, **kw):
        calls.append({"cmd": [str(c) for c in cmd], "kw": kw})
        if any("delfin.__file__" in str(c) for c in cmd):
            code = kw["base_env"]["PYTHONPATH"]
            return subprocess.CompletedProcess(
                cmd, 0, os.path.join(os.path.realpath(code), "delfin", "__init__.py"), "")
        return subprocess.CompletedProcess(
            cmd, 0, json.dumps({"type": "result", "text": "done", "stop_reason": "end_turn",
                                "input_tokens": 1, "output_tokens": 2}) + "\n", "")

    monkeypatch.setattr(wave, "load_state", lambda name: state)
    monkeypatch.setattr(wave, "settings", lambda: {"realrun_grants": {}})
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    monkeypatch.setattr(land, "_S", {"test_python_by_repo": {}, "test_env_by_repo": {}})
    monkeypatch.setattr(land, "PYCI", sys.executable)
    monkeypatch.setattr(branch_cage, "run", cage)
    return {"repo": repo, "member": member, "tool": tool, "state": state, "calls": calls}


def _map(world, env: dict) -> None:
    land._S["test_env_by_repo"] = {str(world["repo"]): {"prefix": "SQC_", "env": env}}


def test_without_a_mapping_the_probe_is_caged_as_before(world):
    rows = realrun.run(RUN, TID)["rows"]
    assert [r.get("error") or "" for r in rows] == ["", ""], rows
    assert len(world["calls"]) == 4, world["calls"]      # import check + chat, per side
    for c in world["calls"]:
        code = c["kw"]["base_env"]["PYTHONPATH"]
        assert [str(p) for p in c["kw"]["read"]] == [code], c["kw"]["read"]
        assert c["kw"].get("setenv") is None, c["kw"].get("setenv")
        assert c["kw"]["base_env"]["PATH"] == os.environ.get("PATH", "/usr/bin:/bin")


def test_with_a_mapping_for_the_runs_repository_every_probe_gets_the_variables(world):
    _map(world, {"SQC_MODE": "fast", "SQC_TBLITE": str(world["tool"])})
    rows = realrun.run(RUN, TID)["rows"]
    assert [r.get("error") or "" for r in rows] == ["", ""], rows
    tool = os.path.realpath(world["tool"])
    assert len(world["calls"]) == 4, world["calls"]
    for c in world["calls"]:
        assert c["kw"]["setenv"] == {"SQC_MODE": "fast", "SQC_TBLITE": tool}, c["kw"]
        assert tool in c["kw"]["read"], c["kw"]["read"]
        # Set by bwrap for the command alone, never in the environment the
        # cage filters or in the wrappers'.
        for where in ("base_env", "env", "outer_env"):
            assert not any(k.startswith("SQC_") for k in (c["kw"].get(where) or {})), where


def test_a_mapping_and_a_run_with_no_repository_refuses_the_probe(world, monkeypatch):
    _map(world, {"SQC_MODE": "fast"})
    del world["state"]["repo"]
    # ``realrun.run`` reads a state without a repository as the current
    # directory; the test's own repository stands in for it, so the commits
    # resolve on every checkout (a CI clone has no local ``main``) and the
    # refusal measured is the probe's.
    monkeypatch.chdir(world["repo"])
    rows = realrun.run(RUN, TID)["rows"]
    assert len(rows) == 2
    for r in rows:
        assert "the run was not started" in (r.get("error") or ""), r
        assert "names no repository" in r["error"], r
    assert world["calls"] == [], "a probe ran in the cage although it was refused"


def test_a_mapping_and_no_run_refuses_the_probe(world, tmp_path):
    _map(world, {"SQC_MODE": "fast"})
    code = tmp_path / "code"
    code.mkdir()
    out = world["member"] / "scratch"
    row = realrun._one({"name": "p", "prompt": "say hello"}, "base", code, "kit", "m",
                       "", out, worktree=world["member"], repo=world["repo"], ref="")
    assert "the run was not started" in (row.get("error") or ""), row
    assert "no run is named" in row["error"], row
    assert world["calls"] == []
