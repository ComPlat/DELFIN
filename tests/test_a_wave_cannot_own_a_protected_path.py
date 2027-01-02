"""A wave task or package may not own the safety frame, on every route.

``swarm plan --spec`` refuses a package whose owned glob covers a path in
``swarm.spec.PROTECTED_GLOBS`` ("the safety frame is not a deliverable").
The wave route never read that list: a task list or a composed wave whose
``owned`` scope names ``delfin/agent/api_client.py`` started, and only the
member's in-session path protection stood between the brief and the file.

The one rule is ``spec.check_owned_scope``. These tests drive it through
the product entry points: the CLI verbs ``swarm wave compose|start|add``,
the MCP handlers that the ``wave_compose``, ``wave_start``,
``wave_add_tasks`` and ``wave_resume`` tools call one to one, and a resume
of a member whose stored task carries such a scope (a run started before
the check, or a state file edited by hand). Members are a stand-in
process, so no model and no network are needed.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import compose, guard, mcp_server as M, spec, wave

_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
os.chdir(args[args.index("--cwd") + 1])
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s" + str(os.getpid()),
                  "tool_calls": [], "text": "done", "resumed_from": ""}), flush=True)
'''

_API = "delfin/agent/api_client.py"
_M = {"provider": "", "model": ""}


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "README", ".gitignore"], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo, "tmp": tmp_path}


def _task(tid, **kw):
    t = {"id": tid, "brief": "work", "provider": "", "model": "", "base": "main"}
    t.update(kw)
    return t


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _err(out: str) -> str:
    doc = json.loads(out)
    return str(doc.get("error") or "") if isinstance(doc, dict) else ""


def _plan_message(glob: str, who: str) -> str:
    """What ``swarm plan --spec`` says for the same glob (validate_spec)."""
    with pytest.raises(spec.SpecError) as exc:
        spec.validate_spec({"goal": "g", "packages": [{"name": "p1", "owned": [glob]}]})
    return str(exc.value).replace("package 'p1'", who)


def _cli(argv, capsys):
    ns = build_parser().parse_args(["swarm", "wave", *argv])
    rc = cli_swarm.run_args(ns)
    cap = capsys.readouterr()
    return rc, cap.out + cap.err


def _wave_spec(owned=None):
    pkg = {"id": "p1", "title": "t", "body": "do the thing"}
    if owned is not None:
        pkg["owned"] = owned
    return {"packages": [pkg], "arms": [dict(_M, model="glm-x"), dict(_M, model="qwen-y")],
            "integrator": dict(_M, model="qwen-y"), "lander": dict(_M, model="qwen-y"),
            "reviewer": dict(_M, model="glm-x"), "fixer": dict(_M, model="qwen-y"),
            "base": "main"}


# -- compose -----------------------------------------------------------------------

def test_cli_compose_refuses_a_package_that_owns_api_client(tmp_path, capsys):
    path = tmp_path / "w.spec.json"
    path.write_text(json.dumps(_wave_spec([_API])))
    out = tmp_path / "w.tasks.json"
    rc, text = _cli(["compose", "w1", str(path), "--out", str(out)], capsys)
    assert rc != 0, text
    assert not out.exists()
    assert _plan_message(_API, "package 'p1'") in text


def test_mcp_compose_refuses_with_the_plan_message():
    s = _wave_spec([_API])
    out = M.h_compose("w1", s["packages"], s["arms"], s["integrator"], s["lander"],
                      s["reviewer"], s["fixer"], s["base"])
    assert _err(out) == _plan_message(_API, "package 'p1'")


def test_compose_carries_an_ordinary_scope_to_the_builders(tmp_path, capsys):
    path = tmp_path / "w.spec.json"
    path.write_text(json.dumps(_wave_spec(["notes/**"])))
    out = tmp_path / "w.tasks.json"
    rc, text = _cli(["compose", "w1", str(path), "--out", str(out)], capsys)
    assert rc == 0, text
    tasks = {t["id"]: t for t in json.loads(out.read_text())}
    assert tasks["p1-a1"]["owned"] == tasks["p1-int"]["owned"] == ["notes/**"]
    assert "owned" not in tasks["zz-land"]


def test_compose_without_a_scope_is_unchanged():
    s = _wave_spec()
    tasks = compose.compose("w1", s["packages"], arms=s["arms"], integrator=s["integrator"],
                            lander=s["lander"], reviewer=s["reviewer"], fixer=s["fixer"],
                            base="main")
    assert not any("owned" in t for t in tasks)


# -- start -------------------------------------------------------------------------

def test_cli_start_refuses_a_task_that_owns_api_client(waves, capsys):
    tasks = waves["tmp"] / "t.json"
    tasks.write_text(json.dumps([_task("a", owned=[_API])]))
    rc, text = _cli(["start", "--repo", str(waves["repo"]), "r1", str(tasks)], capsys)
    assert rc != 0, text
    assert _plan_message(_API, "task 'a'") in text
    assert not (waves["root"] / "r1" / "a").exists()
    assert not wave.load_state("r1")["agents"]


def test_mcp_start_refuses_a_task_that_owns_api_client(waves):
    out = M.h_start("r2", [_task("a", owned=["delfin/agent/*.py"])], str(waves["repo"]))
    assert "covers the protected path" in _err(out)
    assert "the safety frame is not a deliverable" in _err(out)
    assert not wave.load_state("r2")["agents"]


@pytest.mark.parametrize("owned", [
    ["delfin/**"], ["delfin/agent/engine_parts/answer.py"], ["**"],
    ["notes/**", "delfin/agent/scrub.py"],
])
def test_every_glob_that_reaches_the_frame_is_refused(waves, owned):
    out = M.h_start("r3", [_task("a", owned=owned)], str(waves["repo"]))
    assert "the safety frame is not a deliverable" in _err(out)


@pytest.mark.parametrize("owned", [[], "notes/**", ["/abs/x"], ["../x"]])
def test_a_malformed_scope_is_refused_like_in_plan(waves, owned):
    assert _err(M.h_start("r4", [_task("a", owned=owned)], str(waves["repo"])))


@pytest.mark.parametrize("extra", [{}, {"owned": ["notes/**", "docs/x.md"]}])
def test_an_ordinary_task_still_starts(waves, extra):
    out = M.h_start("r5", [_task("a", **extra)], str(waves["repo"]))
    assert not _err(out), out
    assert json.loads(out)["started"] == ["a"]
    _wait_ended("r5", "a")


# -- add ---------------------------------------------------------------------------

def test_add_tasks_refuses_a_protected_scope(waves, capsys):
    assert not _err(M.h_start("r6", [_task("a")], str(waves["repo"])))
    _wait_ended("r6", "a")
    before = (waves["root"] / "r6" / "tasks.json").read_text()
    assert "covers the protected path" in _err(M.h_add_tasks("r6", [_task("b", owned=[_API])]))
    more = waves["tmp"] / "more.json"
    more.write_text(json.dumps([_task("c", owned=["delfin/agent/sandbox.py"])]))
    rc, text = _cli(["add", "r6", str(more)], capsys)
    assert rc != 0 and "the safety frame is not a deliverable" in text, text
    assert (waves["root"] / "r6" / "tasks.json").read_text() == before


# -- resume ------------------------------------------------------------------------

def _plant_scope(run, tid, owned):
    with wave._state_lock(run):
        st = wave.load_state(run)
        st["agents"][tid]["task"]["owned"] = owned
        wave._save_state(run, st)


def test_a_resume_does_not_launch_a_stored_protected_scope(waves):
    assert not _err(M.h_start("r7", [_task("a")], str(waves["repo"])))
    first = _wait_ended("r7", "a")
    (waves["root"] / "r7" / "a.final").write_text("{}")
    _plant_scope("r7", "a", [_API])
    out = M.h_resume("r7", "a", "go on")
    assert "covers the protected path" in _err(out), out
    a = wave.load_state("r7")["agents"]["a"]
    assert a["pid"] == first["pid"]
    # Refused before the final mark is parked: the member stays final.
    assert (waves["root"] / "r7" / "a.final").exists()


def test_a_resume_of_an_ordinary_member_still_launches(waves):
    assert not _err(M.h_start("r8", [_task("a", owned=["notes/**"])], str(waves["repo"])))
    first = _wait_ended("r8", "a")
    out = M.h_resume("r8", "a", "go on")
    assert json.loads(out).get("resumed") is True, out
    assert wave.load_state("r8")["agents"]["a"]["pid"] != first["pid"]
    _wait_ended("r8", "a")


def test_every_launch_checks_the_scope_itself(waves):
    """The launch is the last door (a task list merged from a run started
    before the check reaches it without a fresh validation)."""
    with pytest.raises(wave.WaveError, match="safety frame is not a deliverable"):
        wave._launch("r9", _task("a", owned=[_API]), waves["repo"])
    assert not (waves["root"] / "r9" / "a").exists()


# -- one rule, one place -----------------------------------------------------------

def test_plan_keeps_its_message():
    assert _plan_message(_API, "package 'p1'") == (
        f"package 'p1': owned glob '{_API}' covers the protected path '{_API}' "
        "-- the safety frame is not a deliverable")
