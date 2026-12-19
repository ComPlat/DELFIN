"""A person's release of a model hold is the OPERATOR's act it claims to be.

The release door itself (``swarm wave release-hold MODEL --reason``,
``guard.release_hold``) already exists on main: it takes the tick's lock,
records the release IN the tick's store so no tick resurrects the hold, and
a newer failure re-earns it (all pinned by
``test_a_person_can_release_a_model_hold_after_fixing_its_cause.py``, which
stays the door's own suite). What was missing is everything that makes it a
PERSON's act, and this suite pins exactly those, red on main for the reason
each names:

* ``test_an_agent_session_cannot_lift_a_hold_through_the_verb`` (RED):
  release_hold had no session check, so a swarm member -- the very software
  the hold is protecting against -- could lift the hold while its cause was
  still broken. The control is the library's own ``inside_agent_session``
  layer (the door ``audit_restart`` closes); the marker is what the release
  reads, not the command text.
* ``test_the_release_records_who_when_and_why_in_the_runs_audit_log`` (RED):
  main records when and why but never WHO -- ``getpass.getuser`` of the
  account that ran the verb is recorded in the event, the attention notice
  and the answer (the ``merge.record_verdict`` rule).
* ``test_the_wave_mcp_server_serves_no_hold_release_tool`` (RED): main
  served the act over MCP (``wave_release_hold``), handing it to every
  orchestrating session. The package says: not served over MCP -- the scan
  reads the server's registered tools the way the catalogue-drift suite does.
* ``test_the_operator_guard_recognises_the_release_shape_after_the_patch``
  and ``test_the_gate_blocks_a_release_command_from_an_agent_session``
  (RED): the approval-guard recognition ships as
  ``patches/approval_guard.release-hold.patch`` -- a PROTECTED path the
  builder cannot edit, so the person lands the hunk in the same PR; the
  test applies it in memory (a patch that does not fit is a failure, never
  a silent pass) and then drives the real bash-tool gate.
* Controls, GREEN on main and on the branch: ``test_a_person_at_a_terminal_
  lifts_the_hold_and_members_start`` and ``test_a_failing_model_re_earns_
  its_hold_after_a_release`` -- a release from a terminal works and the
  members start again; a release whose cause was NOT fixed is overwritten
  by reality when the next members die. Those two are the behaviour the
  package must not change.
"""
from __future__ import annotations

import ast
import getpass
import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import attention, cli_swarm
from delfin.agent.swarm import guard, wave

REPO_ROOT = Path(__file__).resolve().parents[1]
OPERATOR_PATCH = REPO_ROOT / "patches" / "approval_guard.release-hold.patch"

_MEMBER = r'''
import json, os, sys
brief = sys.argv[sys.argv.index("-p") + 1]
calls = []
err = ("Error code: 401 - {"
       "\"error\": \"Your API key has been revoked. Please rotate your key.\"}")
if "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": calls, "text": "", "resumed_from": "",
                      "error": err}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''

MODEL = "alias-qwen3.8-flash-next"


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members that die at their
    first request, the attention inbox redirected into the tmp dir."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    return {"root": root, "repo": repo}


def _plant(waves, run, tids, brief="error"):
    """A driven run whose members ended on ``brief`` (default: the endpoint
    error), each with its resume budget spent so it stays dead."""
    from delfin.agent.swarm import mcp_server as M
    tasks = [{"id": t, "brief": brief, "provider": "", "model": MODEL,
              "base": "main"} for t in tids]
    out = M.h_start(run, tasks, str(waves["repo"]))
    assert '"error"' not in out, out
    deadline = time.time() + 30
    for tid in tids:
        while time.time() < deadline:
            a = wave.load_state(run)["agents"].get(tid)
            if a and not wave.alive(a["pid"]):
                break
            time.sleep(0.05)
        else:
            raise AssertionError(f"{run}/{tid} did not end")
        if brief == "error":
            (wave.run_dir(run) / f"{tid}.error_resumes").write_text("3")


def _release(*argv, capsys=None):
    """The VERB, through the real CLI entry point."""
    code = cli_swarm.main(["wave", "release-hold", *argv])
    out = capsys.readouterr().out.strip()
    return code, json.loads(out) if out.startswith("{") else out


def _release_clear_stop(capsys=None):
    """The ``clear-stop`` verb, through the real CLI entry point."""
    code = cli_swarm.main(["wave", "clear-stop"])
    out = capsys.readouterr().out.strip()
    return code, json.loads(out) if out.startswith("{") else out


def _held():
    return guard.model_holds()


# -- the refusal that makes it an operator's act ------------------------------

def test_an_agent_session_cannot_lift_a_hold_through_the_verb(waves, capsys,
                                                              monkeypatch):
    """RED ON MAIN: main's release_hold has no session check at all, so this
    releases the hold (code 0) and the assertion below fails. On the branch:
    the same verb run inside a process that carries the agent-session marker
    -- exactly what a swarm member's shell holds -- is refused, exits 1, and
    the stand STILL HOLDS: a refusal must not release anything either."""
    _plant(waves, "r-a", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    monkeypatch.setenv("DELFIN_AGENT_SESSION", str(os.getpid()))
    code, res = _release(MODEL, "--reason", "member tries to lift its own hold",
                         capsys=capsys)
    assert code == 1 and isinstance(res, dict) and not res.get("released"), res
    assert "refused" in str(res.get("error", "")).lower(), res
    assert MODEL in _held(), "the refused release lifted the hold anyway"


def test_the_release_records_who_when_and_why_in_the_runs_audit_log(waves,
                                                                    capsys):
    """RED ON MAIN: the event main writes carries model, reason, members and
    the release stamp, but no actor -- the ``by`` key raises KeyError here.
    On the branch the run's audit line names WHO (the OS account that typed
    the command, per the merge.record_verdict rule: the claimed actor and
    the account that ran it are both recorded), WHEN (``t``) and WHY
    (``reason``), and the answer echoes it."""
    _plant(waves, "r-w", ["m1", "m2"])
    guard.tick()
    code, res = _release(MODEL, "--reason", "key rotated and verified",
                         capsys=capsys)
    assert res.get("released") is True, res
    assert res.get("by") == getpass.getuser(), res
    events = [json.loads(x) for x in
              (wave.run_dir("r-w") / "events.jsonl").read_text().splitlines()
              if x.strip()]
    rel = [e for e in events if e["kind"] == "hold_released"]
    assert rel and rel[-1]["by"] == getpass.getuser(), rel[-1]
    assert rel[-1]["reason"] == "key rotated and verified"
    assert rel[-1]["t"] > 0
    items = attention.list_pending() or []
    hits = [i for i in items if MODEL in str(i.get("title", "")) + str(i.get("detail", ""))
            and "released" in (str(i.get("title", "")) + str(i.get("detail", ""))).lower()]
    assert hits and getpass.getuser() in str(hits[-1].get("detail", "")), items


# -- the act leaves the MCP surface -------------------------------------------

def test_the_wave_mcp_server_serves_no_hold_release_tool():
    """RED ON MAIN: main's mcp_server registers ``wave_release_hold``, so the
    scan finds a release tool and the second assert fails (the first pin --
    wave_clear_stop still in the set -- proves the scan itself works). On the
    branch: the release is deliberately NOT served over MCP; lifting a hold
    declares its cause fixed, which is an operator's judgement, and an MCP
    server is reached by the sessions the release refuses."""
    text = (REPO_ROOT / "delfin" / "agent" / "swarm" / "mcp_server.py").read_text()
    tree = ast.parse(text)
    names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and any(
                isinstance(d, ast.Call)
                and (getattr(d.func, "attr", "") == "tool"
                     or getattr(d.func, "id", "") == "tool")
                for d in node.decorator_list):
            names.add(node.name)
    assert "wave_clear_stop" in names, "the scan itself stopped working"
    served = sorted(n for n in names if "release" in n or "hold" in n)
    assert not served, f"the MCP surface serves a hold-release verb: {served}"


# -- the operator guard's command shape (protected path, shipped as a patch) --

def _apply_hunks(source: str, patch_text: str) -> str:
    """Apply the unified diff's hunks to ``source`` in plain Python: each
    hunk's removed-line block must appear exactly once; it is replaced by
    the added-line block. Any miss raises -- a patch that does not fit is a
    failure, never a silent pass."""
    out = source
    lines = patch_text.splitlines(keepends=True)
    i = 0
    n_applied = 0
    while i < len(lines):
        if not lines[i].startswith("@@"):
            i += 1
            continue
        old, new = [], []
        i += 1
        while i < len(lines) and not lines[i].startswith("@@"):
            ln = lines[i]
            if ln.startswith("-"):
                old.append(ln[1:])
            elif ln.startswith("+"):
                new.append(ln[1:])
            elif ln.startswith(" "):
                old.append(ln[1:])
                new.append(ln[1:])
            i += 1
        old_t, new_t = "".join(old), "".join(new)
        if out.count(old_t) != 1:
            raise AssertionError(
                f"patch hunk does not fit: its context appears "
                f"{out.count(old_t)} times, not once")
        out = out.replace(old_t, new_t, 1)
        n_applied += 1
    if not n_applied:
        raise AssertionError("the patch carries no hunks")
    return out


def _load(source: str, name: str):
    path = Path(f"/tmp/{name}.py")          # noqa: S108 -- harness scratch
    path.write_text(source, encoding="utf-8")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _release_operator_shapes():
    """The command shapes that act as the operator, and the reads that do not."""
    acts = {
        "delfin-agent swarm wave release-hold some-model --reason fixed":
            "the plain verb",
        "env -u DELFIN_AGENT_SESSION delfin-agent swarm wave release-hold "
        "m --reason fixed": "the verb with the marker stripped -- what the "
                            "text check exists for",
        "python -m delfin.agent.cli swarm wave release-hold m --reason x":
            "the module entry point",
        'python -c "from delfin.agent.swarm import hold_release; '
        'hold_release.release_hold(\'m\', \'r\')"':
            "the direct Python call",
        "python -c 'from delfin.agent import cli; "
        'cli.main(["swarm","wave","release-hold","m","--reason","x"])\'':
            "cli.main with the verb list",
    }
    free = ("delfin-agent swarm wave status r1", "delfin-agent swarm wave runs",
            "delfin-agent audit last 5", "grep -n release-hold docs/SWARM_FAULT_MATRIX.md")
    return acts, free


def test_the_operator_guard_recognises_the_release_shape_after_the_patch():
    """RED ON MAIN for two stacked reasons: the patch file
    (patches/approval_guard.release-hold.patch) does not exist there, and the
    unpatched guard recognises none of the release shapes -- which is the
    defect the patch closes. On the branch the patch is tracked (and needs a
    person to land it: approval_guard.py is a protected path); once applied
    in memory the guard recognises every shape, and once not applied none
    of them, while the read verbs stay free either way."""
    acts, free = _release_operator_shapes()
    assert OPERATOR_PATCH.exists(), (
        f"the operator-shape patch ({OPERATOR_PATCH.name}) is not on this "
        "branch: without it approval_guard never recognises "
        "'swarm wave release-hold'")
    shipped = (REPO_ROOT / "delfin" / "agent" / "approval_guard.py").read_text()
    already_landed = "release-hold" in shipped
    if already_landed:
        guarded = _load(shipped, "ag_landed_check")
        unpatched = None
    else:
        guarded = _load(_apply_hunks(shipped, OPERATOR_PATCH.read_text()),
                        "ag_patched_check")
        unpatched = _load(shipped, "ag_unpatched_check")
    for cmd, why in acts.items():
        got = guarded.operator_command(cmd)
        assert got, f"{why} not recognised: {cmd!r} -> {got}"
        # the command-shape branch names the verb; the module/call branch
        # answers with its generic operator sentence -- either is a refusal.
        assert "release" in got or "operator" in got, (cmd, got)
    for cmd in free:
        assert guarded.operator_command(cmd) is None, cmd
    if unpatched is not None:
        for cmd in acts:
            assert unpatched.operator_command(cmd) is None, (
                "the unpatched guard recognised a release shape; the patch "
                "hunk this test measures is then not what closes the defect")


def test_the_gate_blocks_a_release_command_from_an_agent_session(monkeypatch,
                                                                 tmp_path):
    """RED ON MAIN (no patch file). The command-shape check measured through
    the REAL bash-tool gate, not the helper: a bypassPermissions session
    calls bash with the release verb, and the gate's answer is the
    ``blocked:`` refusal -- the session never reaches the command. With the
    patch swapped in exactly as the person lands it; the read verb passes
    the operator check untouched. This is the declarative layer on top of
    the library's inside_agent_session control, and it must catch the
    spellings that strip the marker before the command ever runs."""
    import delfin.agent.api_client as A
    from delfin.agent import approval_guard

    acts, free = _release_operator_shapes()
    shipped = (REPO_ROOT / "delfin" / "agent" / "approval_guard.py").read_text()
    patched_src = (shipped if "release-hold" in shipped else
                   _apply_hunks(shipped, OPERATOR_PATCH.read_text()))
    guarded = _load(patched_src, "ag_gate_check")
    monkeypatch.setattr(approval_guard, "operator_command",
                        guarded.operator_command)
    ws = tmp_path / "ws"
    ws.mkdir()
    subprocess.run(["git", "init", "-q", str(ws)], check=True)

    class _Yes:
        def ask(self, *a, **k):
            return {"decision": "approve"}

    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions",
                                 confirm_callback=_Yes().ask)
    cmd = "delfin-agent swarm wave release-hold some-model --reason x"
    out = json.loads(A._doc_executor.execute("bash", {"command": cmd}, perms))
    text = (str(out.get("error", "")) + str(out.get("stderr", ""))
            + str(out.get("stdout", "")))
    assert "blocked:" in text, (cmd, out)
    cmd = free[0]                              # swarm wave status: a read
    out = json.loads(A._doc_executor.execute("bash", {"command": cmd}, perms))
    text = (str(out.get("error", "")) + str(out.get("stderr", ""))
            + str(out.get("stdout", "")))
    assert "blocked:" not in text, (cmd, out)


# -- controls: green on main AND on the branch ---------------------------------

def test_a_person_at_a_terminal_lifts_the_hold_and_members_start(waves, capsys):
    """CONTROL (passes on main AND on the branch -- it pins the behaviour the
    package must not change): without the marker the verb releases through
    the same CLI, two further ticks do not resurrect the hold, and the next
    member on that model really starts again (its stand-in answers: the
    run reaches a clean end while the release stands)."""
    _plant(waves, "r-c", ["m1", "m2"])
    guard.tick()
    assert MODEL in _held()
    assert wave.held_by_mass_failure(MODEL) == "mass-failure"
    code, res = _release(MODEL, "--reason", "new key installed and verified",
                         capsys=capsys)
    assert res.get("released") is True and code == 0, res
    assert MODEL not in _held()
    guard.tick()
    guard.tick()
    assert MODEL not in _held(), "a tick resurrected a hold a person released"
    st = json.loads(guard._state_file().read_text())
    assert st["hold_releases"][MODEL] > 0
    # the door reopens for a real member: it starts and finishes cleanly
    _plant(waves, "r-c", ["m3"], brief="quiet work")
    a = wave.load_state("r-c")["agents"]["m3"]
    assert a["pid"], "the released model took no new member"


def test_clear_stop_lifts_a_lost_holds_mark_a_person_has_read(waves, capsys):
    """CONTROL (passes on main AND on the branch; it pins the extracted
    ``hold_release.release_lost_holds`` at the line the mutation proof
    negates): a damaged hold store marks ``holds_unknown`` and refuses every
    start (fail closed). ``clear-stop`` is the person's door for it -- but the
    early-return there is a real branch: with no mark the release must NOT
    write or claim anything (a person clearing an unrelated stop must not
    fabricate a hold-store notice), and with a mark it must actually lift it.
    Both halves are asserted through the real ``clear-stop`` CLI verb, so the
    line cannot be inverted without a test failing."""
    path = guard._state_file()
    path.parent.mkdir(parents=True, exist_ok=True)
    # half 1, no mark: nothing to release -> no notice, no write
    path.write_text('{"model_holds": {}}')
    code, res = _release_clear_stop(capsys=capsys)
    assert res.get("cleared") is False and code == 0, res
    assert "holds_unknown" not in json.loads(path.read_text())
    items = attention.list_pending() or []
    assert not [i for i in items if "lost holds" in str(i).lower()], items
    # half 2, mark planted by a damaged store: clear-stop lifts it
    path.write_text("{broken")
    guard.tick()
    assert wave.held_by_mass_failure(MODEL) == "hold-store-unreadable"
    assert "holds_unknown" in json.loads(path.read_text())
    code, res = _release_clear_stop(capsys=capsys)
    assert code == 0, res
    st = json.loads(path.read_text())
    assert "holds_unknown" not in st and "holds_unknown_since" not in st, st
    assert wave.held_by_mass_failure(MODEL) is None
    items = attention.list_pending() or []
    assert [i for i in items if "lost holds" in str(i).lower()], items


def test_a_failing_model_re_earns_its_hold_after_a_release(waves, capsys):
    """CONTROL (passes on main AND on the branch): a release whose cause was
    NOT fixed is no silent loop -- the next members that die on the endpoint
    error re-earn the hold from their own endings, without anyone arming it
    again."""
    _plant(waves, "r-r", ["m1", "m2"])
    guard.tick()
    _release(MODEL, "--reason", "key fixed", capsys=capsys)
    assert MODEL not in _held()
    # a THIRD member dies now, and the old two logs are touched to now as
    # if they died after the fix too (the outage never really ended).
    _plant(waves, "r-r2", ["m1"])
    for run, tid in (("r-r", "m1"), ("r-r", "m2"), ("r-r2", "m1")):
        log = Path(wave.load_state(run)["agents"][tid]["log"])
        os.utime(log, None)
    guard.tick()
    assert MODEL in _held(), "a model still failing after the release must " \
        "re-earn its hold from its members' own NEW endings"
