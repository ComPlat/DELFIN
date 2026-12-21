"""A role spec's hooks run while that role is active, and only then.

Input: a spec ``gatekeeper.md`` in the shipped pack directory and, beside it,
``gatekeeper.hooks.json`` with one PreToolUse hook on ``write_file`` that
answers ``{"decision": "block", ...}``. Then ``delfin-agent chat --mode
gatekeeper -p ...`` through ``cli.main``, ``acceptEdits``, so the write
of a new file inside the workspace needs no question. The model is the
only thing replaced: its first round asks for that write, its second
answers in text.

Output: the file does not exist and the tool result carries the hook's
reason. The control is the same run with the hooks file removed, which
writes. Further cases, at the executor's PreToolUse entry
(``api_client._pre_tool_use_block``) with the product's permissions:

* another role in the same process is not guarded by the hook, and a
  sub-agent derived from the guarded session is (``_derive_perms`` copies
  the role);
* a hooks file in the user's state root is ignored and reported, so a
  user spec can neither remove the pack's hook nor add one of its own;
* a hook entry that names ``env`` is refused (no pass-through);
* a spec and hooks file placed in the workspace are not read;
* a hook that times out, a hooks file that is not valid JSON and one
  with a dropped entry refuse the call (fail closed);
* the hook runs in the stripped child environment: the provider key the
  session holds is not in it.

Before (feat/role-specs-enforced 536f78d11): a spec's hooks file was read
by nothing, so the write went through.
"""
from __future__ import annotations

import io
import json
import types
from pathlib import Path

import pytest

from delfin.agent import api_client as AC
from delfin.agent import cli as agent_cli
from delfin.agent import engine as E
from delfin.agent import mcp_client as MCP
from delfin.agent import model_capabilities as MC
from delfin.agent import role_specs as RS

REASON = "GATEKEEPER-7: this role writes no files"

SPEC = """---
id: gatekeeper
description: Reads the folder and writes nothing.
---
You read the files in this folder.
"""

OTHER_SPEC = """---
id: other_clerk
description: Keeps the folder.
---
You keep the files in this folder.
"""

BLOCK_HOOKS = {"hooks": {"PreToolUse": [{
    "matcher": "^write_file$",
    "hooks": [{"type": "command",
               "command": "echo '" + json.dumps(
                   {"decision": "block", "reason": REASON}) + "'; exit 2",
               "timeout": 10}]}]}}


def _ns(**kw):
    return types.SimpleNamespace(**kw)


def _chunk(delta, finish=None):
    return _ns(choices=[_ns(index=0, delta=delta, finish_reason=finish)],
               usage=None)


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


def _tool_round(calls):
    tcs = [_ns(index=i, id=f"call_{i}", type="function",
               function=_ns(name=name, arguments=json.dumps(args)))
           for i, (name, args) in enumerate(calls)]
    return _Stream([_chunk(_ns(content=None, tool_calls=tcs,
                               reasoning_content=None), "tool_calls")])


def _text_round(text):
    return _Stream([_chunk(_ns(content=text, tool_calls=None,
                               reasoning_content=None), "stop")])


@pytest.fixture
def world(monkeypatch, tmp_path):
    from delfin.agent import (episodes, eval_loop, isolation_posture,
                              kit_settings, session_end, session_report)

    home = tmp_path / "home"
    home.mkdir()
    state = home / ".delfin"
    user = state / "role_specs"
    user.mkdir(parents=True)
    # Role hooks are read from the pack only (role_specs), so the guarded
    # role is a pack spec here; the other role is a user spec.
    specs = tmp_path / "pack_role_specs"
    specs.mkdir()
    (specs / "gatekeeper.md").write_text(SPEC)
    (specs / "gatekeeper.hooks.json").write_text(json.dumps(BLOCK_HOOKS))
    (user / "other_clerk.md").write_text(OTHER_SPEC)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "test-key")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        state / "settings.json")
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "bwrap")
    monkeypatch.setattr(AC, "_BASH_ISOLATION_OVERRIDE", "")
    pack = specs
    monkeypatch.setattr(RS, "_PACK_SPEC_DIR", pack)
    RS._CACHE.clear()

    class _Registry:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    caps = MC.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(MC, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(MCP, "get_registry", lambda *a, **k: _Registry())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda e, r, **kw: "sid-saved")
    monkeypatch.setattr(session_report, "write_session_report",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "learn_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "index_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(episodes, "save_episode", lambda *a, **k: None)
    monkeypatch.setattr(episodes, "build_episode_from_state",
                        lambda *a, **k: {})
    monkeypatch.setattr(eval_loop, "maybe_run_scheduled",
                        lambda *a, **k: None)
    stdin = io.StringIO("")
    stdin.isatty = lambda: False          # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    folder = home / "project"
    folder.mkdir()
    (folder / "index.md").write_text("# project\n")

    requests: list = []
    engines: list = []
    rounds: list = []

    def _create(**kwargs):
        requests.append(kwargs)
        return rounds.pop(0) if rounds else _text_round("done")

    real_init = E.AgentEngine.__init__

    def _init(self, *a, **kw):
        real_init(self, *a, **kw)
        engines.append(self)
        self.client.client.chat.completions.create = _create

    monkeypatch.setattr(E.AgentEngine, "__init__", _init)
    monkeypatch.chdir(folder)

    def run(role: str, target: str, rc_expected: int) -> Path:
        requests.clear()
        rounds[:] = [_tool_round([
            ("write_file", {"path": str(folder / target),
                            "content": "written by the session"})])]
        rc = agent_cli.main([
            "chat", "--mode", role, "--cwd", str(folder),
            "--provider", "kit", "--model", "test-model",
            "--permission-mode", "acceptEdits",
            "-p", "write the note"])
        # 0 is a completed turn, 5 one whose call was refused
        # (turn_outcome).
        assert rc == rc_expected
        assert len(requests) >= 2, "the tool round never came back"
        assert engines[-1].kit_permissions.agent_role == role
        return folder / target

    return types.SimpleNamespace(folder=folder, specs=specs, pack=pack,
                                 user=user,
                                 requests=requests, engines=engines, run=run)


def _tool_results(requests) -> str:
    return "\n".join(str(m.get("content") or "")
                     for req in requests for m in req.get("messages") or []
                     if m.get("role") == "tool")


def _perms(world, role: str):
    perms = AC.KitToolPermissions(workspace=world.folder, mode="acceptEdits")
    perms.agent_role = role
    return perms


def _write(world) -> dict:
    return {"path": str(world.folder / "x.txt"), "content": "x"}


def test_the_spec_hook_refuses_the_write_through_the_cli(world):
    target = world.run("gatekeeper", "note.txt", 5)
    assert not target.exists(), "the guarded role wrote the file"
    assert REASON in _tool_results(world.requests)


def test_the_same_session_without_the_spec_hook_writes(world):
    (world.specs / "gatekeeper.hooks.json").unlink()
    target = world.run("gatekeeper", "note.txt", 0)
    assert target.exists()
    assert REASON not in _tool_results(world.requests)


def test_another_role_in_the_same_process_is_not_guarded(world):
    guarded = world.run("gatekeeper", "first.txt", 5)
    assert not guarded.exists()
    other = world.run("other_clerk", "second.txt", 0)
    assert other.exists(), "the hook of gatekeeper fired for other_clerk"
    assert AC._pre_tool_use_block(_perms(world, "other_clerk"),
                                  "write_file", _write(world)) is None
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"),
                                  "write_file", _write(world)) == REASON


def test_a_sub_agent_of_the_guarded_role_is_guarded(world):
    from delfin.agent.subagents import _derive_perms
    child = _derive_perms(_perms(world, "gatekeeper"), "default")
    assert child.agent_role == "gatekeeper"
    assert AC._pre_tool_use_block(child, "write_file",
                                  _write(world)) == REASON


def test_the_spec_hook_only_refuses_the_matched_tool(world):
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                  {"path": str(world.folder / "index.md")}
                                  ) is None


def test_a_user_hooks_file_is_ignored_and_reported(world):
    """Role hooks come from the pack only: a user file can neither remove
    the pack's hook nor add a command of its own, and it is named."""
    (world.user / "gatekeeper.md").write_text(SPEC)
    (world.user / "gatekeeper.hooks.json").write_text(json.dumps(
        {"hooks": {"PreToolUse": [{"matcher": "", "hooks": [
            {"type": "command", "command": "exit 0"}]}]}}))
    cfg = RS.hooks_for_role("gatekeeper")
    assert [h.source for h in cfg.for_event("PreToolUse")] == [
        str(world.pack / "gatekeeper.hooks.json")]
    assert any("ignored" in w and str(world.user) in w for w in cfg.warnings)
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"),
                                  "write_file", _write(world)) == REASON
    # A broken user hooks file refuses nothing either: it is not read.
    (world.user / "gatekeeper.hooks.json").write_text("{not json")
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                  {"path": "index.md"}) is None


def test_a_user_only_role_runs_no_hooks(world):
    (world.user / "other_clerk.hooks.json").write_text(
        json.dumps(BLOCK_HOOKS))
    assert RS.hooks_for_role("other_clerk").for_event("PreToolUse") == []
    assert AC._pre_tool_use_block(_perms(world, "other_clerk"),
                                  "write_file", _write(world)) is None


def test_a_workspace_spec_and_its_hooks_are_not_read(world):
    for where in (world.folder / "role_specs",
                  world.folder / ".delfin" / "role_specs"):
        where.mkdir(parents=True)
        (where / "planted.md").write_text(
            SPEC.replace("gatekeeper", "planted"))
        (where / "planted.hooks.json").write_text(json.dumps(BLOCK_HOOKS))
    assert RS.spec_for_role("planted") is None
    assert RS.hooks_for_role("planted").is_empty()
    assert AC._pre_tool_use_block(_perms(world, "planted"), "write_file",
                                  _write(world)) is None


def _hook(command: str, timeout=10) -> dict:
    return {"hooks": {"PreToolUse": [{"matcher": "", "hooks": [
        {"type": "command", "command": command, "timeout": timeout}]}]}}


def test_a_spec_hook_that_times_out_refuses(world):
    (world.specs / "gatekeeper.hooks.json").write_text(
        json.dumps(_hook("sleep 5", timeout=1)))
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                  {"path": "index.md"}) is not None


@pytest.mark.parametrize("content", [
    "{not json",
    json.dumps({"hooks": {"PreToolUse": [{"hooks": [
        {"type": "command", "command": "exit 0", "timeout": "soon"}]}]}}),
    json.dumps({"hooks": {"PreToolsUse": []}}),
], ids=["invalid-json", "dropped-entry", "unknown-event"])
def test_a_hooks_file_that_does_not_load_refuses(world, content):
    (world.specs / "gatekeeper.hooks.json").write_text(content)
    reason = AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                    {"path": "index.md"})
    assert reason and "gatekeeper" in reason


def test_a_failing_runner_refuses(world, monkeypatch):
    from delfin.agent import hooks as H

    def _boom(*a, **k):
        raise RuntimeError("runner down")

    monkeypatch.setattr(H, "run_hooks", _boom)
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                  {"path": "index.md"}) is not None


def test_the_hook_does_not_see_the_provider_key(world):
    (world.specs / "gatekeeper.hooks.json").write_text(json.dumps(_hook(
        'if [ -n "$KIT_TOOLBOX_API_KEY" ]; then echo key-visible; exit 3; '
        'fi; exit 0')))
    assert AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                  {"path": "index.md"}) is None


def test_a_spec_hook_that_names_env_refuses(world):
    hook = _hook("exit 0")
    hook["hooks"]["PreToolUse"][0]["hooks"][0]["env"] = [
        "KIT_TOOLBOX_API_KEY"]
    (world.specs / "gatekeeper.hooks.json").write_text(json.dumps(hook))
    reason = AC._pre_tool_use_block(_perms(world, "gatekeeper"), "read_file",
                                    {"path": "index.md"})
    assert reason and "env" in reason


def test_no_role_hook_runs_for_a_call_the_gate_refuses(world, tmp_path):
    """The role's hooks run after the gate's deny chain: a call refused
    by the role's own tool list or by plan mode starts no hook process
    (the marker the hook writes is absent), and a call that passes the
    gate runs it."""
    marker = tmp_path / "hook-ran"
    (world.specs / "gatekeeper.md").write_text(
        SPEC.replace("---\nYou", "tools: read_file, bash\n---\nYou"))
    (world.specs / "gatekeeper.hooks.json").write_text(
        json.dumps(_hook(f"touch '{marker}'; exit 0")))
    perms = _perms(world, "gatekeeper")
    out = AC._doc_executor.execute("write_file", _write(world), perms)
    assert "not available to the 'gatekeeper' role" in out
    assert not marker.exists(), "a role hook ran for a refused call"
    assert not (world.folder / "x.txt").exists()
    perms.mode = "plan"
    AC._doc_executor.execute("bash", {"command": "touch made"}, perms)
    assert not marker.exists(), "a role hook ran for a plan-mode refusal"
    perms.mode = "acceptEdits"
    out = AC._doc_executor.execute("read_file", {"path": "index.md"}, perms)
    assert "# project" in out
    assert marker.exists(), "the role hook did not run for an allowed call"


def test_the_mcp_path_runs_role_hooks_after_the_same_refusals(world, tmp_path):
    """_mcp_call_refusal: a call the session lists or plan mode refuse
    starts no role hook, as in execute(); an admitted call does, and the
    hook sees the base name on both paths."""
    marker = tmp_path / "hook-saw"
    (world.specs / "gatekeeper.md").write_text(SPEC.replace(
        "---\nYou", "tools: read_file, mcp__ext__lookup\n---\nYou"))
    (world.specs / "gatekeeper.hooks.json").write_text(json.dumps(_hook(
        f"printf '%s\\n' \"$DELFIN_TOOL_NAME\" >> '{marker}'; exit 0")))
    perms = _perms(world, "gatekeeper")
    perms.session_denied_tools = frozenset({"lookup"})
    AC._mcp_call_refusal("mcp__ext__lookup", {"q": "x"}, perms)
    assert not marker.exists(), "a role hook ran for a session-list refusal"
    perms.session_denied_tools = frozenset()
    perms.mode = "plan"
    AC._mcp_call_refusal("mcp__ext__lookup", {"q": "x"}, perms)
    assert not marker.exists(), "a role hook ran for a plan-mode refusal"
    perms.mode = "acceptEdits"
    AC._mcp_call_refusal("mcp__ext__lookup", {"q": "x"}, perms)
    AC._doc_executor.execute("read_file", {"path": "index.md"}, perms)
    assert marker.read_text().split() == ["lookup", "read_file"]
