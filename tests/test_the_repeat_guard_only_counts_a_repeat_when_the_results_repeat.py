"""A round counts as repeated only when its RESULTS repeat too (#983 review).

Three measured defects in the repeated-call guard, each driven through
``repl.run_turn`` on a real ``AgentEngine`` with a scripted model, the way
the terminal drives it (never by calling a helper as a substitute):

1. The round signature hashed only the CALLS, so polling a log whose
   content changes (``tail`` of a growing file) with one identical command
   was stopped as a loop -- while the stop text claimed it "returned the
   same data each time", which was false. A repeated call with NEW output
   is progress: the round's (normalised) tool results join the signature.
   Normalised because bash echoes volatile fields (``elapsed_s``, the
   ``description`` echo) into every result -- unstripped, they would keep
   every result "different" and no repeat would ever be counted again.
2. ``timeout_s`` was dropped as cosmetic, but a retry with a larger
   timeout is a DIFFERENT action -- the model waits longer for something
   the first attempt did not get in time.
3. The no-op classifier missed ``/bin/true``, ``true 1``, ``true && true``
   and a bare ``pwd``/``date``, and wrongly counted ``echo $HOME`` --
   which EXPANDS, so its result carries information (test table below).
   ``sleep N`` with N >= 1 s is likewise NOT silently a no-op.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.agent_terminal_probes import fake_model


# Above the guard's stop threshold (5) so the guard, not the round
# ceiling, is what ends the turn on the base.
_REPEATS = 8


class _Launch:
    def __init__(self, plan_fn):
        self.calls = 0
        self._plan_fn = plan_fn

    def plan(self, messages):
        self.calls += 1
        return self._plan_fn(messages)


def _engine(monkeypatch, tmp_path, plan_fn):
    """A real engine on the scripted model, built the way the product builds it."""
    from delfin.agent import api_client as _A
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    from delfin.agent import provider_profile as PP

    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    (ws / "a.txt").write_text("hello\n", encoding="utf-8")
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    class _EmptyReg:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    cap = mc.ModelCapabilities(model=fake_model.MODEL, provider="ollama",
                               context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: cap)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    monkeypatch.setattr(_A, "_resolve_tool_result_cap", lambda *a, **k: 5120)
    monkeypatch.setattr(_A, "_resolve_max_tool_rounds", lambda *a, **k: 12)

    launch = _Launch(plan_fn)
    monkeypatch.setattr(fake_model, "plan", launch.plan)
    log_path = tmp_path / "model.log"
    srv, port = fake_model.serve(log_path=str(log_path))
    monkeypatch.setenv("OLLAMA_HOST", f"http://127.0.0.1:{port}")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setenv("DELFIN_ANNOUNCE_CONTINUATIONS", "0")
    monkeypatch.setenv("DELFIN_APPROVAL_MODE", "default")

    from delfin.agent.engine import AgentEngine

    engine = AgentEngine(repo_dir=ws, backend="cli", provider="ollama",
                         model=fake_model.MODEL, mode="solo",
                         permission_mode="default")
    return engine, srv, log_path


def _run_turn(monkeypatch, tmp_path, plan_fn):
    from delfin.agent import repl as agent_repl

    engine, srv, log_path = _engine(monkeypatch, tmp_path, plan_fn)
    try:
        result = agent_repl.run_turn(engine, "do the thing", sink=lambda i: None)
    finally:
        srv.shutdown()
    # The engine's own stop reason (the value cli.py's closing-round
    # consumer reads), not TurnResult's mapped one.
    return result, str(getattr(engine, "last_turn_stop_reason", "") or "")


# --------------------------------------------------------------------------
# Item 1: identical calls, CHANGING results -- polling, not looping
# --------------------------------------------------------------------------

# ONE identical read-tool call every round. Not bash: measured on this
# tree, the engine's bash sandbox refuses to nest (every call returns
# exit 126 "refused: sandbox could not be applied"), so a scripted tail
# would only ever return identical errors -- and a test that needs bash
# to RUN would bind to the host's sandbox capability (rule 6). The read
# tool runs through the same product dispatch and its result is the
# file's content. The scripted model appends a line before each round,
# so the content the read returns differs on EVERY round; if it ever
# stopped changing, the identical-output case would (correctly) stop and
# the test would prove nothing.
def _poll_growing_log(messages):
    """ONE identical call every round; its result differs every round."""
    import os
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "stopped"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    if len(tool_msgs) < _REPEATS:
        path = os.path.join(os.getcwd(), "growing.log")
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(f"progress line {len(tool_msgs) + 1}\n")
        return {"tool": "read_file", "args": {"path": path}}
    return {"text": "polled to the end: the log reached its full length"}


@pytest.mark.xfail(
    strict=False,
    reason="needs patches/api_client.round-results-and-noop-table.patch, "
           "which this branch SHIPS UNAPPLIED: delfin/agent/api_client.py is "
           "part of the agent's own safety layer and the Self-Modification "
           "Guard refuses an in-session edit of it. Non-strict on purpose: a "
           "strict marker would turn the FIXED state red, so applying the "
           "documented repair would fail the suite that asks for it.")
def test_polling_a_growing_log_with_one_command_is_not_stopped(
        monkeypatch, tmp_path):
    """A repeated call with NEW output is progress: the guard must not fire.

    RED on origin/main: the round signature holds only the calls, so the
    identical polling command stops with 'no_progress_loop' at round 5
    even though every result differed. GREEN after the fix: the round's
    results join the signature, the counter never builds, the scripted
    model finishes with its answer.
    """
    result, stop = _run_turn(monkeypatch, tmp_path, _poll_growing_log)
    assert stop != "no_progress_loop", (
        "the guard stopped a polling loop whose every round returned NEW "
        "data (stop 'no_progress_loop'): the round signature still ignores "
        "the round's tool results")
    assert "polled to the end" in (result.text or "")


def test_byte_identical_calls_with_static_results_still_stop(
        monkeypatch, tmp_path):
    """Control, passes on BOTH sides: identical calls AND identical results."""
    def _static(messages):
        text = fake_model._text_of(messages[-1]) if messages else ""
        if "Tools are NOT available to you now" in text:
            return {"text": "stopped"}
        tool_msgs = [m for m in messages if m.get("role") == "tool"]
        if len(tool_msgs) < _REPEATS:
            return {"tool": "bash",
                    "args": {"command": "cat a.txt",
                             "description": "Read the file"}}
        return {"text": "unreachable"}

    result, stop = _run_turn(monkeypatch, tmp_path, _static)
    assert stop == "no_progress_loop", (
        "the identical-call guard stopped firing on a round whose results "
        "are identical too")


# --------------------------------------------------------------------------
# Item 2: timeout_s is part of the action
# --------------------------------------------------------------------------

def _escalating_timeout(messages):
    """Same command, timeout_s cycling 10 -> 20 -> 30 -> 10 -> ..."""
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "stopped"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "bash",
                "args": {"command": "cat a.txt",
                         "description": "Read the file",
                         "timeout_s": 10 * (len(tool_msgs) % 3 + 1)}}
    return {"text": "finished with raised timeouts"}


@pytest.mark.xfail(
    strict=False,
    reason="needs patches/api_client.round-results-and-noop-table.patch, "
           "which this branch SHIPS UNAPPLIED (the guard refuses an "
           "in-session edit of api_client.py). Non-strict: the marker must "
           "not turn the repaired state red.")
def test_raising_the_timeout_is_not_counted_as_a_repeat(monkeypatch, tmp_path):
    """RED on origin/main: timeout_s is dropped as cosmetic, so escalating
    the wait counts as 5 identical rounds and stops. GREEN after the fix:
    a larger timeout is a different action."""
    result, stop = _run_turn(monkeypatch, tmp_path, _escalating_timeout)
    assert stop != "no_progress_loop", (
        "a retry with a raised timeout_s was counted as a repeat: "
        "timeout_s is a real part of the action, not cosmetics")
    assert "finished with raised timeouts" in (result.text or "")


def test_same_command_same_timeout_still_stops(monkeypatch, tmp_path):
    """Control, passes on BOTH sides: the timeout never changes."""
    def _fixed(messages):
        text = fake_model._text_of(messages[-1]) if messages else ""
        if "Tools are NOT available to you now" in text:
            return {"text": "stopped"}
        tool_msgs = [m for m in messages if m.get("role") == "tool"]
        if len(tool_msgs) < _REPEATS:
            return {"tool": "bash",
                    "args": {"command": "cat a.txt",
                             "description": "Read the file",
                             "timeout_s": 30}}
        return {"text": "unreachable"}

    result, stop = _run_turn(monkeypatch, tmp_path, _fixed)
    assert stop == "no_progress_loop", (
        "the guard stopped firing when the timeout never changes")


# --------------------------------------------------------------------------
# Item 3: the no-op classifier table (named row by row, per the package)
# --------------------------------------------------------------------------

# (command, expected no-op, why) -- every row named in the table.
_NOOP_TABLE = [
    ("true", True, "the plain no-op"),
    (":", True, "the shell's own no-op"),
    ("/bin/true", True, "the same call by absolute path"),
    ("true 1", True, "true ignores its arguments"),
    ("true && true", True, "a chain of no-ops is a no-op"),
    ("pwd", True, "the result unused is information-free"),
    ("date", True, "the clock unused is information-free"),
    ("echo hi", True, "literal output nobody uses"),
    ("sleep 0.5", True, "sub-second wait, the documented case"),
    ("echo $HOME", False, "the substitution EXPANDS: the result carries "
                          "information the model did not have"),
    ("sleep 1", False, "a one-second wait was asked for -- not silently a "
                       "no-op"),
    ("sleep 5", False, "a real wait"),
    ("echo hi > out.txt", False, "the output is used: it writes a file"),
    ("ls", False, "lists the directory: real output"),
    ("cat a.txt", False, "reads a file: real output"),
]


_PATCH_PENDING = {"/bin/true", "true 1", "true && true", "pwd", "date",
                  "echo $HOME"}


@pytest.mark.parametrize("command,expected,why", _NOOP_TABLE,
                          ids=[row[0] for row in _NOOP_TABLE])
def test_noop_classifier_table(command, expected, why):
    """The table the package names. RED rows on origin/main: /bin/true,
    true 1, true && true, pwd, date (missed) and echo $HOME (wrongly
    counted)."""
    from delfin.agent import api_client as A

    if command in _PATCH_PENDING and \
            A._noop_shell_command(command) is not expected:
        pytest.xfail(
            "needs patches/api_client.round-results-and-noop-table.patch, "
            "which this branch SHIPS UNAPPLIED (the guard refuses an "
            "in-session edit of api_client.py). Non-strict: the row passes "
            "and is reported xpass once the documented repair is applied.")
    assert A._noop_shell_command(command) is expected, (
        f"{command!r} -> expected {expected} ({why})")


@pytest.mark.xfail(
    strict=False,
    reason="needs patches/api_client.round-results-and-noop-table.patch, "
           "which this branch SHIPS UNAPPLIED (the guard refuses an "
           "in-session edit of api_client.py). Non-strict: the marker must "
           "not turn the repaired state red.")
def test_only_new_noop_words_are_stopped(monkeypatch, tmp_path):
    """All rounds no-ops built ONLY from the newly covered rows: the base
    never recognises them (it runs to the scripted end), the branch's
    no-op guard stops them."""
    def _cycle(messages):
        text = fake_model._text_of(messages[-1]) if messages else ""
        if "Tools are NOT available to you now" in text:
            return {"text": "stopped"}
        tool_msgs = [m for m in messages if m.get("role") == "tool"]
        cmds = ["/bin/true", "true 1", "pwd", "date"]
        if len(tool_msgs) < _REPEATS:
            return {"tool": "bash",
                    "args": {"command": cmds[len(tool_msgs) % len(cmds)],
                             "description": f"check {len(tool_msgs)}"}}
        return {"text": "ran the whole cycle"}

    result, stop = _run_turn(monkeypatch, tmp_path, _cycle)
    assert stop == "no_progress_loop", (
        "rounds made only of /bin/true, true 1, pwd, date are still not "
        "recognised as no-ops (no guard fired)")
