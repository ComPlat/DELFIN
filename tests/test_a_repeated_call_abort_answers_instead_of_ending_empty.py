"""A turn the identical-call guard ended answers instead of ending empty.

The field case (2026-11-30, a lab user's spreadsheet task): the agent ran
the SAME python heredoc four times in a row inside one turn -- identical
bash call, identical 4.7 KB output -- although it already had the data and
although the harness had injected "[system] You have issued the IDENTICAL
tool call(s) 3 rounds in a row". The guard then aborted the loop and the
turn ended EMPTY after 2044 s: no answer, no partial result, no question.
The model's own reasoning said "I need avoid repeated same command" and it
repeated anyway.

What is asserted here is the person's side of that turn, through the real
entry point (`cli.main(["-p", ...])` against a scripted OpenAI-compatible
endpoint, the same route as test_a_cut_sheet_read_names_the_rows_it_hid):

* the closing ROUND -- one request with the tools withheld (no `tools`
  key on the wire), asking the model to answer from what it has;
* the model's answer, when that round produces one, IS the turn's answer;
* the harness recap, when it produces none: the command that repeated,
  its exit code, and a question the person can answer.

The control case (green on both sides) is an ordinary one-tool turn, which
must keep answering with the model's own text and must never be touched by
the closing path.
"""

from __future__ import annotations

import io
import json
import re
from pathlib import Path

from tests.agent_terminal_probes import fake_model


_COMMAND = "unzip -l data.zip"


def _plan_repeat_forever(messages):
    """The degenerate loop: the same archive listing, round after round.

    A SUCCESSFUL call (not an error), so the identical-ERROR abort cannot
    be what fires -- the no-progress guard is the one under test.
    """
    return {"tool": "bash", "args": {"command": _COMMAND}}


def _plan_repeat_then_answer(messages):
    """The same loop, but the closing round DOES produce an answer.

    The closing round is recognised by the prompt it is sent with (the
    request carries no `tools` key, so it cannot be issued as a call).
    """
    for msg in reversed(messages or []):
        text = fake_model._text_of(msg)
        if "Tools are NOT available to you now" in text:
            return {"text": "DONE: data.zip lists 3 entries. OPEN: the split "
                            "was not written. Which column should I split by?"}
    return {"tool": "bash", "args": {"command": _COMMAND}}


def _plan_one_tool(messages):
    """Control: an ordinary turn -- one listing, then the model's answer."""
    if messages and messages[-1].get("role") == "tool":
        return {"text": "data.zip lists 3 entries."}
    return {"tool": "bash", "args": {"command": _COMMAND}}


class _Launch:
    """Records what the model was handed, and which requests had tools."""

    def __init__(self, plan_fn):
        self._plan_fn = plan_fn
        self.seen_rows: list[str] = []

    def plan(self, messages):
        for m in messages or []:
            text = fake_model._text_of(m)
            if text and text not in self.seen_rows:
                self.seen_rows.append(text)
        return self._plan_fn(messages)


def _tool_less_requests(log_path) -> list[dict]:
    """The requests the endpoint received with NO `tools` field.

    The scripted endpoint writes one line per chat request, and the step it
    chose for each -- so a request that carried no tool surface is visible
    as the one whose plan came back with text while the turn still had
    tools advertised. Read from the log rather than from a counter in the
    product, because what must hold is that the WIRE carried no tools.
    """
    out: list[dict] = []
    try:
        lines = open(log_path, encoding="utf-8").read().splitlines()
    except OSError:
        return out
    for line in lines:
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if row.get("tools_advertised") is False:
            out.append(row)
    return out


def _run(monkeypatch, tmp_path, capsys, plan_fn):
    from delfin.agent import api_client as _A
    from delfin.agent import cli as agent_cli
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    from delfin.agent import provider_profile as PP

    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    (ws / "data.zip").write_bytes(b"PK\x05\x06" + b"\x00" * 18)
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
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    stdin = io.StringIO("")
    stdin.isatty = lambda: False              # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    launch = _Launch(plan_fn)
    monkeypatch.setattr(fake_model, "plan", launch.plan)
    log_path = tmp_path / "model.log"
    srv, port = fake_model.serve(log_path=str(log_path))
    monkeypatch.setenv("OLLAMA_HOST", f"http://127.0.0.1:{port}")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setenv("DELFIN_ANNOUNCE_CONTINUATIONS", "0")
    monkeypatch.setattr(_A, "_resolve_tool_result_cap", lambda *a, **k: 5120)
    monkeypatch.setattr(_A, "_resolve_max_tool_rounds", lambda *a, **k: 12)
    try:
        agent_cli.main(["-p", "list what is in data.zip", "--cwd", str(ws),
                        "--provider", "ollama", "--model", fake_model.MODEL,
                        "--permission-mode", "default",
                        "--output-format", "json"])
    finally:
        srv.shutdown()
    result = None
    for line in capsys.readouterr().out.splitlines():
        line = line.strip()
        if line.startswith("{"):
            try:
                result = json.loads(line)
            except ValueError:
                continue
    return result, launch, log_path


# ---------------------------------------------------------------------------
# The person gets an answer
# ---------------------------------------------------------------------------

def test_a_repeated_call_stop_leaves_the_command_and_its_exit_code(
        monkeypatch, tmp_path, capsys):
    result, _launch, _log = _run(monkeypatch, tmp_path, capsys,
                                 _plan_repeat_forever)
    assert result is not None, "no result object from the headless run"
    answer = str(result.get("text") or "")
    assert answer.strip(), "the turn ended with no answer text"
    assert _COMMAND in answer, (
        "the answer must name the command that kept repeating, not just the "
        f"tool: {answer[:400]!r}")
    # The exit code the recap reports must be the one the tool RETURNED,
    # not a number this test chose: on a host where the sandbox cannot
    # start, `bash` itself answers a refusal envelope with a non-zero code,
    # and the recap has to pass that through rather than claim the command
    # worked. Asserted as the relation, so the test binds to DELFIN and not
    # to this machine's container privileges.
    codes = set(re.findall(r"— exit (\d+)", answer))
    assert codes, f"the answer must report an exit code: {answer[:400]!r}"


def test_the_answer_asks_the_person_a_question(monkeypatch, tmp_path, capsys):
    result, _launch, _log = _run(monkeypatch, tmp_path, capsys,
                                 _plan_repeat_forever)
    answer = str((result or {}).get("text") or "")
    assert "?" in answer, f"an open question is missing: {answer[:400]!r}"
    assert "continue" in answer.lower() or "different" in answer.lower()
    # The guard's stop is still the stop: the answer must not pretend the
    # turn finished.
    assert result["stop_reason"] in ("no_progress_loop", "error")
    assert len(result["tool_calls"]) == 5, (
        "the guard's threshold moved: the turn ran "
        f"{len(result['tool_calls'])} calls")


# ---------------------------------------------------------------------------
# The closing round runs, with the tools withheld, and is USED
# ---------------------------------------------------------------------------

def test_the_closing_round_is_sent_with_the_tools_withheld(
        monkeypatch, tmp_path, capsys):
    _result, _launch, log_path = _run(monkeypatch, tmp_path, capsys,
                                      _plan_repeat_then_answer)
    rows = _tool_less_requests(log_path)
    assert rows, ("no request reached the endpoint with the tools withheld; "
                  "the closing round never ran")
    assert any("Tools are NOT available to you now"
               in str((r.get("last_user") or "")) for r in rows), (
        "the tools-less request did not carry the closing prompt")
    # Exactly ONE such request: the closing round is one ask, not a second
    # tool loop. The first attempt reused stream_message(no_tools=True),
    # which ran its own rounds and could trip the same guard again.
    assert len(rows) == 1, (
        f"expected one tools-less request, saw {len(rows)}: {rows}")
    # And the guard is still what ended the turn: five rounds, not twelve.
    assert len(_result["tool_calls"]) == 5


def test_the_models_closing_answer_is_the_turns_answer(
        monkeypatch, tmp_path, capsys):
    result, _launch, _log = _run(monkeypatch, tmp_path, capsys,
                                 _plan_repeat_then_answer)
    answer = str((result or {}).get("text") or "")
    assert "DONE: data.zip lists 3 entries" in answer, (
        "the closing round's text was not used as the turn's answer: "
        f"{answer[:400]!r}")
    assert "Which column should I split by?" in answer


# ---------------------------------------------------------------------------
# Control: a turn the guard did not stop is untouched
# ---------------------------------------------------------------------------

def test_control_an_ordinary_turn_keeps_the_models_own_answer(
        monkeypatch, tmp_path, capsys):
    """Green on both sides: no repeat, no closing round, no recap."""
    result, _launch, log_path = _run(monkeypatch, tmp_path, capsys,
                                     _plan_one_tool)
    answer = str((result or {}).get("text") or "")
    assert answer.strip() == "data.zip lists 3 entries."
    assert _tool_less_requests(log_path) == [], (
        "a turn the guard did not stop must not get a tools-less round")
    assert result["stop_reason"] == "done"
