"""A full context is compacted inside the turn, and a clean engine stop says
what it was.

Measured 2026-12-27..29 over 33 member logs: swarm members ended with
``stop_reason`` "error" and ``error`` "" -- the engine had stopped the turn on
purpose (``max_context``, ``no_progress_loop``, ``consecutive_identical_errors``,
all folded to "error"), the result carried no reason, and the final guard held
each member at once ("ended error: not final until a person ... decides").
Six of them were context overflows on one model, in sessions of 27-51M input
tokens, and not one of 6,262 member logs since 2026-12-10 shows "Context
compacted": the in-turn guard estimated four characters per token, and the
endpoint's own count of the last request was never consulted.

Pinned here:

  (a) ``chat -p`` JSON names a clean engine stop in ``error``; the final
      guard resumes such a member once with a note, then holds it with the
      reason;
  (b) the previous round's real ``prompt_tokens`` at 0.9 of the window
      compacts even when the character estimate sits at 50 %;
  (c) a context-length error compacts the running turn and sends the round
      once more instead of ending it.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import api_client as _A
from delfin.agent import cli as agent_cli
from delfin.agent import mcp_client as M
from delfin.agent import turn_outcome as TO

# --- scripted OpenAI-compatible stream (as in the headless-run tests) --------

class _FnDelta:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _TCDelta:
    def __init__(self, index, id=None, name=None, arguments=None):
        self.index = index
        self.id = id
        self.function = _FnDelta(name, arguments)


class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls


class _Choice:
    def __init__(self, delta, finish=None):
        self.delta = delta
        self.finish_reason = finish


class _Usage:
    def __init__(self, prompt_tokens=5):
        self.prompt_tokens = prompt_tokens
        self.completion_tokens = 3


class _Chunk:
    def __init__(self, choices, usage=None):
        self.choices = choices
        self.usage = usage


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


class _EmptyReg:
    def discover_all(self): return []
    def discover_resources(self): return []
    def discover_prompts(self): return []


class _CtxErr(Exception):
    pass


_OVERFLOW = ("This model's maximum context length is 8192 tokens; however you "
             "requested 9000 tokens")


def _call(path: str, call_id: str, prompt_tokens: int = 5) -> _Stream:
    return _Stream([_Chunk([_Choice(_Delta(tool_calls=[_TCDelta(
        0, id=call_id, name="read_file",
        arguments=json.dumps({"path": path}))]), finish="tool_calls")],
        usage=_Usage(prompt_tokens))])


def _answer(text: str = "done.") -> _Stream:
    return _Stream([_Chunk([_Choice(_Delta(content=text), finish="stop")],
                           usage=_Usage())])


@pytest.fixture(autouse=True)
def _isolate_failure_log(monkeypatch, tmp_path):
    from delfin.agent import failure_log as _fl
    monkeypatch.setattr(_fl, "_LOG_PATH", tmp_path / "failure_log.jsonl")


@pytest.fixture
def client(monkeypatch, tmp_path):
    """The real client loop over a 200k window; files to read in ``tmp_path``."""
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    for i in range(6):
        (tmp_path / f"f{i}.txt").write_text((f"line {i} " + "x" * 300 + "\n") * 400)
    from delfin.agent.api_client import create_client
    return create_client(backend="api", provider="ollama",
                         model="qwen2.5-coder:7b", cwd=str(tmp_path))


def _drive(client, script):
    """``script``: one stream per request, or an exception to raise."""
    sent = []

    def _create(**kwargs):
        sent.append([dict(m) for m in kwargs["messages"]])
        step = script[min(len(sent) - 1, len(script) - 1)]
        if isinstance(step, Exception):
            raise step
        return step

    client.client.chat.completions.create = _create
    events = list(client.stream_message(
        "sys", [{"role": "user", "content": "read the files"}], max_tokens=100))
    return events, sent


def _stops(events):
    return [e.stop_reason for e in events
            if getattr(e, "type", "") == "message_delta"]


def _notices(events):
    return "".join(str(getattr(e, "text", "") or "") for e in events
                   if getattr(e, "type", "") == "notice")


# --- (b) compaction on the endpoint's real count ---------------------------

def _turn(n_rounds: int, chars: int) -> list[dict]:
    msgs = [{"role": "user", "content": "the goal: read every file"}]
    for i in range(n_rounds):
        msgs.append({"role": "assistant", "content": "", "tool_calls": [{
            "id": f"c{i}", "type": "function",
            "function": {"name": "read_file", "arguments": "{}"}}]})
        msgs.append({"role": "tool", "tool_call_id": f"c{i}",
                     "content": "x" * chars})
    return msgs


def test_real_prompt_tokens_near_the_window_compact_whatever_the_estimate():
    """RED on main: ``prompt_tokens`` is no parameter (and the estimate, at
    50 % of the window, never reached the 95 % cliff)."""
    window = 100_000
    msgs = _turn(5, 40_000)            # 200k chars = 50 % of 400k estimated
    before = len(msgs)
    note = _A._compact_between_rounds(msgs, 10**9, 0, "s",
                                      planning_window=window,
                                      prompt_tokens=int(0.9 * window))
    assert "Context compacted" in note and "90000 of 100000 tokens" in note
    assert len(msgs) < before
    # The cut aims under the trigger, in this request's own chars per token.
    chars = sum(len(str(m.get("content") or "")) for m in msgs)
    assert chars * (0.9 * window) / 200_000 < 0.85 * window


@pytest.mark.parametrize("real", [0, 50_000, 84_000])
def test_below_the_real_threshold_the_estimate_decides_as_before(real):
    """Control: under the threshold (0 = unknown) nothing is cut; with no
    count at all (the call as on main) neither."""
    msgs = _turn(5, 40_000)
    before = [dict(m) for m in msgs]
    kw = {"prompt_tokens": real} if real else {}
    assert _A._compact_between_rounds(msgs, 10**9, 0, "s",
                                      planning_window=100_000, **kw) == ""
    assert msgs == before


def test_the_loop_hands_the_last_rounds_real_count_to_the_guard(client,
                                                                monkeypatch):
    """The round loop passes the previous request's ``prompt_tokens``; round 0
    has none (0). RED on main: no such keyword reaches the guard."""
    seen = []
    real = _A._compact_between_rounds

    def spy(*a, **kw):
        seen.append(kw.get("prompt_tokens"))
        return real(*a, **kw)

    monkeypatch.setattr(_A, "_compact_between_rounds", spy)
    _drive(client, [_call("f0.txt", "c0", 170_000),
                    _call("f1.txt", "c1", 181_000), _answer()])
    assert seen[:3] == [0, 170_000, 181_000], seen


def test_a_turn_whose_requests_near_the_window_is_compacted_in_the_loop(client):
    """End to end: four rounds reported at 0.9 of the planning window; the
    loop compacts and the next request is shorter."""
    from delfin.agent.context_window import planning_window
    w = planning_window(200_000, model="qwen2.5-coder:7b")
    big = int(0.9 * w)
    events, sent = _drive(client, [_call(f"f{i}.txt", f"c{i}", big)
                                   for i in range(4)] + [_answer()])
    assert "the last request used" in _notices(events), _notices(events)
    # A request after a tool round is two rows longer than the one before;
    # the compacted one is shorter than its predecessor.
    assert any(len(b) < len(a) for a, b in zip(sent, sent[1:])), \
        [len(s) for s in sent]


# --- (c) a context-length error compacts and sends the round again ----------

def test_an_overflow_compacts_the_turn_and_sends_the_round_again(client):
    """RED on main: the turn ended with ``max_context`` at the error."""
    events, sent = _drive(client, [
        _call("f0.txt", "c0"), _call("f1.txt", "c1"), _call("f2.txt", "c2"),
        _CtxErr(_OVERFLOW), _answer("all read.")])
    assert "max_context" not in _stops(events), _stops(events)
    assert "the round is sent again" in _notices(events)
    assert len(sent) == 5
    assert len(sent[4]) < len(sent[3]), [len(s) for s in sent]
    assert any(getattr(e, "text", "") == "all read." for e in events
               if getattr(e, "type", "") == "text_delta")


def test_the_retried_round_still_names_the_pending_jobs(client, monkeypatch):
    """The overflow cut writes a summary like the between-rounds cut does, so
    the jobs still running ride on it: the retried request carries the note
    (the model must not forget a job the cut summarised away)."""
    note = "\u2699 STILL PENDING: job 4711 (watched, not ended)"
    monkeypatch.setattr(type(client), "_pending_jobs_note", lambda self: note)
    events, sent = _drive(client, [
        _call("f0.txt", "c0"), _call("f1.txt", "c1"), _call("f2.txt", "c2"),
        _CtxErr(_OVERFLOW), _answer("all read.")])
    assert "the round is sent again" in _notices(events)
    assert not any(note in str(m.get("content") or "") for m in sent[3])
    assert any(str(m.get("content") or "").startswith("[Conversation summary")
               and note in str(m.get("content") or "") for m in sent[4]), \
        [str(m.get("content") or "")[:60] for m in sent[4]]


def _calls(n, first=0):
    return [_call(f"f{i % 6}.txt", f"c{i}") for i in range(first, first + n)]


def test_a_second_overflow_in_a_row_ends_the_turn(client, monkeypatch):
    """One compacted retry per overflow: the retried round overflowing again
    ends the turn, even when the compactor says it could cut more (stubbed
    here to always succeed, so only the once-rule can end the loop)."""
    monkeypatch.setattr(_A, "_compact_after_overflow",
                        lambda *a, **k: "\nthe round is sent again\n")
    events, sent = _drive(client, _calls(2) + [_CtxErr(_OVERFLOW)])
    assert _stops(events)[-1] == "max_context"
    assert len(sent) == 4
    assert _notices(events).count("the round is sent again") == 1


def test_a_later_overflow_gets_its_own_retry(client):
    """A round that went through re-arms the retry: a long turn may fill the
    window more than once."""
    events, sent = _drive(client, _calls(4) + [_CtxErr(_OVERFLOW)]
                          + _calls(4, 4) + [_CtxErr(_OVERFLOW), _answer("ok.")])
    assert "max_context" not in _stops(events), _stops(events)
    assert _notices(events).count("the round is sent again") == 2


def test_an_overflow_with_nothing_to_cut_still_ends_cleanly(client):
    """Control (green on main too): the first request overflows, the turn has
    no older round to summarise, the turn ends ``max_context``."""
    events, sent = _drive(client, [_CtxErr(_OVERFLOW)])
    assert _stops(events)[-1] == "max_context"
    assert len(sent) == 1


# --- (a) the headless result names the stop ---------------------------------

@pytest.fixture
def headless(monkeypatch, tmp_path):
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    from delfin.agent import provider_profile as PP
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    import io
    stdin = io.StringIO("")
    stdin.isatty = lambda: False           # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)
    real_build = agent_cli._build_engine
    built: dict = {}

    def run(script):
        def _create(**kwargs):
            raise script

        def _build(args):
            engine = real_build(args)
            engine.client.client.chat.completions.create = _create
            built["engine"] = engine
            return engine

        monkeypatch.setattr(agent_cli, "_build_engine", _build)
        rc = agent_cli.main(["-p", "do the task", "--cwd", str(ws),
                             "--provider", "ollama", "--model", "m",
                             "--permission-mode", "default",
                             "--output-format", "json"])
        return rc, built.get("engine")
    return run


def test_a_context_overflow_is_named_in_the_headless_result(headless, capsys):
    """RED on main: ``{"stop_reason": "error", "error": ""}``."""
    rc, engine = headless(_CtxErr(_OVERFLOW))
    result = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert result["stop_reason"] == "error"
    assert result["error"].startswith("max_context: "), result["error"]
    # The engine's own notice, not only the fixed words.
    assert "context window. Ending this turn" in result["error"]
    assert len(result["error"]) <= 160
    assert set(result) == set(__import__("delfin.agent.repl",
                                         fromlist=["TURN_KEYS"]).TURN_KEYS) \
        | {"session_id"}
    assert rc == TO.EXIT_CODES["error"]
    assert engine._turn_stop_reason_raw == "max_context"


def test_the_turn_dict_itself_keeps_an_empty_error():
    """``_run_once``'s callers (continuations, the job wait, the benchmark's
    scoring) read a non-empty error as a raised turn; only ``chat -p``
    reports the stop's words."""
    class _Eng:
        token_usage = {"input": 0, "output": 0}
        last_turn_stop_reason = "no_progress_loop"

        def stream_response(self, **kw):
            kw["on_notice"]("unrelated notice")
            return "x"

    eng = _Eng()
    out = agent_cli._run_once(eng, "hi")
    assert out["error"] == "" and out["stop_reason"] == "error"
    assert eng._turn_stop_error.startswith("no_progress_loop: the same tool")


@pytest.mark.parametrize("stop,notices,expect", [
    ("max_context", [], "max_context: the request exceeded"),
    ("consecutive_identical_errors",
     ["retrying 1/3", "\n\n\u26a0 Aborting tool loop: 3 rounds in a row produced "
      "identical errors. Last error: Error: no such file x.txt\nThis usually"],
     "consecutive_identical_errors: Aborting tool loop: 3 rounds"),
    ("no_progress_loop", ["context window"], "no_progress_loop: the same"),
    ("stopped", [], "stopped: "),
])
def test_every_folded_engine_stop_has_words(stop, notices, expect):
    text = TO.stop_text(stop, "", notices)
    assert text.startswith(expect), text
    assert len(text) <= 160 and "\n" not in text


@pytest.mark.parametrize("stop,error", [
    ("end_turn", ""), ("max_tool_rounds", ""), ("cost_cap", ""),
    ("max_context", "boom"),
])
def test_no_words_where_the_result_already_says_it(stop, error):
    assert TO.stop_text(stop, error) == ""


def test_only_the_three_clean_stops_are_resumable():
    assert TO.engine_stop_of("max_context: x") == "max_context"
    assert TO.engine_stop_of("no_progress_loop: x") == "no_progress_loop"
    assert TO.engine_stop_of("consecutive_identical_errors: x") == \
        "consecutive_identical_errors"
    for err in ("stopped: the turn was stopped", "", "Error code: 400",
                "max_context"[:5] + ": x"):
        assert TO.engine_stop_of(err) == ""
    assert set(TO.RESUMABLE_ENGINE_STOPS) <= set(TO.ENGINE_STOP_WHY)
    for stop in TO.RESUMABLE_ENGINE_STOPS:
        assert TO.classify(error="", engine_stop_reason=stop, denials=[],
                           ended_on_denial=False) == "error"


# --- (a) the final guard resumes such a member once --------------------------

_MEMBER = r'''
import json, os, sys
from pathlib import Path
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
Path("scratch/PR.md").write_text("# report\nunfinished\n")
resumed = brief.startswith("Continue your task")
if resumed:
    Path("scratch/NOTE.txt").write_text(brief)
# The first session's ending, repeated by the resumed one.
if not resumed:
    Path("scratch/ERR.txt").write_text(
        brief.split("ERR=", 1)[1] if "ERR=" in brief else "")
error = Path("scratch/ERR.txt").read_text()
print(json.dumps({"type": "result", "stop_reason": "error", "error": error,
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] * 3, "text": ""}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    from delfin.agent.swarm import wave
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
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
    monkeypatch.setattr(
        wave, "member_argv",
        lambda run, task, session="", cfg=None, python=None:
        [sys.executable, str(member), "-p", task["brief"],
         "--cwd", str(wave.run_dir(run) / task["id"])]
        + (["--session", session] if session else []))
    return {"repo": repo}


def _wait_ended(run, tid, n_results, timeout=30):
    from delfin.agent.swarm import wave
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            text = Path(a["log"]).read_text(errors="replace")
            if text.count('{"type": "result"') >= n_results:
                return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end session {n_results}")


def _kinds(run):
    from delfin.agent.swarm import wave
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x)["kind"] for x in p.read_text().splitlines()
            if x.strip()]


def _start(waves, run, brief):
    from delfin.agent.swarm import wave
    wave.start(run, [{"id": "m1", "brief": brief, "provider": "", "model": "",
                      "base": "main", "no_realrun": True}],
               str(waves["repo"]), wait=False)
    _wait_ended(run, "m1", 1)


_CTX = "ERR=max_context: The request exceeded the model's context window."


def test_a_clean_engine_stop_is_resumed_once_then_held_with_its_reason(waves):
    """RED on main: held at once, the reason not read."""
    from delfin.agent.swarm import final_guard, stages, wave
    _start(waves, "e1", "work " + _CTX)
    did = stages.advance("e1")
    d = wave.run_dir("e1")
    row = next(r for r in did if r["id"] == "m1")
    assert row["did"] == "resumed: engine stop max_context", did
    assert not (d / "m1.undelivered").exists()
    assert (d / f"m1.{final_guard.ENGINE_STOP_RESUMED}").exists()
    assert _kinds("e1").count("engine_stop_resume") == 1
    a = _wait_ended("e1", "m1", 2)
    note = (Path(a["worktree"]) / "scratch" / "NOTE.txt").read_text()
    assert "max_context" in note and "git status" in note, note
    # The resumed session ends the same way: held now, and the hold says why.
    did = stages.advance("e1")
    assert next(r for r in did if r["id"] == "m1")["did"] == \
        "held as undelivered", did
    assert "max_context" in (d / "m1.undelivered").read_text()
    assert _kinds("e1").count("engine_stop_resume") == 1
    wave.stop("e1")


@pytest.mark.parametrize("run,brief", [
    ("e2", "work ERR=Error code: 400 bad request"),
    ("e3", "work ERR=stopped: the turn was stopped"),
    ("e4", "work")])
def test_any_other_error_ending_is_held_as_before(waves, run, brief):
    """Control (green on main): an endpoint error, a stop, or no words."""
    from delfin.agent.swarm import stages, wave
    _start(waves, run, brief)
    did = stages.advance(run)
    assert next(r for r in did if r["id"] == "m1")["did"] == \
        "held as undelivered", did
    assert not (wave.run_dir(run) / "m1.engine_stop_resumed").exists()


def test_a_resume_that_never_reached_the_member_is_asked_again(tmp_path,
                                                               monkeypatch):
    """The marker is the 'already resumed once' fact: a resume the wait timed
    out on did not happen, so the marker goes and the next pass asks again;
    a queued resume keeps it (the queue launches it, the next ending holds)."""
    from delfin.agent.swarm import final_guard, wave
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path)
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    res = {"error": "max_context: the request exceeded the window"}
    marker = tmp_path / f"m1.{final_guard.ENGINE_STOP_RESUMED}"

    def timeout(*a, **k):
        raise wave.WaitTimeout("no room")

    monkeypatch.setattr(wave, "resume", timeout)
    with pytest.raises(wave.WaitTimeout):
        final_guard.engine_stop_resume("r", "m1", res)
    assert not marker.exists()
    monkeypatch.setattr(wave, "resume",
                        lambda *a, **k: {"resumed": False, "why": "queued"})
    got = final_guard.engine_stop_resume("r", "m1", res)
    assert got["did"] == "engine stop resume queued" and marker.exists()
    assert final_guard.engine_stop_resume("r", "m1", res) is None
