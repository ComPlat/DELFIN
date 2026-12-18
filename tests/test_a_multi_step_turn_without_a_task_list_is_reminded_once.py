"""A multi-step turn with no task list is reminded ONCE, through the loop.

THE MEASUREMENT. The task-planning rule is in the built prompt and the
task tools are hot, yet sessions skip the list: counted from tool
traces, ~50% of server sessions call ``task_create`` while 0 of 11
sessions on one dashboard did — a 30-call spreadsheet job ran with no
plan the user could follow. A prompt edit was the obvious move and the
wrong one: the text is already there and already ignored.

So the reminder is placed AT THE POINT OF USE: appended to the request
that follows the round in which the turn became multi-step, through
``delfin.agent.task_reminder`` (which owns every condition) called by
``delfin.agent.loop_notes`` from the request loop. Same channel as the
mid-session memory nudge (``api_messages`` only, no chat event).

WHY IT IS DRIVEN THIS WAY. ``OpenAIClient.stream_message`` is the
product's own turn generator and ``chat.completions.create`` the only
stub, so what is measured is the loop a field session runs in. The
final row drives the real entry point, ``cli.main(["chat", "-p", ...])``.

RED ON THE BASELINE. The loop change lives in ``delfin/agent/api_client.py``,
which is self-mod-guarded, so it ships as
``patches/api_client.task-reminder.patch``
(the route the repository itself established in fc18e26b0: the producer
patch travels with the branch and its test pins it). Until the lander's
commit carries it in the file, the rows below exec the REAL module with
that patch applied in memory — same production source, same bytes
downstream of ``create`` — and FAIL, never skip, when neither the patch
nor an already-patched file is there to run. On a copy of origin/main
neither exists: the rows fail for the reason this file states. The
control row passes on BOTH trees on purpose: it proves the driver answers
normally when nothing is wrong, so the red rows cannot be a broken driver.

WHAT WOULD MAKE THESE ASSERTIONS FAIL:
* the loop never asking the module (no reminder row reaches the provider);
* asking on every round (two reminder rows in one turn);
* asking a session that already has a list, a delegate, a plan-mode
  session, or a role whose allow-list cannot reach ``task_create``;
* asking after five calls (the threshold is MORE than five).
"""

from __future__ import annotations

import json
import types as _types
from pathlib import Path

import pytest

from delfin.agent import mcp_client as M

_PATCH = str(Path(__file__).resolve().parent.parent
             / "patches" / "api_client.task-reminder.patch")
_SENTINEL = "_loop_notes.task_reminder_note"


def _apply_unified(source: str, patch: str) -> str:
    """Apply a unified diff (single target file) in memory, strictly.

    Each hunk is anchored by searching FORWARD from its header position
    for the first line of its context/deletion block. A block that
    matches nowhere is an error: a silently misplaced hunk would test
    code that does not exist.
    """
    import re as _re
    lines = source.splitlines(keepends=True)
    hunks = []
    cur = None
    for ln in patch.splitlines(keepends=True):
        if ln.startswith("@@"):
            m = _re.match(r"@@ -(\d+)(?:,\d+)? \+(\d+)(?:,\d+)? @@", ln)
            assert m, f"unparseable hunk header {ln!r}"
            cur = {"old": int(m.group(1)), "body": []}
            hunks.append(cur)
        elif cur is not None and (ln.startswith("+") or ln.startswith("-")
                                  or ln.startswith(" ")
                                  or ln.rstrip("\n") == ""):
            cur["body"].append(ln)
    out = []
    pos = 0
    for h in hunks:
        body = h["body"]
        anchor = next((b[1:] for b in body if not b.startswith("+")), None)
        assert anchor is not None, "a hunk with only additions has no anchor"
        search = max(pos, h["old"] - 1)
        while search < len(lines) and lines[search] != anchor:
            search += 1
        assert search < len(lines), (
            f"patch hunk does not apply: no target line {anchor[:60]!r}")
        out.extend(lines[pos:search])
        pos = search
        i = 0
        while i < len(body):
            b = body[i]
            if b.startswith("+"):
                out.append(b[1:])
                i += 1
            elif b.startswith("-"):
                assert lines[pos] == b[1:], (
                    f"patch does not apply cleanly: {b[1:]!r} vs "
                    f"{lines[pos]!r}")
                pos += 1
                i += 1
            else:
                assert lines[pos] == b[1:], (
                    f"patch context mismatch: {b[1:]!r} vs {lines[pos]!r}")
                out.append(lines[pos])
                pos += 1
                i += 1
    out.extend(lines[pos:])
    return "".join(out)


def _load_loop():
    """The request-loop module, patched the way the lander will ship it."""
    import delfin
    real = Path(delfin.__file__).parent / "agent" / "api_client.py"
    source = real.read_text(encoding="utf-8")
    if _SENTINEL in source:
        # The land's world: the change is in the committed file.
        from delfin.agent import api_client as live
        return live
    patch_file = Path(_PATCH)
    if not patch_file.is_file():
        raise AssertionError(
            f"neither a patched delfin/agent/api_client.py nor {_PATCH} is "
            "present: the loop change cannot be tested. Apply the patch "
            "(the lander commits it as its own change) — a skip would hide "
            "that the product does not do this yet.")
    src = _apply_unified(source, patch_file.read_text(encoding="utf-8"))
    assert _SENTINEL in src, "the tracked patch no longer carries the change"
    mod = _types.ModuleType("delfin.agent.api_client")
    mod.__file__ = str(real)
    mod.__package__ = "delfin.agent"
    import sys as _sys
    _prev = _sys.modules.get("delfin.agent.api_client")
    _sys.modules["delfin.agent.api_client"] = mod
    try:
        exec(compile(src, str(real), "exec"), mod.__dict__)
    finally:
        if _prev is not None:
            _sys.modules["delfin.agent.api_client"] = _prev
        else:
            _sys.modules.pop("delfin.agent.api_client", None)
    return mod


_LOOP = {"mod": None}


def _loop():
    """The loop module, loaded once. On a tree without the change (and
    without the travelling patch) every row that calls this FAILS with the
    stated reason -- a failure that runs, not a collection error.
    """
    if _LOOP["mod"] is None:
        _LOOP["mod"] = _load_loop()
    return _LOOP["mod"]


# --- Fake OpenAI streaming primitives (same shape as the loop's other tests)

class _FnDelta:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _TCDelta:
    def __init__(self, index, id=None, name=None, arguments=None):
        self.index, self.id = index, id
        self.function = _FnDelta(name, arguments)


class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content, self.tool_calls = content, tool_calls


class _Choice:
    def __init__(self, delta, finish=None):
        self.delta, self.finish_reason = delta, finish


class _Usage:
    prompt_tokens = 5
    completion_tokens = 3


class _Chunk:
    def __init__(self, choices, usage=None):
        self.choices, self.usage = choices, usage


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


def _final(text="Done."):
    return _Stream([_Chunk([_Choice(_Delta(content=text), finish="stop")],
                           usage=_Usage())])


def _call(name, arguments, call_id):
    return _Stream([
        _Chunk([_Choice(_Delta(content=None, tool_calls=[
            _TCDelta(0, id=call_id, name=name,
                     arguments=json.dumps(arguments))]), finish="tool_calls")],
               usage=_Usage()),
    ])


def _read_call(call_id):
    """One streamed round emitting a distinct ``list_files`` call.

    The path is the CALL ID, not a constant: the loop counts rounds whose
    call names AND arguments are byte-identical as no progress and steers
    at the third, aborts at the fifth. Eight identical calls therefore
    never reach eight rounds — a fact about the loop, not about the
    reminder.
    """
    return _call("list_files", {"path": call_id}, call_id)


def _task_create_call(call_id="t0"):
    return _call("task_create", {"subject": "Split the sheet"}, call_id)


#: The marker the module's text carries. Asserting on this exact substring
#: is what makes the assertion able to fail: on the base the string is in
#: no request at all.
MARK = "Call task_create once per step"


def _reminders(request) -> list[str]:
    return [str(m.get("content")) for m in (request.get("messages") or [])
            if isinstance(m.get("content"), str)
            and MARK in m.get("content")]


@pytest.fixture(autouse=True)
def _no_state_leak(monkeypatch, tmp_path):
    from delfin.agent import agent_tasks
    agent_tasks._STORES.clear()
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    yield
    agent_tasks._STORES.clear()


@pytest.fixture
def workspace(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    return ws


def _client(monkeypatch, workspace, *, mode="default", role=""):
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    a = _loop()
    cl = a.create_client(backend="api", provider="ollama",
                         model="qwen2.5-coder:7b", cwd=str(workspace))
    cl.set_permissions(a.KitToolPermissions(
        workspace=workspace, mode=mode, task_session_id="sess-rem",
        agent_role=role))
    return cl


def _run(client, streams, prompt="do the work"):
    """Drive the real turn loop, recording every request the provider got."""
    seen = []

    def _create(**kwargs):
        # Shallow copy of the message list: the loop mutates one list for
        # the whole turn, so a request must be frozen at send time while
        # row IDENTITY survives -- "exactly once per turn" counts the one
        # row object, which reappears (carried in history) in later
        # requests without being re-added.
        snap = dict(kwargs)
        if isinstance(snap.get("messages"), list):
            snap["messages"] = list(snap["messages"])
        seen.append(snap)
        return streams[min(len(seen) - 1, len(streams) - 1)]

    client.client.chat.completions.create = _create
    events = list(client.stream_message(
        "sys", [{"role": "user", "content": prompt}], max_tokens=64))
    return seen, events


def test_six_calls_without_a_task_list_is_reminded_once(monkeypatch,
                                                        workspace):
    """Seven distinct read calls, no list: exactly one reminder row.

    The latch arms on the round whose call made the turn multi-step (the
    6th), so the FIRST request that must carry the row is request 7 — the
    request built after that round's tool results.
    """
    cl = _client(monkeypatch, workspace)
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests, events = _run(cl, streams)
    assert len(requests) >= 7, (
        "the scripted rounds never ran — the driver died early")
    per_request = [len(_reminders(r)) for r in requests]
    # Nothing before the round whose call made the turn multi-step; the
    # row is IN the next request the provider is sent.
    assert per_request[:6] == [0, 0, 0, 0, 0, 0], (
        f"a reminder reached an early request: {per_request}")
    assert per_request[6] == 1, (
        f"the request after the 6th call must carry the row: {per_request}")
    # ONCE: the row added after the 6th round rides on in history, but the
    # latch must never add a second row object. Identity, not wording.
    row_ids = {id(m) for r in requests for m in (r.get("messages") or [])
               if isinstance(m.get("content"), str)
               and MARK in m.get("content")}
    assert len(row_ids) == 1, (
        f"the reminder was added {len(row_ids)} times in one turn")


def test_the_reminder_names_the_tools_the_turn_used(monkeypatch, workspace):
    cl = _client(monkeypatch, workspace)
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests, _ = _run(cl, streams)
    rows = [t for r in requests for t in _reminders(r)]
    assert rows and "list_files" in rows[0], (
        "the reminder must name the step the turn is repeating")


def test_a_task_create_first_silences_the_reminder(monkeypatch, workspace):
    """The model answered the rule itself: nothing to remind about."""
    cl = _client(monkeypatch, workspace)
    streams = ([_task_create_call()]
               + [_read_call(f"c{i}") for i in range(6)] + [_final()])
    requests, _ = _run(cl, streams)
    assert sum(len(_reminders(r)) for r in requests) == 0


def test_an_open_task_silences_the_reminder(monkeypatch, workspace):
    """A session that already has a list to follow is not reminded."""
    from delfin.agent.agent_tasks import get_store
    get_store(workspace).create("Split the sheet", session_id="sess-rem")
    cl = _client(monkeypatch, workspace)
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests, _ = _run(cl, streams)
    assert sum(len(_reminders(r)) for r in requests) == 0


def test_plan_mode_silences_the_reminder(monkeypatch, workspace):
    """Creating a task is refused outright in plan mode: asking costs a round."""
    cl = _client(monkeypatch, workspace, mode="plan")
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests, _ = _run(cl, streams)
    assert sum(len(_reminders(r)) for r in requests) == 0


def test_a_role_that_cannot_reach_task_create_is_not_reminded(
        monkeypatch, workspace):
    """A role whose allow-list lacks task_create must not be told to call
    one — that is a refusal loop. Built from a role spec with a ``tools:``
    field naming only ``list_files``, so the denial comes from the
    product's own role rule and not from a hand-picked role name.
    """
    from delfin.agent import role_specs
    spec_dir = role_specs.state_root() / role_specs.SPEC_DIRNAME
    spec_dir.mkdir(parents=True, exist_ok=True)
    (spec_dir / "no_tasks.md").write_text(
        "---\nid: no_tasks\ntools: list_files\n---\n"
        "A role that may only list files.\n",
        encoding="utf-8")
    role_specs._CACHE.clear()
    try:
        cl = _client(monkeypatch, workspace, role="no_tasks")
        streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
        requests, _ = _run(cl, streams)
        assert sum(len(_reminders(r)) for r in requests) == 0
    finally:
        role_specs._CACHE.clear()


def test_a_delegate_is_not_reminded(monkeypatch, workspace):
    """A delegate's plan belongs to the parent that gave it the work."""
    cl = _client(monkeypatch, workspace)
    cl._permissions.subagent_depth = 1
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests, _ = _run(cl, streams)
    assert sum(len(_reminders(r)) for r in requests) == 0


def test_five_calls_is_not_yet_multi_step(monkeypatch, workspace):
    """The threshold is 'more than 5': five calls stay silent.

    Without this the threshold could be 1 and every one-shot turn would
    be reminded — the noise case that makes a reminder unread within a
    day.
    """
    cl = _client(monkeypatch, workspace)
    streams = [_read_call(f"c{i}") for i in range(5)] + [_final()]
    requests, _ = _run(cl, streams)
    assert sum(len(_reminders(r)) for r in requests) == 0


def test_the_next_turn_on_the_same_client_is_reminded_again(
        monkeypatch, workspace):
    """"Once per turn" means PER TURN, not once per client.

    A session whose first turn was a one-line question must still be
    reminded on its 30-call spreadsheet turn. The latch re-arms via the
    turn token the loop stamps at each turn's start. Without this the
    latch could key on the client alone and every session would earn one
    reminder for its whole life.
    """
    cl = _client(monkeypatch, workspace)
    streams = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    requests1, _ = _run(cl, streams)
    ids1 = {id(m) for r in requests1 for m in (r.get("messages") or [])
            if isinstance(m.get("content"), str) and MARK in m.get("content")}
    assert len(ids1) == 1, "turn 1 must add exactly one reminder row"
    requests2, _ = _run(cl, streams)
    per_request = [len(_reminders(r)) for r in requests2]
    assert per_request[:6] == [0, 0, 0, 0, 0, 0]
    assert per_request[6] == 1, (
        "the second turn was never reminded: the latch keys on the "
        "client, not on the turn")
    ids2 = {id(m) for r in requests2 for m in (r.get("messages") or [])
            if isinstance(m.get("content"), str) and MARK in m.get("content")}
    assert len(ids2 - ids1) == 1, (
        "turn 2 must add exactly ONE NEW row, not re-add turn 1's")


def test_a_short_answering_turn_is_untouched(monkeypatch, workspace):
    """CONTROL, green on BOTH trees: a turn that just answers sees no
    reminder row and no second request. Without this control the red
    rows above could be a broken driver rather than a missing behaviour.

    Driven on the LIVE module (unpatched on the branch too, until the
    lander applies the patch): the untouched path is identical on both
    trees, which is the point of a control.
    """
    from delfin.agent import api_client as live
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    cl = live.create_client(backend="api", provider="ollama",
                            model="qwen2.5-coder:7b", cwd=str(workspace))
    cl.set_permissions(live.KitToolPermissions(
        workspace=workspace, mode="default", task_session_id="sess-ctl"))
    requests, events = _run(cl, [_final("42")])
    assert len(requests) == 1
    assert not any(_reminders(r) for r in requests)


# ---------------------------------------------------------------------------
# The product entry point: the reminder is reached through ``chat -p``.
# ---------------------------------------------------------------------------

def test_chat_minus_p_hands_the_reminder_to_the_model(tmp_path, monkeypatch):
    """Seven calls in one `chat -p` turn -> the provider sees the reminder.

    ``cli.main(["chat", "-p", ...])`` builds the engine, the provider and
    the tool surface the way a user's run does. The seam is
    ``create_client`` as the ENGINE module looks it up; the client handed
    back is built by the patched loop module (the land's world builds it
    from the same name and the sentinel branch above makes that the live
    module), so what runs in the turn is the production generator with
    the change in it.
    """
    ws = tmp_path / "ws"
    ws.mkdir()
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    monkeypatch.setenv("DELFIN_HOME", str(tmp_path / "home"))
    monkeypatch.chdir(ws)

    from delfin.agent import cli as agent_cli
    from delfin.agent import engine as engine_mod
    from delfin.agent import model_capabilities as mc

    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())

    script = [_read_call(f"c{i}") for i in range(7)] + [_final()]
    seen: list[dict] = []
    made = {"client": None}

    real_create_client = engine_mod.create_client

    a = _loop()

    def _create_client(*a_, **k):
        try:
            cl = a.create_client(*a_, **k)
        except Exception:
            cl = real_create_client(*a_, **k)

        def _create(**kwargs):
            seen.append(kwargs)
            return script[min(len(seen) - 1, len(script) - 1)]

        cl.client.chat.completions.create = _create
        made["client"] = cl
        return cl

    monkeypatch.setattr(engine_mod, "create_client", _create_client)

    try:
        rc = agent_cli.main([
            "chat", "-p", "do the work",
            "--backend", "api", "--provider", "ollama",
            "--model", "qwen2.5-coder:7b", "--cwd", str(ws),
            "--mode", "solo", "--max-tokens", "64",
        ])
    except SystemExit as exc:  # a non-zero exit is a finding, not a skip
        rc = int(exc.code or 0)

    assert made["client"] is not None, "chat -p never built a client"
    assert rc == 0, f"chat -p exited {rc}"
    assert seen, "chat -p sent no request at all"
    text = "".join(str((m or {}).get("content") or "")
                   for r in seen for m in (r.get("messages") or []))
    assert MARK in text, (
        "the reminder never reached the provider through chat -p; the loop "
        "may be asking the module but the request it builds lacks the note")
