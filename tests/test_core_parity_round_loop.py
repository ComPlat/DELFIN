"""The agent round loop, pinned: what it sends, yields, dispatches and keeps.

WHY THIS FILE EXISTS

``delfin/agent/api_client.py`` (~39k lines) and ``delfin/agent/engine.py``
(~10k lines) hold the loop most defects of the past weeks sat in: deferred
tools that never joined the request, ledger anchors that moved on every
edit, guards keyed on raw arguments. The next waves cut that loop into a
provider adapter, a tool executor, a permission decision, context assembly
and a session -- small reversible extractions that must not change what the
loop does. An extraction without a behaviour record cannot be shown to have
preserved behaviour, and a test written afterwards can only agree with
whatever the extraction produced. So this file records the behaviour FIRST,
from the loop as it stands.

HOW EACH SCENARIO IS MEASURED

The real round loop runs: ``client.stream_message`` on a client the product
built (``api_client.create_client``), with ``chat.completions.create``
pointed at a script, using the helper harness of
``tests/test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path.py``
(so no network, no credential, and the endpoint gate is real but private).
Nothing inside the loop is patched: the recorder wraps the endpoint and the
executor and delegates to both, so a recorded tool call is a call the
product really dispatched.

Each scenario records one JSON document (``tests/core_parity_record.py``
says what is in it) and compares it with
``tests/fixtures/core_parity/<scenario>.json``. A difference fails, printing
a unified diff; ``DELFIN_UPDATE_GOLDEN=1`` rewrites the fixture, so a
deliberate change has to show the new fixture in its own diff.

``tests/test_core_parity_mutation.py`` proves those comparisons MOVE: it
drops one behaviour and shows exactly the matching snapshot go red.

WHAT WOULD MAKE EACH ASSERTION FAIL is named at the test that makes it. A
record that matched while the behaviour changed would be the one failure mode
of this file, so every scenario also asserts the ONE property it is named
for -- the property a future extraction is most likely to break.
"""

from __future__ import annotations

import json

from tests.core_parity_record import (
    compare, event_types, record_turn, tools_of)
from tests.core_parity_record import make_parity_client as _make_client
from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
    _Choice, _Chunk, _Delta, _Stream, _Usage)


class _Fn:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _Call:
    """One tool call as the SDK hands it to the loop (index/id/name/args).

    ``id_`` must be UNIQUE per call within a turn. A real endpoint numbers its
    calls, and the product pairs a tool row with its assistant row by this id
    -- ``in_turn_compaction._rounds`` keeps one index per id, so a script that
    reuses one id makes every round pair with the LAST assistant row and the
    between-rounds compaction declines to touch it. Measured: it fired 0
    times in 12 rounds until the ids were unique to the call.
    """

    def __init__(self, index, id_, name, arguments):
        self.index = index
        self.id = id_
        self.type = "function"
        self.function = _Fn(name, arguments)


class APITimeoutError(Exception):
    """Class-name transient, as the round loop's classifier reads it."""


class _Script:
    """The endpoint's replies for ONE scenario, and what arrived at it.

    A scenario states its steps in order and the object answers them::

        _Script().calls(("read_file", {"path": "a.txt"})).answer("read it")

    Three properties this class exists for, each measured:

    * every reply is a FRESH ``_Stream``. A ``_Stream`` is a one-shot
      iterable, so a script that hands out one object twice gives the second
      round an empty stream -- no tool call at all -- and the round
      disappears. The repeated-call guard then never counts a repeat.
    * call ids ascend WITHIN the scenario, so two calls of the same tool in
      two rounds are two ids (the product pairs rounds by id) and a fixture
      never depends on test ORDER. A counter shared between scenarios made
      ``deferred_join`` record a different id depending on what ran first.
    * a request past the script is answered with a plain ``stop`` reply, so
      an unpredicted extra round reaches the record as an extra request
      instead of raising inside the loop.
    """

    def __init__(self, *, on_call=None):
        self.steps: list[tuple] = []
        self.on_call = on_call
        self.serial = 0
        self.seen: list[dict] = []

    # -- the script ---------------------------------------------------------

    def calls(self, *calls, repeat: int = 1):
        """Issue tool calls; ``calls`` is ``(name, args_dict)`` pairs."""
        for _ in range(max(1, repeat)):
            made = []
            for name, args in calls:
                self.serial += 1
                made.append(_Call(0, f"call-{self.serial}", name,
                                  json.dumps(args)))
            self.steps.append(("calls", made))
        return self

    def answer(self, text="", finish="stop"):
        self.steps.append(("answer", text, finish))
        return self

    def fail(self, exc):
        self.steps.append(("fail", exc))
        return self

    # -- the endpoint -------------------------------------------------------

    def __call__(self, **kwargs):
        self.seen.append(kwargs)
        if self.on_call is not None:
            self.on_call(kwargs)
        if not self.steps:
            return _Stream([_Chunk([_Choice(_Delta(content="(unscripted)"),
                                            finish="stop")], usage=_Usage())])
        step = self.steps.pop(0)
        if step[0] == "fail":
            raise step[1]
        if step[0] == "calls":
            return _Stream([_Chunk([_Choice(_Delta(tool_calls=step[1]),
                                            finish="tool_calls")],
                                   usage=_Usage())])
        return _Stream([_Chunk([_Choice(_Delta(content=step[1]),
                                        finish=step[2])], usage=_Usage())])


# ---------------------------------------------------------------------------
# 1. plain answer
# ---------------------------------------------------------------------------

def test_a_plain_answer_is_one_request_and_one_text_event(monkeypatch, tmp_path):
    """Fails if the loop starts sending a second request for an answer that
    called no tool, stops advertising tools, or reorders the events a
    renderer walks."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    client.client.chat.completions.create = _Script().answer("hello there")

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)
    compare("plain_answer", record)

    assert len(record["requests"]) == 1, "an answer costs exactly one request"
    assert "text_delta" in event_types(record)
    assert record["dispatches"] == []


# ---------------------------------------------------------------------------
# 2. tool round
# ---------------------------------------------------------------------------

def test_a_tool_round_feeds_its_result_back_in_the_next_request(
        monkeypatch, tmp_path):
    """Fails if the tool row stops being appended to the request that
    follows, or the call stops reaching the executor."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    (client._permissions.workspace / "a.txt").write_text("hello\n")
    client.client.chat.completions.create = (
        _Script().calls(("read_file", {"path": "a.txt"})).answer("read it"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "read a.txt"}],
                         workspace=client._permissions.workspace)
    compare("tool_round", record)

    assert len(record["requests"]) == 2, "one round per tool answer"
    assert record["requests"][1]["roles"][-1] == "tool", (
        "the second request must carry the tool result as a tool row")
    assert [d["name"] for d in record["dispatches"]] == ["read_file"]
    assert record["dispatches"][0]["refused"] is False


# ---------------------------------------------------------------------------
# 3. a deferred tool described, then offered
# ---------------------------------------------------------------------------

COLD = "schedule_wakeup"


def test_a_described_tool_joins_the_next_request(monkeypatch, tmp_path):
    """The deferred-tool join (``described_tool_names`` -> the next request's
    ``tools``). Fails if a tool the model just fetched a schema for does not
    appear in the very next request -- the field defect this guard exists
    for: a vLLM-served model can only call what ``tools`` lists."""
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path,
                                     model="deepseek-v4-flash")
    monkeypatch.setattr(ac._doc_executor, "_ensure_loaded", lambda: True)
    client.client.chat.completions.create = (
        _Script().calls(("describe_native_tool", {"name": COLD})).answer("done"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "remind me"}],
                         workspace=client._permissions.workspace)
    compare("deferred_join", record)

    assert COLD not in tools_of(record, 0), (
        "the premise: the cold tool is not in the first request's surface")
    assert COLD in tools_of(record, 1), (
        "the tool the model just described must be callable in the next "
        "request; without it the model cannot use what it fetched")


# ---------------------------------------------------------------------------
# 4/5. the repeated-call guard
# ---------------------------------------------------------------------------

def test_a_repeated_call_is_steered_then_stopped(monkeypatch, tmp_path):
    """Fails if the identical-round guard stops steering, stops stopping, or
    the stop stops carrying ``no_progress_loop``. The guard writes a steer
    row into the conversation at three identical rounds and ends the turn at
    five, so the record shows both the steer and the stop the terminal and
    the dashboard read."""
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac, "_resolve_max_tool_rounds", lambda *a, **k: 12)
    (client._permissions.workspace / "a.txt").write_text("hello\n")
    client.client.chat.completions.create = (
        _Script().calls(("read_file", {"path": "a.txt"}), repeat=8)
        .answer("gave up"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "read it"}],
                         workspace=client._permissions.workspace)
    compare("repeated_call", record)

    stops = [e["stop_reason"] for e in record["events"]
             if e["type"] == "message_delta"]
    assert stops and stops[-1] == "no_progress_loop", (
        "the guard's stop is what the terminal and the dashboard read; "
        f"got {stops}")
    steers = [r for req in record["requests"] for r in req["rows"]
              if "IDENTICAL tool call" in r["text"]]
    assert steers, "the guard must steer before it stops"
    assert len(record["requests"]) < 9, (
        "the guard ends the turn instead of burning the round ceiling")


# ---------------------------------------------------------------------------
# 6/7. the endpoint fails
# ---------------------------------------------------------------------------

def test_a_transient_endpoint_error_is_retried_once(monkeypatch, tmp_path):
    """Fails if a transient failure stops being retried, or the retry stops
    being announced. The backoff sleep is replaced so the recorded wall time
    is the loop's own; the sleep is not what this scenario measures."""
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac.time, "sleep", lambda *a, **k: None)
    client.client.chat.completions.create = (
        _Script().fail(APITimeoutError("upstream timed out"))
        .answer("second try"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)
    compare("endpoint_retry", record)

    assert len(record["requests"]) == 2, "one retry, then the answer"
    assert "text_delta" in event_types(record)
    assert record["error"] == ""


def test_an_exhausted_retry_reaches_the_caller_as_an_error(monkeypatch, tmp_path):
    """Fails if the ladder swallows the failure instead of re-raising it, or
    emits a normal end-of-turn after it. Nothing may look like an answer."""
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac.time, "sleep", lambda *a, **k: None)
    # Past the ladder, every attempt fails the same way.
    client.client.chat.completions.create = (
        _Script().fail(APITimeoutError("upstream timed out")).fail(
            APITimeoutError("upstream timed out")).fail(
                APITimeoutError("upstream timed out")).fail(
                    APITimeoutError("upstream timed out")).fail(
                        APITimeoutError("upstream timed out")).fail(
                            APITimeoutError("upstream timed out")))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)
    compare("endpoint_exhausted", record)

    assert record["error"], "the failure must reach the caller"
    assert "message_delta" not in event_types(record), (
        "a turn that failed must not end with the normal end-of-turn event")


# ---------------------------------------------------------------------------
# 8. max_tokens: the answer is cut
# ---------------------------------------------------------------------------

def test_an_answer_cut_at_the_output_limit_is_continued(monkeypatch, tmp_path):
    """Fails if ``finish_reason="length"`` stops producing the continuation
    request, or that request stops saying what it is. A cut answer that is
    not followed up reads to the user as a finished one."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    client.client.chat.completions.create = (
        _Script().answer("the first half", finish="length").answer("the rest"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)
    compare("max_tokens", record)

    assert len(record["requests"]) == 2, "a cut answer is continued once"
    closing = record["requests"][1]["rows"][-1]
    assert "[Continue]" in closing["text"], (
        "the continuation request must say why it is being made")


# ---------------------------------------------------------------------------
# 9. an empty turn
# ---------------------------------------------------------------------------

def test_an_empty_reply_is_re_asked_once_and_never_becomes_text(
        monkeypatch, tmp_path):
    """Fails if a streamed reply with no text and no tool call is reported as
    an answer, or the loop stops re-asking it.

    What it MEASURED, and what this test says because of it: the loop does
    not simply end on an empty round. It re-issues the identical request ONCE
    (measured 2026-09-07 on a served model whose stream channel came back
    empty while the same request non-streamed answered), and only then ends.
    So two requests is the recorded behaviour -- and the scenario asserts
    that, not one request. An empty answer must never become a
    ``text_delta``.
    """
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    client.client.chat.completions.create = _Script().answer("").answer("")

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "go"}],
                         workspace=client._permissions.workspace)
    compare("empty_turn", record)

    assert len(record["requests"]) == 2, (
        "an empty streamed round is re-asked once (measured behaviour)")
    assert record["error"] == "", "an empty reply is not a failure"
    assert "text_delta" not in event_types(record), (
        "nothing was said, so no text event may claim otherwise")


# ---------------------------------------------------------------------------
# 10. a tool the session excluded
# ---------------------------------------------------------------------------

def test_a_tool_the_session_excluded_is_refused_when_called(
        monkeypatch, tmp_path):
    """Fails if an excluded tool runs anyway (advertising-as-security), or
    the refusal stops reaching the model as an error row."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    client.narrow_tool_surface(allowed=[], denied=["list_files"])
    client.client.chat.completions.create = (
        _Script().calls(("list_files", {"pattern": "*.txt"})).answer("fine"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "list"}],
                         workspace=client._permissions.workspace)
    compare("permission_denial", record)

    assert [d["refused"] for d in record["dispatches"]] == [True], (
        "the excluded tool is dispatched (so the refusal is the product's, "
        "not the recorder's) and must come back refused")


# ---------------------------------------------------------------------------
# 11. an approval the person did not give
# ---------------------------------------------------------------------------

def test_a_write_nobody_approved_is_refused_and_the_file_is_not_written(
        monkeypatch, tmp_path):
    """Fails if an unapproved write lands anyway, or the refusal stops
    reaching the model. The file's ABSENCE is what makes this a product
    assertion and not just a recorded string."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    client._permissions.confirm_callback = lambda *a, **k: False
    workspace = client._permissions.workspace
    client.client.chat.completions.create = (
        _Script().calls(("write_file", {"path": "out.txt", "content": "hi"}))
        .answer("understood"))

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "write it"}],
                         workspace=workspace)
    compare("approval_denied", record)

    assert not (workspace / "out.txt").exists(), (
        "a denied write must not reach the disk")
    assert [d["refused"] for d in record["dispatches"]] == [True]


# ---------------------------------------------------------------------------
# 12. a secret in a tool result
# ---------------------------------------------------------------------------

#: A shape ``output_guard`` redacts (an AWS access key). Not a credential:
#: the last 16 characters make it the documented pattern and nothing else.
_SECRET = "AKIA" + "ABCDEFGHIJKLMNOP"


def test_a_secret_in_a_tool_result_never_reaches_the_next_request(
        monkeypatch, tmp_path):
    """Fails if a credential read by a tool travels into the next request --
    the transcript, every later request and every bundled bug report."""
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    (client._permissions.workspace / "creds.txt").write_text(
        f"aws_key = {_SECRET}\n", encoding="utf-8")
    arrived: list[str] = []

    script = (_Script(on_call=lambda kw: arrived.append(
        json.dumps(kw, ensure_ascii=False, default=str)))
        .calls(("read_file", {"path": "creds.txt"})).answer("read"))
    client.client.chat.completions.create = script

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "read creds"}],
                         workspace=client._permissions.workspace)
    compare("secret_scrubbed", record)

    assert len(arrived) == 2
    assert _SECRET not in arrived[1], (
        "the credential was read in round 1 and must not be in round 2")
    assert "[redacted:" in arrived[1], "the redaction must be visible"


# ---------------------------------------------------------------------------
# 13. compaction between rounds
# ---------------------------------------------------------------------------

def test_a_long_turn_compacts_older_rounds_between_requests(
        monkeypatch, tmp_path):
    """Fails if the between-rounds compaction stops firing, or stops leaving
    the summary row the model reads.

    It replaces OLDER rounds with a deterministic summary once the accumulated
    tool output is over budget. ``_elide_old_tool_results`` runs first and
    keeps the newest 8 results verbatim, so the scenario needs more rounds
    than that; each reads a DIFFERENT file, because identical calls are what
    the repeated-call guard ends the turn for and a turn the guard stopped
    would never reach the compaction this test is about.
    """
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path)
    monkeypatch.setattr(ac, "_resolve_max_tool_rounds", lambda *a, **k: 40)
    # A tool budget under what the elision can keep, so the elision alone
    # cannot bring the turn under it. Set through the product's own resolver,
    # so the value the loop reads is the value a smaller model produces.
    monkeypatch.setattr(ac, "_tool_context_char_budget", lambda *a, **k: 4000)
    # ...and a per-result cap that does not shrink them below that budget.
    monkeypatch.setattr(ac, "_resolve_tool_result_cap", lambda *a, **k: 20000)
    workspace = client._permissions.workspace
    script = _Script()
    for i in range(12):
        name = f"big{i}.txt"
        (workspace / name).write_text(f"file {i}\n" + "x" * 3000,
                                      encoding="utf-8")
        script.calls(("read_file", {"path": name}))
    script.answer("done")
    client.client.chat.completions.create = script

    record = record_turn(client=client, system="sys",
                         messages=[{"role": "user", "content": "read them"}],
                         workspace=workspace)
    compare("compaction", record)

    compacted = [r for req in record["requests"] for r in req["rows"]
                 if "compacted" in r["text"].lower()
                 or "summarised" in r["text"].lower()]
    assert compacted, (
        "the between-rounds compaction must leave its summary row in the "
        "conversation, or the model loses what it already read")
