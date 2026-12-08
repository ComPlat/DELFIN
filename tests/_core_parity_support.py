"""Drive DELFIN's real round loop with a scripted endpoint, and snapshot it.

This module is the harness the ``tests/test_core_parity_*.py`` files share.
It is not a test file: it holds no test functions, so pytest collects nothing
from it.

What is REAL and what is scripted
---------------------------------
The turn runs through the product's own entry point,
``delfin.agent.cli.main(["-p", <prompt>, ...])``: the real argument parsing,
the real ``_build_engine``, the real ``AgentEngine.stream_response``, the real
``OpenAIClient.stream_message`` round loop, the real tool dispatch
(``DocToolExecutor.execute``) and the real ``session_store.save_session``.
Only the HTTP transport is replaced -- ``client.client.chat.completions.create``
returns scripted stream chunks -- because no test may contact a model, and the
availability questions a host would answer (which model, which MCP servers)
are stubbed the way ``tests/test_every_entry_path_takes_one_turn_budget.py``
stubs them.

Why a snapshot rather than assertions on individual fields
---------------------------------------------------------
The package this harness belongs to extracts the agent loop (provider adapter,
tool execution, permission decision, context assembly, session) out of two
files that are 1.9 MB and 0.5 MB. An extraction is only safe if the behaviour
before and after is comparable, and "comparable" needs to be recorded, not
remembered. So one scenario = one JSON fixture holding the four observable
surfaces of the loop, and a deliberate behaviour change must change the
fixture in the same commit (``DELFIN_UPDATE_GOLDEN=1``), which puts the change
in the diff a reviewer reads.

The four surfaces, and why each is one
--------------------------------------
``requests``  Every request the loop sent, in order: ``messages``, the ``tools``
              array (names AND full schemas), and the other kwargs. This is the
              provider adapter's entire output, so a changed prompt, a changed
              tool surface, a dropped deferred-tool join or a changed output
              ceiling all show up here.
``events``    Every ``StreamEvent`` the real client yielded, as type plus a
              short projection. The loop's decisions are visible as the events
              it emits: a retry notice, the repeated-call stop, ``message_delta``.
``tool_calls`` Every call that reached the real dispatch, with the scripted
              name/arguments and whether the result was an error. An assertion
              on a tool name alone would pass while every call answered
              "Unknown tool"; this records the verdict too.
``session``   The rows the real ``session_store.save_session`` wrote, read back
              off disk: role and content, with the harness rows marked.

Determinism
-----------
Two turns of the same code in two different temp directories must produce the
same bytes, or the fixture is not a snapshot of DELFIN's behaviour but of the
machine and the moment. Three things had to be neutralised, each measured:

* **The provider profile is live learning state.** The system prompt carries
  ``Provider: ollama (N cycles)`` and the per-mode success rate, and a turn
  increments N -- so the SECOND turn of the same code differed from the first
  (48,374 chars both times, not equal). Each run therefore starts from a fresh
  copy of the shipped profile with no local overlay.
* **The absolute workspace path is in the prompt** (``--- Session Environment
  --- cwd: ...``). Paths are replaced with ``<WS>``/``<HOME>``/``<STATE>``
  before the snapshot is written.
* **Wall-clock and identity.** Timestamps, session ids and the ``waiting``
  tick are not part of a behaviour contract; the event projection keeps only
  what the loop DECIDES and drops the rest, and every scenario declares its
  own exclusions in the fixture rather than letting a non-deterministic field
  through silently.
"""

from __future__ import annotations

import io
import json
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Any

# ``core_parity_cli`` (not ``core_parity``): these snapshots are taken through
# the CLI entry point and have their own schema; the loop-level records of
# tests/test_core_parity_round_loop.py live beside them in ``core_parity``.
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "core_parity_cli"

#: The shopped-in profile file. Copied per run, so a turn's own increment of
#: ``total_cycles`` cannot change what the next run's prompt says.
_SHIPPED_PROFILES = (Path(__file__).resolve().parent.parent
                     / "delfin" / "agent" / "learned_profiles.json")

#: Events whose payload is decided by the loop and therefore pinned.
#: ``waiting`` is deliberately absent: it is a tick emitted on a wall-clock
#: interval, so its COUNT depends on how fast this machine ran, not on what
#: DELFIN decided. The fixture records that exclusion under ``excluded``.
_PINNED_EVENTS = frozenset({
    "text_delta", "notice", "tool_use", "tool_result", "permission_denied",
    "message_start", "message_delta", "round_usage", "thinking_delta",
    "session_init",
})
_WALLCLOCK_EVENTS = frozenset({"waiting"})

#: How much of a payload a snapshot keeps. Long enough to identify what the
#: loop said, short enough that the fixture stays reviewable.
_TEXT_CAP = 240
_OUTPUT_CAP = 240

#: Credential shapes, assembled here so this file does not itself carry the
#: literals ``scripts/secret_guard.py`` forbids in a tracked file.
_CREDENTIAL_SHAPES = (
    (re.compile("AKIA" + "[0-9A-Z]{16}"), "[masked:aws-access-key]"),
    (re.compile("sk-" + "[A-Za-z0-9_-]{20,}"), "[masked:provider-api-key]"),
    (re.compile("ghp_" + "[A-Za-z0-9]{36,}"), "[masked:github-token]"),
)


def _mask_credentials(text: str) -> str:
    """``text`` with every credential shape replaced by a named mask."""
    for pattern, mask in _CREDENTIAL_SHAPES:
        text = pattern.sub(mask, text)
    return text


# ---------------------------------------------------------------------------
# Scripted endpoint
# ---------------------------------------------------------------------------

class Fn:
    def __init__(self, name: str, arguments: str):
        self.name = name
        self.arguments = arguments


class Call:
    """One tool call a scripted round returns."""

    def __init__(self, index: int, id_: str, name: str, arguments: Any):
        self.index = index
        self.id = id_
        self.type = "function"
        self.function = Fn(name, arguments if isinstance(arguments, str)
                           else json.dumps(arguments, sort_keys=True))


class _Delta:
    def __init__(self, content=None, tool_calls=None, reasoning=None):
        self.content = content
        self.tool_calls = tool_calls
        self.reasoning_content = reasoning


class _Choice:
    def __init__(self, delta, finish=None):
        self.index = 0
        self.delta = delta
        self.finish_reason = finish


class _Usage:
    prompt_tokens = 5
    completion_tokens = 3


class _Chunk:
    def __init__(self, choices, usage=None):
        self.choices = choices
        self.usage = usage


class Stream:
    """An iterable with a real ``close()``, as the endpoint's stream has."""

    def __init__(self, chunks):
        self._chunks = list(chunks)
        self.closed = False

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        self.closed = True


def answer(text: str) -> Stream:
    """One round that answers and calls nothing."""
    return Stream([_Chunk([_Choice(_Delta(content=text), "stop")], _Usage())])


def tool_round(calls: list[Call], *, content: str = "") -> Stream:
    """One round that calls tools."""
    return Stream([_Chunk([_Choice(
        _Delta(content=content or None, tool_calls=calls), "tool_calls")],
        _Usage())])


def empty_round() -> Stream:
    """A round with an empty content channel and no tool call."""
    return Stream([_Chunk([_Choice(_Delta(content=None), "stop")], _Usage())])


class _Msg:
    """One non-streamed completion, the shape ``_absorb_non_streaming`` reads."""

    def __init__(self, content=None):
        self.choices = [_NonStreamChoice(content)]
        self.usage = _Usage()


class _NonStreamChoice:
    def __init__(self, content):
        self.message = _NonStreamMessage(content)
        self.finish_reason = "stop"


class _NonStreamMessage:
    def __init__(self, content):
        self.content = content
        self.tool_calls = None
        self.reasoning_content = None


def whole_answer(text: str) -> _Msg:
    """One non-streamed answer.

    The empty-round path re-issues its retry with ``stream=False``
    (api_client.py:36839), so a scenario that answers the re-ask has to supply
    the shape that path reads, not a stream.
    """
    return _Msg(text)


class APITimeoutError(Exception):
    """Stands in for a transient transport failure.

    The name matters: ``_is_transient_api_error`` (api_client.py:33940) decides
    by class name against ``_TRANSIENT_NAME_HINTS`` (api_client.py:33871), so a
    stand-in called anything else would be a deterministic failure and the retry
    path under test would never run.
    """


# ---------------------------------------------------------------------------
# Availability questions a host would answer
# ---------------------------------------------------------------------------

class _EmptyRegistry:
    def discover_all(self):
        return []

    def discover_resources(self):
        return []

    def discover_prompts(self):
        return []


class Run:
    """One driven turn: the scripted endpoint, the record, and the engine."""

    def __init__(self, brain, engine, record, root, home, workspace, state):
        self.brain = brain
        self.engine = engine
        self.record = record
        self.root = root
        self.home = home
        self.workspace = workspace
        self.state = state
        self.returncode = None
        self.stdout = ""
        self.stderr = ""
        self.system_prompt = ""
        #: digest -> the distinct tool surface it names, so a six-round scenario
        #: does not store the same 20 kB schema block six times.
        self.tool_surfaces: dict = {}

    # -- what the person reads ---------------------------------------------
    def answer_text(self) -> str:
        """Every ``text_delta`` the loop yielded, untruncated.

        The snapshot truncates each event's text for readability; an assertion
        about a SENTENCE must not be limited by that cap, or a guard's closing
        advice falls outside it and the test says "no answer text" about text
        that is there.
        """
        return "".join(self.record.get("answer_text") or [])

    # -- the snapshot ------------------------------------------------------
    def snapshot(self, name: str, **extra) -> dict:
        """The four surfaces, normalised so two runs compare byte for byte.

        The system prompt is 48 kB and every scenario sends one -- seven copies
        of it would be 340 kB of fixture that a reviewer scrolls past. So each
        scenario records the prompt's ``sha256`` and its LENGTH, and the text
        itself is compared against ONE canonical fixture (``system_prompt``),
        which the suite always writes and checks. A changed prompt therefore
        still goes red, in the one place where the change can be read.
        """
        requests = [_clean_request(r, self) for r in self.record["requests"]]
        prompt = ""
        for req in requests:
            for msg in req["messages"]:
                if msg.get("role") == "system":
                    prompt = str(msg.get("content") or "")
                    break
            if prompt:
                break
            # A re-ask carries no system row; fall through to the next request.
        for req in requests:
            for msg in req["messages"]:
                if msg.get("role") == "system":
                    msg["content"] = "<SYSTEM-PROMPT: system_prompt.json>"
        doc = {
            "scenario": name,
            "returncode": self.returncode,
            "system_prompt_sha256": _digest(prompt),
            "system_prompt_chars": len(prompt),
            "requests": requests,
            "tool_surfaces": self.tool_surfaces,
            "events": _clean_events(self.record["events"]),
            "tool_calls": self.record["tool_calls"],
            "session": _session_rows(self),
        }
        self.system_prompt = prompt
        doc.update(extra)
        doc["excluded"] = {
            "events": sorted(_WALLCLOCK_EVENTS),
            "why": ("the waiting tick is emitted on a wall-clock interval, so "
                    "its count depends on how fast this machine ran; it is not "
                    "a decision the loop made"),
        }
        return doc


def _digest(text: str) -> str:
    """The sha256 of a text, so a change to it is visible without storing it."""
    import hashlib
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _clean_request(req: dict, run: Run) -> dict:
    """One request, with the machine's identity replaced by tokens.

    The ``tools`` array is 20 kB and a six-round scenario sends the same one
    five times. So each DISTINCT surface is recorded once, by digest, in the
    snapshot's ``tool_surfaces``, and each request names the digest it sent --
    which is exactly the fact a deferred-tool join changes. A test that needs
    the schemas reads them from ``tool_surfaces``.
    """
    tools = _scrub(req.get("tools") or [], run)
    out = {
        "model": req.get("model"),
        "stream": req.get("stream"),
        "stream_options": req.get("stream_options"),
        "max_tokens": req.get("max_tokens"),
        "messages": _scrub(req.get("messages") or [], run),
        "tools_sha256": _digest(json.dumps(tools, sort_keys=True)),
        "tool_count": len(tools),
    }
    run.tool_surfaces.setdefault(out["tools_sha256"], tools)
    # Every other kwarg is carried verbatim: a new one is a change to the
    # provider adapter's contract and belongs in the diff.
    for key in sorted(req):
        if key not in out and key != "tools":
            out[key] = _scrub(req[key], run)
    return out


#: DELFIN stamps a nonce on every fence it writes around untrusted text
#: (``<src: ...; fence: 6bf31c44e1ef1a8c]``), so a second process -- and a
#: second run -- carries a different one. Measured: two runs of the same code
#: produced prompts of IDENTICAL length differing in exactly 32 characters,
#: all inside two fence ids, because the nonce is random per process. It is a
#: nonce, not a decision, so the snapshot replaces it. The pattern is fixed to
#: the shape the fence actually writes so it cannot eat a hex string of other
#: provenance.
_FENCE_NONCE = re.compile(r"(fence:\s*)([0-9a-f]{16})")


_CPU_GRANT = re.compile(r"(This session may use )\d+( CPU\(s\))")


def _scrub(value: Any, run: Run) -> Any:
    """Replace this run's identity -- paths and nonces -- with stable tokens."""
    if isinstance(value, str):
        text = value
        for path, token in ((str(run.state), "<STATE>"),
                            (str(run.home), "<HOME>"),
                            (str(run.workspace), "<WS>"),
                            (str(run.root), "<ROOT>")):
            text = text.replace(path, token)
        # The CPU grant is a fact of the machine the suite runs on (384 here,
        # 4 on a CI runner): a snapshot pins the line, not the number.
        text = _CPU_GRANT.sub(r"\1<CPUS>\2", text)
        return _FENCE_NONCE.sub(r"\1<FENCE>", text)
    if isinstance(value, list):
        return [_scrub(v, run) for v in value]
    if isinstance(value, dict):
        return {k: _scrub(v, run) for k, v in value.items()}
    return value


def _clean_events(events: list[dict]) -> list[dict]:
    return [e for e in events if e.get("type") in _PINNED_EVENTS]


def _session_rows(run: Run) -> list[dict]:
    """The rows the real save wrote, read back off disk."""
    rows = []
    for row in run.record.get("session_rows") or []:
        content = _scrub(str(row.get("content") or ""), run)
        rows.append({"role": row.get("role"), "content": content[:_TEXT_CAP]})
    return rows


# ---------------------------------------------------------------------------
# Recording
# ---------------------------------------------------------------------------

def _pristine(owner, name):
    """The undecorated original of ``owner.name``, however often it was wrapped.

    Each wrapper this module installs records the function it replaced on
    itself (``_parity_original``). Reading THROUGH those marks means two runs
    in one test cannot end up in a wrapper that calls a wrapper that calls the
    product -- which doubled the recorded events and made the snapshot depend
    on how many turns the test had already driven.
    """
    func = getattr(owner, name)
    seen = set()
    while id(func) not in seen:
        seen.add(id(func))
        original = getattr(func, "_parity_original", None)
        if original is None:
            return func
        func = original
    return func        # a cycle: give up rather than loop


def _install_probes(record):
    """Record what reaches the real dispatch, without changing it.

    Wraps ``_DocToolExecutor.execute`` — the one door every tool call of the
    round loop enters — and ``session_store.save_session``, so the record is
    the product's own calls, not the harness's guess about them. The pristine
    class methods are read from the class, never from the module attribute, so
    a second run in the same test cannot wrap the first run's wrapper.
    """
    from delfin.agent import api_client as AC
    from delfin.agent import session_store as SS

    real_execute = _pristine(AC._DocToolExecutor, "execute")

    def _execute(self, name, arguments, *a, **k):
        result = real_execute(self, name, arguments, *a, **k)
        try:
            verdict = "error" if '"error"' in str(result)[:400] else "ok"
        except Exception:
            verdict = "unknown"
        record["tool_calls"].append({
            "name": name,
            "arguments": _plain_json(arguments),
            "verdict": verdict,
            # The RAW result the tool returned, before the loop scrubs it --
            # that is the point of the secret scenario. A snapshot is a
            # committed file, so a credential shape in it would be a secret
            # the guard has to stop: the credential is masked on the way into
            # the snapshot only, and the scenario asserts on the live value.
            "result_head": _mask_credentials(str(result))[:_OUTPUT_CAP],
        })
        return result

    _execute._parity_original = real_execute
    AC._DocToolExecutor.execute = _execute

    real_save = _pristine(SS, "save_session")

    def _save(*a, **k):
        # ``save_session`` is keyword-only in the product
        # (session_store.py:1343), so the rows are read from ``k`` alone; a
        # positional fallback would be a guess about a signature that has
        # none.
        rows = k.get("chat_messages") or []
        record["saved"] = True
        record["session_rows"] = [dict(r) for r in rows]
        return real_save(*a, **k)

    SS.save_session = _save
    return lambda: (setattr(AC._DocToolExecutor, "execute", real_execute),
                    setattr(SS, "save_session", real_save))


def _plain_json(value) -> Any:
    try:
        json.dumps(value)
        return value
    except (TypeError, ValueError):
        return repr(value)


# ---------------------------------------------------------------------------
# Driving one turn
# ---------------------------------------------------------------------------

def drive(monkeypatch, tmp_path, *, name: str, brain, argv=(), prompt="do the task",
          workspace_files: dict[str, str] | None = None) -> Run:
    """Run one real turn through ``cli.main`` and return what it did.

    ``brain`` is the scripted endpoint: a callable taking the request kwargs and
    returning a :class:`Stream`, an exception to raise, or a list of those tried
    in order (a list is consumed one call per round).
    """
    root = tmp_path / "root"
    home, workspace, state = root / "home", root / "ws", root / "state"
    for d in (home, workspace, state):
        d.mkdir(parents=True)
    for rel, text in (workspace_files or {"notes.md": "# notes\nhello\n"}).items():
        target = workspace / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)

    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    # A fresh copy of the profile per run: a turn increments total_cycles, and
    # the prompt prints it, so the same code would otherwise differ per run.
    from delfin.agent import provider_profile as PP
    pinned = home / "learned_profiles.json"
    shutil.copyfile(_SHIPPED_PROFILES, pinned)
    monkeypatch.setattr(PP, "_DEFAULT_PATH", pinned)
    monkeypatch.setattr(PP, "_LOCAL_STATE_PATH",
                        home / "learned_profiles.local.json")

    from delfin.agent import mcp_client as MCP
    from delfin.agent import model_capabilities as MC
    monkeypatch.setattr(
        MC, "resolve",
        lambda *a, **k: MC.ModelCapabilities(
            model="m", provider="ollama", context_window=200_000,
            supports_tools=True))
    monkeypatch.setattr(MCP, "get_registry", lambda *a, **k: _EmptyRegistry())

    from delfin.agent import api_client as AC
    from delfin.agent import cli as agent_cli
    monkeypatch.setattr(AC.time, "sleep", lambda *a, **k: None)
    # The CLI's turn builds the product client, so the same host trust-store
    # pointer that stops the in-process scenarios would stop this one. Dropped
    # here for the same reason: every endpoint here is scripted, no socket is
    # opened. Measured with SSL_CERT_FILE naming a missing bundle: 8 failed.
    from tests.core_parity_record import neutralise_host_trust_store
    neutralise_host_trust_store(monkeypatch)
    # The retry budget is read from the environment AT IMPORT TIME
    # (api_client.py:33575), so whatever it was when the module first loaded
    # decides how many retries the notice prints -- ``retrying 1/3`` or
    # ``retrying 1/7``. The suite's conftest sets 3 after import, so my first
    # run recorded 7 and a later run recorded 3: the snapshot depended on
    # IMPORT ORDER, not on behaviour. Pinned here, explicitly, so the fixture
    # holds a number this harness chose.
    monkeypatch.setattr(AC, "_STREAM_RETRY_MAX", 3)

    record: dict = {"requests": [], "events": [], "tool_calls": [],
                    "session_rows": [], "saved": False}
    restore = _install_probes(record)

    replies = list(brain) if isinstance(brain, (list, tuple)) else [brain]

    def _next_reply():
        """One round's reply: a list is consumed, a callable is asked.

        A callable brain is a SCENARIO ("the model does this every round,"),
        not a reply: it is called once per request, so a repeating scenario
        such as the five-identical-round guard does not need a guessed number
        of copies in a list.
        """
        if callable(brain) and not isinstance(brain, (list, tuple, Stream, _Msg)):
            return brain()
        if isinstance(replies, list) and len(replies) > 1:
            return replies.pop(0)
        return replies[0] if replies else answer("")

    # The PRISTINE builder: a previous ``drive`` in the same test left its
    # wrapper installed, and ``agent_cli._build_engine`` would then be that
    # wrapper -- so run B would drive run A's engine, both records would
    # collect the same events, and the snapshot would depend on how many turns
    # the test had already driven.
    real_build = _pristine(agent_cli, "_build_engine")
    built: dict = {}

    def _build(args):
        engine = real_build(args)

        def _create(**kwargs):
            record["requests"].append(dict(kwargs))
            step = _next_reply()
            if isinstance(step, BaseException):
                raise step
            return step
        engine.client.client.chat.completions.create = _create
        # The events are recorded at the boundary the engine consumes: this is
        # exactly what the round loop yielded, in order, for this turn.
        real_stream = engine.client.stream_message

        def _stream(*a, **k):
            for event in real_stream(*a, **k):
                # The FULL text is kept on the record so a test can assert on a
                # sentence that falls past the snapshot's display cap; the
                # snapshot itself truncates (``_clean_events``), so the fixture
                # stays reviewable without making an assertion miss the tail.
                text = str(getattr(event, "text", "") or "")
                record.setdefault("event_text", []).append(text)
                if getattr(event, "type", "") == "text_delta":
                    record.setdefault("answer_text", []).append(text)
                record["events"].append({
                    "type": getattr(event, "type", ""),
                    "text": text[:_TEXT_CAP],
                    "tool_name": getattr(event, "tool_name", "") or "",
                    "stop_reason": getattr(event, "stop_reason", None),
                    "tool_output": str(
                        getattr(event, "tool_output", "") or "")[:_OUTPUT_CAP],
                    "output_truncated": bool(getattr(
                        event, "output_truncated", False)),
                })
                yield event
        engine.client.stream_message = _stream
        built["engine"] = engine
        return engine

    _build._parity_original = real_build
    monkeypatch.setattr(agent_cli, "_build_engine", _build)

    stdin = io.StringIO("")
    stdin.isatty = lambda: False        # type: ignore[method-assign]
    monkeypatch.setattr(sys, "stdin", stdin)

    out, err = io.StringIO(), io.StringIO()
    monkeypatch.setattr(sys, "stdout", out)
    monkeypatch.setattr(sys, "stderr", err)

    common = ["--cwd", str(workspace), "--provider", "ollama", "--model", "m"]
    # ``cli.main`` chdirs into the workspace (cli.py:1427) and does not restore
    # it. That is the product's own behaviour, so the harness puts the process
    # back where it was instead of changing the product: a test that leaves the
    # process in a temp directory makes every later relative path in the run
    # read a different file.
    cwd_before = os.getcwd()
    try:
        rc = agent_cli.main(["-p", prompt, *common, *argv])
    finally:
        restore()
        if os.getcwd() != cwd_before:
            os.chdir(cwd_before)

    run = Run(brain, built.get("engine"), record, root, home, workspace, state)
    run.returncode = rc
    run.stdout, run.stderr = out.getvalue(), err.getvalue()
    return run


def fixture_path(name: str) -> Path:
    return FIXTURES / f"{name}.json"


#: Where each DISTINCT tool surface is stored once, named by its own digest.
#: The same 28-schema block is what six of the nine CLI scenarios send, so the
#: snapshot carries the digest and the block lives here -- the same rule the
#: system prompt already follows (``PROMPT_FIXTURE``). A change to a schema
#: still moves the digest in every snapshot that sent it, which is what the
#: deferred-tool join is measured by.
SURFACE_DIR = FIXTURES / "tool_surfaces"


def _surface_path(digest: str) -> Path:
    return SURFACE_DIR / f"{digest}.json"


def load_fixture(name: str) -> dict:
    """One recorded snapshot, with its tool surfaces expanded from disk.

    The stored form keeps each distinct surface once (``SURFACE_DIR``), so a
    snapshot's ``tool_surfaces`` maps a digest to the FILE it is in rather than
    to 29 kB of repeated schema. Expansion happens here, so every comparison
    and every test sees exactly the document it saw when surfaces were inline.
    """
    doc = json.loads(fixture_path(name).read_text(encoding="utf-8"))
    doc["tool_surfaces"] = _expand_surfaces(doc.get("tool_surfaces") or {})
    return doc


def _expand_surfaces(stored: dict) -> dict:
    out: dict = {}
    for digest, value in stored.items():
        if value == _SURFACE_ON_DISK:
            path = _surface_path(digest)
            if not path.exists():
                raise FileNotFoundError(
                    f"the snapshot names tool surface {digest}, but {path} is "
                    f"not there; re-record with DELFIN_UPDATE_GOLDEN=1")
            surface = json.loads(path.read_text(encoding="utf-8"))
            # The file name IS the digest of what it should hold (the same
            # canonical JSON the recorder hashes). Checked here, so a payload
            # edited without its digest -- or copied to the wrong name -- is a
            # refusal, not a snapshot that quietly compares something else.
            got = _canonical_digest(surface)
            if got != digest:
                raise ValueError(
                    f"tool surface {path.name} holds a payload whose digest is "
                    f"{got}; the file is named by the digest it must contain, "
                    f"so it was edited without its name. Re-record it.")
            out[digest] = surface
        else:
            out[digest] = value
    return out


def _canonical_digest(surface: Any) -> str:
    """The digest a surface is filed under: sha256 of its canonical JSON."""
    import hashlib

    return hashlib.sha256(
        json.dumps(surface, sort_keys=True).encode("utf-8")).hexdigest()


def write_fixture(name: str, doc: dict) -> None:
    """Record one snapshot, storing each distinct tool surface once.

    The document's ``tool_surfaces`` is replaced by ``digest -> marker`` and
    the payload written to ``SURFACE_DIR/<digest>.json``. A digest whose file
    already holds the same bytes is left alone, so re-recording is idempotent.
    """
    FIXTURES.mkdir(parents=True, exist_ok=True)
    doc = dict(doc)
    stored: dict = {}
    for digest, value in (doc.get("tool_surfaces") or {}).items():
        payload = json.dumps(value, indent=2, sort_keys=True,
                             ensure_ascii=False) + "\n"
        path = _surface_path(digest)
        SURFACE_DIR.mkdir(parents=True, exist_ok=True)
        if not path.exists() or path.read_text(encoding="utf-8") != payload:
            path.write_text(payload, encoding="utf-8")
        stored[digest] = _SURFACE_ON_DISK
    doc["tool_surfaces"] = stored
    fixture_path(name).write_text(
        json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8")


#: What a snapshot stores in place of a tool surface it does not inline. A
#: string, not a path or a hash, so a reviewer reads it as a pointer and no
#: digest is confused with content.
_SURFACE_ON_DISK = "<tool-surface: tool_surfaces/<digest>.json>"


#: The one system prompt every scenario sends. It is stored ONCE, as text,
#: beside the scenario snapshots: a prompt change must be readable, and seven
#: copies of a 48 kB prompt is not a fixture a reviewer reads.
PROMPT_FIXTURE = "system_prompt"

#: Set once the prompt fixture was written in this process, so an update run
#: writes it once rather than once per scenario.
_prompt_written = False


def check_system_prompt(update: bool, run) -> None:
    """Compare the turn's system prompt with the one canonical record.

    Fails with the first differing LINE, which is what makes a changed prompt
    reviewable rather than a changed hash.
    """
    import difflib

    path = FIXTURES / f"{PROMPT_FIXTURE}.txt"
    text = run.system_prompt
    assert text, "the turn sent no system prompt, so there is nothing to compare"
    global _prompt_written
    if update and not _prompt_written:
        # Written ONCE per run: every scenario sends the same prompt, and
        # rewriting it seven times would say so six times too many.
        FIXTURES.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        _prompt_written = True
    assert path.exists(), (
        f"no recorded system prompt at {path}; write it with "
        f"DELFIN_UPDATE_GOLDEN=1 and commit it with its reason")
    recorded = path.read_text(encoding="utf-8")
    if text != recorded:
        diff = "".join(difflib.unified_diff(
            recorded.splitlines(True), text.splitlines(True),
            fromfile="recorded/system_prompt.txt",
            tofile="written/system_prompt.txt"))
        raise AssertionError(
            "the system prompt DELFIN assembles is different than it was. If "
            "that is the intention, run the suite once with "
            "DELFIN_UPDATE_GOLDEN=1 and commit the changed prompt with its "
            "reason.\n" + diff[:8000])
