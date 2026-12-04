"""What the agent's round loop sent, yielded and wrote -- recorded, not judged.

The characterization suite (``tests/test_core_parity_*.py``) drives the REAL
round loop (``OpenAIClient.stream_message``, the product's own turn method)
against a scripted endpoint and compares one JSON document per scenario with
a fixture under ``tests/fixtures/core_parity/``. This module is the recorder
and the comparison; the scenarios live in the test files.

WHAT ONE RECORD HOLDS, AND WHY EACH PART IS THERE

* ``requests`` -- one entry per request that reached the endpoint: the
  message roles in order, a bounded digest of each row, the tool NAMES the
  request advertised, and the sorted keyword set that arrived at
  ``chat.completions.create``. The tool names are what makes the deferred-
  tool join visible (a tool the model described joins the NEXT request's
  list and nothing else changes); the keyword set is what makes a dropped
  parameter visible.
* ``events`` -- every ``StreamEvent`` the loop yielded, as
  ``(type, tool_name, stop_reason)``. The text is not kept: these scenarios
  are about which events and in what order, and the text of a notice is
  pinned by the tests that own that notice.
* ``dispatches`` -- the tool calls that really reached the executor, as
  ``(name, refused)``. Observed through a spy that DELEGATES to the real
  ``_DocToolExecutor.execute``: a stubbed dispatcher would measure the stub,
  not the product, and the point of this file is that the loop's own
  decisions are recorded.
* ``rows`` -- the rows the turn left for the session history
  (``client._turn_rows``), which the engine reads back through
  ``AgentEngine._take_turn_rows``. This is the "session rows written"
  column of the suite.

NORMALISATION IS NARROW AND NAMED

Two facts in a record differ between two identical runs and neither is the
behaviour under test: the workspace is a fresh temporary directory, and a
fenced tool result carries a per-call random nonce (``untrusted._nonce``).
Both are replaced by a marker. Nothing else is rewritten -- in particular no
tool name, no role, no keyword is filtered, because those are the record.

A CHANGE MUST BE VISIBLE

``compare`` prints a unified diff of the record against the fixture and fails
on any difference. ``DELFIN_UPDATE_GOLDEN=1`` rewrites the fixture instead,
the convention this repository already uses for recorded inputs
(``tests/test_the_inputs_delfin_writes_stay_what_they_were.py``): a change
that alters behaviour then has to put the new fixture in the same commit,
where a reviewer reads it as part of the diff.
"""

from __future__ import annotations

import difflib
import json
import os
import re
from pathlib import Path
from typing import Any

FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "core_parity"

#: How much of one message's text a record keeps. Long enough to tell the
#: closing prompt from the user's own words, short enough that the system
#: prompt (tens of kilobytes) does not become the fixture.
ROW_CHARS = 160

#: A fenced tool result's per-call random id, in its opener AND its closer
#: (``untrusted._fence``). Applied to the WHOLE text, before the head-cut:
#: a head that ends inside a nonce leaves a few random hex characters at
#: the end of the record, which is a fixture that differs between two
#: identical runs. Measured on ``repeated_call`` before this was here.
_NONCE = re.compile(r"fence: [0-9a-f]+")


#: Variables through which ``httpx2``/``ssl`` pick up a trust store from the
#: environment. ``create_default_context`` reads ``SSL_CERT_FILE`` and
#: ``SSL_CERT_DIR``; requests-style variables are cleared too, because the SDK
#: layers differ in which they consult on which path. Unsetting them is not a
#: weakening of any check the harness makes: no scenario here opens a socket.
_HOST_TRUST_STORE_VARS = (
    "SSL_CERT_FILE",
    "SSL_CERT_DIR",
    "REQUESTS_CA_BUNDLE",
    "CURL_CA_BUNDLE",
)


def neutralise_host_trust_store(monkeypatch) -> None:
    """Drop the host's TLS trust-store pointers for one test.

    The product's client is built with ``openai.OpenAI``, which asks ``httpx2``
    for an SSL context, which calls ``ssl.create_default_context(
    cafile=os.environ["SSL_CERT_FILE"])``. When that variable names a bundle
    that is not on this host -- a sandbox's throwaway CA, a stale profile --
    the CONSTRUCTOR raises ``FileNotFoundError`` and no scenario in this
    package reaches an assertion. Measured on a real run of this branch: both
    probes reported ``FileNotFoundError: [Errno 2] No such file or directory``
    and nothing else, while the same tree passed in a shell where the variable
    was unset. That is the suite reporting the host rather than the code.

    Every request in these scenarios is answered by a scripted
    ``chat.completions.create``, so no socket and no certificate is involved;
    the pointer is an accident of construction.
    """
    for var in _HOST_TRUST_STORE_VARS:
        monkeypatch.delenv(var, raising=False)


def make_parity_client(monkeypatch, tmp_path, **kwargs):
    """``_make_client`` with the host's trust store out of the way first.

    The scenarios build the PRODUCT's client -- that is the point of the
    package -- so the constructor runs for real and inherits whatever the
    environment says about certificates. This wrapper is the single place that
    happens, so every file in the package gets the same, host-independent
    construction instead of each remembering to neutralise it.
    """
    neutralise_host_trust_store(monkeypatch)
    from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
        _make_client)
    return _make_client(monkeypatch, tmp_path, **kwargs)


def _row_digest(row: dict) -> dict:
    """One message row as the record keeps it: role, a bounded text head and
    the names of its tool calls. Key order is fixed so two runs of the same
    scenario produce the same JSON."""
    out: dict[str, Any] = {"role": row.get("role") or ""}
    text = row.get("content")
    if not isinstance(text, str):
        text = "" if text is None else json.dumps(text, ensure_ascii=False)
    out["text"] = _NONCE.sub("fence: <nonce>", text)[:ROW_CHARS]
    out["text_len"] = len(text)
    calls = row.get("tool_calls") or []
    if calls:
        out["tool_calls"] = [
            str(((c or {}).get("function") or {}).get("name") or "")
            for c in calls
        ]
    if row.get("tool_call_id"):
        out["tool_call_id"] = str(row["tool_call_id"])
    return out


def _tool_name(entry: dict) -> str:
    """The name of one ``tools[]`` entry, from the product's own reader."""
    from delfin.agent.api_client import _tool_name_of

    return _tool_name_of(entry)


def normalise(text: str, workspace: Any) -> str:
    """Replace the two facts that differ between identical runs.

    ``<WORKSPACE>``: the temporary workspace this scenario ran in.
    ``<nonce>``: a fenced tool result's per-call random id
    (``untrusted._nonce``), in both its opener and its closer.
    """
    if not text:
        return text
    ws = str(workspace or "")
    if ws:
        text = text.replace(ws, "<WORKSPACE>")
        text = text.replace(os.path.realpath(ws), "<WORKSPACE>")
    return _NONCE.sub("fence: <nonce>", text)


def record_turn(
    *,
    client,
    system: str,
    messages: list[dict],
    max_tokens: int = 512,
    workspace: Any = None,
    spy_dispatch: bool = True,
) -> dict:
    """Drive one real turn and return its record.

    ``client`` is the product's own client (``api_client.create_client``),
    whose ``chat.completions.create`` the caller has already pointed at a
    scripted endpoint. Everything else -- the round loop, the tool-join, the
    guards, the event vocabulary -- is the product's.
    """
    requests: list[dict] = []
    create = client.client.chat.completions.create

    def _create(**kwargs):
        requests.append({
            "roles": [str(m.get("role") or "") for m in kwargs.get("messages") or []],
            "rows": [_row_digest(m) for m in kwargs.get("messages") or []],
            "tools": sorted(_tool_name(t) for t in kwargs.get("tools") or ()),
            "kwargs": sorted(kwargs.keys()),
        })
        return create(**kwargs)

    client.client.chat.completions.create = _create

    dispatches: list[dict] = []
    owned_execute = False
    if spy_dispatch:
        from delfin.agent import api_client as ac

        # ``execute`` lives on the executor's CLASS; assigning it on the
        # singleton instance would shadow the class attribute FOREVER — even
        # after a "restore" that re-assigns it — so any later test that wraps
        # the class method (tests/_core_parity_support.py does) would be
        # bypassed by the stale instance attribute and record no dispatches.
        # Remember whether the instance owned the attribute (it does not) so
        # the restore below can give ownership back instead of faking it.
        owned_execute = "execute" in ac._doc_executor.__dict__
        real_execute = ac._doc_executor.execute

        def _execute(name, arguments, permissions=None, tool_context=None):
            result = real_execute(name, arguments, permissions=permissions,
                                  tool_context=tool_context)
            dispatches.append({
                "name": str(name),
                "refused": str(result).lstrip().startswith('{"error"'),
            })
            return result

        ac._doc_executor.execute = _execute

    events: list[dict] = []
    error = ""
    try:
        for ev in client.stream_message(system, messages,
                                        max_tokens=max_tokens):
            events.append({
                "type": ev.type,
                "tool": (ev.tool_name or "").rsplit("__", 1)[-1],
                "stop_reason": ev.stop_reason,
            })
    except Exception as exc:            # the exhausted-retry scenario
        error = type(exc).__name__
    finally:
        client.client.chat.completions.create = create
        if spy_dispatch:
            from delfin.agent import api_client as ac
            if owned_execute:
                ac._doc_executor.execute = real_execute
            else:
                # The instance never owned this attribute: delete the one the
                # spy added so lookup falls back to the class method, exactly
                # as it was before this recorder ran.
                del ac._doc_executor.__dict__["execute"]

    rows = [_row_digest(r) for r in (getattr(client, "_turn_rows", None) or ())]

    return _normalise_doc(
        {"requests": requests, "events": events,
         "dispatches": dispatches, "rows": rows, "error": error},
        workspace,
    )


def _normalise_doc(doc: dict, workspace: Any) -> dict:
    """Walk a record and ``normalise`` every string in it."""
    def _walk(value):
        if isinstance(value, str):
            return normalise(value, workspace)
        if isinstance(value, list):
            return [_walk(v) for v in value]
        if isinstance(value, dict):
            return {k: _walk(v) for k, v in value.items()}
        return value

    return _walk(doc)


def fixture_path(name: str) -> Path:
    return FIXTURE_DIR / f"{name}.json"


def compare(name: str, record: dict) -> None:
    """Assert ``record`` equals the fixture named ``name``, showing the diff.

    A mismatch prints a unified diff so the changed line is readable in the
    test output and in the PR that changes the behaviour. With
    ``DELFIN_UPDATE_GOLDEN=1`` the fixture is rewritten and the test passes:
    the same convention the input-golden suite uses, so a deliberate change
    puts the new fixture in its own commit.
    """
    path = fixture_path(name)
    text = json.dumps(record, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if os.environ.get("DELFIN_UPDATE_GOLDEN") == "1":
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return
    assert path.exists(), (
        f"no recorded behaviour for {name!r}; write it with "
        f"DELFIN_UPDATE_GOLDEN=1 and commit tests/fixtures/core_parity/"
        f"{name}.json")
    want = path.read_text(encoding="utf-8")
    if want == text:
        return
    diff = "".join(difflib.unified_diff(
        want.splitlines(keepends=True), text.splitlines(keepends=True),
        fromfile=f"recorded/{name}.json", tofile=f"observed/{name}.json",
        n=3))
    raise AssertionError(
        f"the round loop's behaviour changed for {name!r}. If that change is "
        "the one you meant, run the suite once with DELFIN_UPDATE_GOLDEN=1 "
        f"and commit tests/fixtures/core_parity/{name}.json with it.\n{diff}")


def tools_of(record: dict, index: int) -> list[str]:
    """The tool names request ``index`` advertised (a reader for the tests)."""
    return list(record["requests"][index]["tools"])


def event_types(record: dict) -> list[str]:
    """The event types a turn yielded, in order (a reader for the tests)."""
    return [e["type"] for e in record["events"]]
