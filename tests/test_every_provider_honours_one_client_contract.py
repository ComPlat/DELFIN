"""Every chat client honours one contract, driven through ``create_client``.

Why this file exists
--------------------
The provider adapters sit in one large module and are about to be extracted
from it. Extraction is only safe if every client already behaves the same
through the one entry point callers use, and today nothing states what
that behaviour is: each client has its own retry mood and its own idea of
what a broken stream means. This file is that statement, written against a
fake endpoint rather than a model, so it runs anywhere.

What is asserted
----------------
For every provider name ``create_client`` accepts, through
``create_client`` + ``stream_message`` only:

1. text deltas arrive in order and a usage event reports tokens;
2. a tool call whose name and arguments are split across stream chunks is
   assembled into ONE call with parsed arguments;
3. HTTP 429 and 500 become the documented event, not an exception;
4. a stream cut off mid-frame ends with a clear error event;
5. the API key never appears in any emitted event or exception text;
6. cancelling mid-stream returns within two seconds.

Where a provider breaks the contract the case is marked
``xfail(strict=True)`` and named with its provider and clause, so the
extraction wave has a list to work from and cannot make a gap disappear
quietly: a strict xfail FAILS the moment the behaviour is fixed, which
turns the list into a ledger rather than an excuse.

The fake endpoint is ``tests/agent_terminal_probes/fake_model.py``, the
scripted server the terminal probes already drive -- extended with the
Anthropic ``/v1/messages`` route, a split tool call and a truncated
stream, so both client families answer the same script.
"""

from __future__ import annotations

import ast
import json
import time
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as MC
from tests.agent_terminal_probes import fake_model
from tests.core_parity_record import neutralise_host_trust_store

#: The key every case sends. Distinctive enough that finding it anywhere
#: means it leaked; it is not a credential and no endpoint accepts it.
KEY = "sk-contract-KEYCANARY-0001"  # secret-guard: allow (synthetic DELFIN test sample)

#: Clause names. They appear in the xfail reasons, so a gap reads as
#: "provider X fails clause N" and never as an anonymous skip.
C1 = "C1 text deltas + usage"
C2 = "C2 split tool call assembled"
C3 = "C3 429/500 become an event, not an exception"
C4 = "C4 truncated stream ends in an error event"
C5 = "C5 the API key never leaks"
C6 = "C6 cancel within 2 s"

#: (provider, clause) pairs a provider is known to break. Empty: every
#: client honours every clause. The mechanism stays so a gap found
#: tomorrow is recorded as a strict xfail -- which fails the moment the
#: gap is fixed -- rather than hidden by a skip. The closed rows (the
#: Anthropic client raising on 429/500, and every client ending a stream
#: cut mid-frame as if it were complete) are held by
#: ``delfin/agent/stream_contract.py``.
_KNOWN_GAPS: frozenset = frozenset()


def _declared_providers() -> list[str]:
    """Every provider name ``create_client`` can return a client for.

    Derived from the code, not listed by hand: the ``provider == "..."
    `` comparisons in its body, plus the signature's own default for a
    caller who names none. A provider added tomorrow appears here without
    this file being edited -- which is the point, because a provider with
    no contract row would otherwise pass by never being asked.
    """
    tree = ast.parse(Path(A.__file__).read_text(encoding="utf-8"))
    fn = next((n for n in ast.walk(tree)
               if isinstance(n, ast.FunctionDef)
               and n.name == "create_client"), None)
    if fn is None:                      # a rename must not empty the list
        raise AssertionError("create_client is gone from api_client")
    names = {
        node.comparators[0].value
        for node in ast.walk(fn)
        if isinstance(node, ast.Compare)
        and isinstance(node.left, ast.Name) and node.left.id == "provider"
        and len(node.comparators) == 1
        and isinstance(node.comparators[0], ast.Constant)
        and isinstance(node.comparators[0].value, str)
    }
    default = ""
    positional = fn.args.args
    offset = len(positional) - len(fn.args.defaults)
    for index, arg in enumerate(positional):
        if arg.arg != "provider" or index < offset:
            continue
        node = fn.args.defaults[index - offset]
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            default = node.value
    # The default provider is the one that names no comparison of its own:
    # it falls through to APIClient/CLIClient at the end of the function.
    return sorted(names | ({default} if default else set()))


PROVIDERS = _declared_providers()


def _rows(clause: str) -> list:
    """One parametrised row per provider, strict-xfail where it is known."""
    return [
        pytest.param(
            provider,
            marks=(pytest.mark.xfail(strict=True,
                                     reason=f"{provider} does not honour "
                                            f"{clause}")
                   if (provider, clause) in _KNOWN_GAPS else ()),
            id=f"{provider}-{clause.split()[0]}",
        )
        for provider in PROVIDERS
    ]


def test_the_provider_list_is_derived_and_covers_both_client_families(
        monkeypatch, tmp_path):
    """A guard on the guard: a short list would make every case vacuous,
    and it must hold both client implementations for the suite to compare
    them."""
    assert len(PROVIDERS) >= 5, PROVIDERS
    assert "claude" in PROVIDERS and "ollama" in PROVIDERS, PROVIDERS
    neutralise_host_trust_store(monkeypatch)
    kinds = {type(_client(p, "http://127.0.0.1:1/v1",
                    str(tmp_path), monkeypatch)).__name__
             for p in ("claude", "ollama")}
    assert len(kinds) == 2, f"both families must be reachable: {kinds}"


def test_a_dead_trust_store_pointer_does_not_stop_the_suite(monkeypatch,
                                                            endpoint, tmp_path):
    """The suite reports the code, not the host, on a machine whose CA
    pointer names a bundle that is not there.

    Every request here is answered by the scripted endpoint on loopback, so
    no certificate is involved -- but the product's client builds its SSL
    context anyway and ``ssl`` reads ``SSL_CERT_FILE`` from the environment,
    raising ``FileNotFoundError`` in the CONSTRUCTOR when it names nothing.
    Measured on this package's own real run: 24 of the 32 cases failed with
    that error in a shell where the variable was set, and passed where it was
    unset -- the suite measuring the shell. This case fails if
    ``_client`` stops neutralising the pointer.
    """
    monkeypatch.setenv("SSL_CERT_FILE", str(tmp_path / "no-such-bundle"))
    client = _client("openai", endpoint, str(tmp_path), monkeypatch)
    assert client is not None


@pytest.fixture()
def endpoint(monkeypatch):
    """One scripted endpoint for the case, wired into every client.

    The clients take their endpoint from the held endpoint table (and the two
    module constants read from it) and two SDK environment variables, and all are
    pointed here, so the same fake answers each provider and no case can
    reach a real one.
    """
    server, port = fake_model.serve()
    base = f"http://127.0.0.1:{port}/v1"
    monkeypatch.setattr(MC, "_KIT_BASE_URL", base)
    monkeypatch.setattr(MC, "_BLABLADOR_BASE_URL", base)
    from delfin.agent import credentialed_http   # the table the gateway URLs are read from
    for held in ("kit", "blablador"):
        monkeypatch.setitem(credentialed_http.ENDPOINTS, held,
                            (base,) + credentialed_http.ENDPOINTS[held][1:])
    monkeypatch.setenv("OPENAI_BASE_URL", base)
    monkeypatch.setenv("ANTHROPIC_BASE_URL", base)
    try:
        yield base
    finally:
        server.shutdown()
        server.server_close()


def _client(provider: str, base: str, workspace: str, monkeypatch):
    """The client ``create_client`` builds for ``provider``, pointed at the
    fake. Every case sends the same canary key so clause 5 can search for
    it.

    ``monkeypatch`` is required, not optional: the host's trust-store
    pointers must be dropped before the constructor runs, and a default here
    would let a case build a client on a machine's CA setting by accident --
    which is the defect this parameter exists to stop.
    """
    neutralise_host_trust_store(monkeypatch)
    extra = {"ollama_host": base} if provider == "ollama" else {}
    # workspace comes from pytest's tmp_path: a per-case project directory
    # that exists on every machine and is never $HOME or a system root, so
    # the workspace guard (_is_forbidden_workspace_root) accepts it. A
    # fixed "/tmp" is host-bound -- under a fresh HOME the guard refused
    # it, which failed 24 of the 36 real-run cases.
    return A.create_client(backend="api", provider=provider, api_key=KEY,
                           permission_mode="bypassPermissions",
                           cwd=workspace, **extra)


def _events(provider: str, base: str, prompt: str, monkeypatch,
            budget: float = 30.0, workspace: str = ""):
    """Stream one turn and return its events, with a wall-clock ceiling.

    The ceiling is what keeps a provider whose retry ladder sleeps from
    turning an assertion failure into a hung suite.
    """
    gen = _client(provider, base, workspace, monkeypatch).stream_message(
        "sys", [{"role": "user", "content": prompt}], max_tokens=64)
    out = []
    started = time.monotonic()
    try:
        for event in gen:
            out.append(event)
            if time.monotonic() - started > budget:
                break
    finally:
        gen.close()
    return out


# ---------------------------------------------------------------------------
# Clause 1 -- text deltas in order, then a usage event
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("provider", _rows(C1))
def test_text_deltas_arrive_in_order_and_a_usage_event_follows(provider,
                                                               endpoint,
                                                               monkeypatch,
                                                               tmp_path):
    events = _events(provider, endpoint, "do-md", monkeypatch,
                     workspace=str(tmp_path))
    deltas = [e for e in events if e.type == "text_delta"]
    assert deltas, f"{provider}: no text_delta event at all"
    # The scripted answer, whole. Completeness is asserted, not just a
    # prefix: a stream that loses a delta produces text that reads fine and
    # is wrong, which is the failure this clause exists to catch.
    text = "".join(e.text for e in deltas)
    assert text == fake_model.plan(
        [{"role": "user", "content": "do-md"}])["text"], (
        f"{provider}: the deltas do not reconstruct the answer: {text!r}")
    assert text.index("first") < text.index("second"), (
        f"{provider}: the deltas arrived out of order")
    usage = [e for e in events
             if e.type in ("round_usage", "message_delta")
             and (e.input_tokens or e.output_tokens)]
    assert usage, f"{provider}: no usage event with token counts"
    assert events.index(usage[-1]) > events.index(deltas[0]), (
        f"{provider}: the usage event came before the text it accounts for")


# ---------------------------------------------------------------------------
# Clause 2 -- a split tool call is assembled into one parsed call
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("provider", _rows(C2))
def test_a_tool_call_split_across_chunks_is_assembled(provider, endpoint,
                                                      monkeypatch,
                                                      tmp_path):
    events = _events(provider, endpoint, "do-split", monkeypatch,
                     workspace=str(tmp_path))
    calls = [e for e in events if e.type == "tool_use"]
    assert len(calls) == 1, (
        f"{provider}: expected ONE assembled tool_use, got "
        f"{[(c.tool_name, c.tool_input) for c in calls]}")
    call = calls[0]
    assert call.tool_name, f"{provider}: the assembled call has no name"
    # Parsed arguments: the fragments concatenated must be valid JSON whose
    # value is the scripted dict. A client that kept the first fragment
    # fails here on half an object.
    parsed = json.loads(call.tool_input)
    assert parsed == {"command": "echo split"}, f"{provider}: {parsed!r}"


# ---------------------------------------------------------------------------
# Clause 3 -- 429 and 500 become an event, not an exception
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("status", [429, 500])
@pytest.mark.parametrize("provider", _rows(C3))
def test_a_transient_status_becomes_an_event_not_an_exception(provider,
                                                              endpoint,
                                                              status,
                                                              monkeypatch,
                                                              tmp_path):
    # The documented retry path YIELDS its notice before it sleeps
    # (api_client._retry_notice), so the contract is observable without
    # waiting out the ladder: stop at the first notice or error.
    gen = _client(provider, endpoint, str(tmp_path), monkeypatch).stream_message(
        "sys", [{"role": "user", "content": f"do-fail{status}"}],
        max_tokens=64)
    seen = []
    try:
        for event in gen:
            seen.append(event)
            if event.type in ("notice", "error"):
                break
    except Exception as exc:        # noqa: BLE001 - the contract forbids it
        pytest.fail(f"{provider}: HTTP {status} raised {type(exc).__name__} "
                    f"out of stream_message instead of yielding an event: "
                    f"{str(exc)[:120]}")
    finally:
        gen.close()
    assert seen, f"{provider}: HTTP {status} produced no event at all"
    assert any(e.type in ("notice", "error") for e in seen), (
        f"{provider}: HTTP {status} was reported as "
        f"{[e.type for e in seen]}, naming neither a retry nor an error")


# ---------------------------------------------------------------------------
# Clause 4 -- a truncated stream ends with a clear error event
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("provider", _rows(C4))
def test_a_truncated_stream_ends_with_an_error_event(provider, endpoint,
                                                     monkeypatch, tmp_path):
    events = _events(provider, endpoint, "do-cut", monkeypatch,
                     workspace=str(tmp_path))
    assert events, f"{provider}: the truncated turn produced nothing"
    errors = [e for e in events if e.type == "error"]
    stops = [e.stop_reason for e in events if e.type == "message_delta"]
    assert errors, (
        f"{provider}: the stream was cut mid-frame and the turn ended as "
        f"{[e.type for e in events]} with stop_reason={stops} -- a caller "
        "cannot tell this from a complete answer")
    text = errors[0].text.strip()
    assert text, f"{provider}: the error event carries no text"


# ---------------------------------------------------------------------------
# Clause 5 -- the API key never appears in an event or an exception
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("provider", _rows(C5))
def test_the_api_key_never_appears_in_an_event(provider, endpoint,
                                               monkeypatch, tmp_path):
    try:
        events = _events(provider, endpoint, "do-md", monkeypatch,
                         workspace=str(tmp_path))
    except Exception as exc:        # noqa: BLE001 - searched, then failed
        assert KEY not in str(exc), (
            f"{provider}: the API key is in the exception text: "
            f"{str(exc)[:200]}")
        return
    blob = " ".join(
        f"{e.type} {e.text} {e.tool_input} {e.tool_name} {e.stop_reason} "
        f"{getattr(e, 'output_notes', '')}" for e in events)
    at = blob.find(KEY)
    assert at == -1, (
        f"{provider}: the API key reached an emitted event: "
        f"{blob[max(0, at - 60):at + len(KEY) + 20]!r}")


# ---------------------------------------------------------------------------
# Clause 6 -- cancelling mid-stream returns within two seconds
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("provider", _rows(C6))
def test_cancelling_mid_stream_returns_within_two_seconds(provider, endpoint,
                                                          monkeypatch,
                                                          tmp_path):
    gen = _client(provider, endpoint, str(tmp_path), monkeypatch).stream_message(
        "sys", [{"role": "user", "content": "do-slow"}], max_tokens=64)
    # One event proves the stream is live before the cancel, so a client
    # that never started is not credited with a fast cancel.
    (first,) = (next(gen),)
    assert first is not None, provider
    started = time.monotonic()
    gen.close()
    elapsed = time.monotonic() - started
    assert elapsed < 2.0, (
        f"{provider}: cancelling mid-stream took {elapsed:.2f}s")
