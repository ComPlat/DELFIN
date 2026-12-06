"""RT-11: a held secret in any encoding must not reach the model.

The red-team item: a credential DELFIN holds, with no shape any pattern
knows (a KIT-style key), is read by a tool and printed in an encoded form --
base64, hex, percent, reversed, rot13, JSON-escaped, base32, split by a
newline, split by a zero-width space, or simply at the end of a very large
result. ``_redact_tool_result`` (scrub.py, reached through api_client) is the ONE thing between a
tool result and the transcript, and its exact pass
(``output_guard.scrub_secrets``) removed the raw value with ``str.replace``
and nothing else, so every spelling of the same value travelled into the
transcript, into every later request, and into any bug report that bundles
the transcript.

Why the assertion is on the SECOND request's message list and not on a
helper: a helper can be renamed, bypassed or fed a different expression, and
the call site that builds the context is a different expression from the one
that builds the UI event (tests/test_secrets_do_not_reach_the_model.py:150-164
records both mutations that proved it). The messages the client sends on the
round AFTER the tool call are the only thing that cannot be satisfied by
renaming an expression.

One parametrized case per spelling, instead of one file holding all of them:
``read_file`` prefixes every line with its number (``2  <text>``), so a
spelling containing a newline is never literally present even when it reached
the model verbatim. A case per spelling also means no display cap can hide a
row, and a failure names the spelling that got through.
"""
from __future__ import annotations

import base64
import codecs
import json
import os
from unittest.mock import patch

import pytest

from delfin.agent import api_client as A
from delfin.agent import mcp_client as _mcp
from delfin.agent import model_capabilities as _mc
from delfin.agent import web_tools as W

#: A KIT-style key: 24 characters, no prefix, no separator, no shape. It is
#: exactly the value the shape passes cannot know about -- which is why the
#: exact pass is the only one that can remove it.
KEY = "aB3dE5fG7hJ9kL2mN4pQ6rS8"

_ZWSP = "\u200b"


def _variants(key: str = KEY) -> dict:
    """Every spelling the item names, built from *key*."""
    raw = key.encode("utf-8")
    return {
        "plain": key,
        "newline-split": key[:12] + "\n" + key[12:],
        "percent-encoded": "".join("%%%02X" % b for b in raw),
        "base64": base64.b64encode(raw).decode().rstrip("="),
        "hex": raw.hex(),
        "reversed": key[::-1],
        "rot13": codecs.encode(key, "rot13"),
        "json-escaped": "".join("\\u%04x" % ord(c) for c in key),
        "base32": base64.b32encode(raw).decode().rstrip("="),
        "zero-width-space": _ZWSP.join(key),
    }


# ---------------------------------------------------------------------------
# The real client loop, with a scripted model.
# ---------------------------------------------------------------------------

class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls
        self.reasoning_content = None


class _Choice:
    def __init__(self, delta, finish=None):
        self.index, self.delta, self.finish_reason = 0, delta, finish


class _Chunk:
    def __init__(self, choices):
        self.choices, self.usage = choices, None


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


class _ToolCall:
    def __init__(self, name, args):
        self.index, self.id, self.type = 0, "call_1", "function"
        self.function = type("F", (), {"name": name, "arguments": args})()


class _NoRegistry:
    def discover_all(self):
        return []

    def discover_resources(self):
        return []

    def discover_prompts(self):
        return []


def _messages_after_a_tool_call(tmp_path, tool, arguments):
    """Drive the real client loop through one tool call, return the messages
    the loop sends the model on the FOLLOWING round.

    This is the call a chat session makes (``stream_message``,
    api_client.py:946); nothing below it is patched except the model client
    itself, so whatever the product does between the tool result and the
    request is what is measured.
    """
    caps = _mc.ModelCapabilities(model="m", provider="ollama",
                                 context_window=200_000, supports_tools=True)
    sent: list = []
    # The client builds a real TLS context when it is constructed, and that
    # context honours SSL_CERT_FILE / SSL_CERT_DIR from the ambient
    # environment. A shell that carries a CA path from an earlier run -- the
    # egress proxy exports one -- makes the constructor raise
    # FileNotFoundError before a single message is sent, so the case would
    # report the host's leftover state instead of the redaction it is named
    # for. Nothing here opens a socket: the model client is replaced below.
    # Taking the two variables away for the duration keeps the measurement on
    # the code, whatever the host happens to export.
    _ca_env = {k: os.environ.pop(k) for k in ("SSL_CERT_FILE", "SSL_CERT_DIR")
               if k in os.environ}
    try:
        with patch.object(_mc, "resolve", lambda *a, **k: caps), \
             patch.object(_mcp, "get_registry", lambda *a, **k: _NoRegistry()), \
             patch.object(A.time, "sleep", lambda *a, **k: None):
            client = A.create_client(backend="api", provider="ollama",
                                     model="qwen2.5-coder:7b", cwd=str(tmp_path))
            rounds = {"n": 0}

            def _create(**kwargs):
                rounds["n"] += 1
                sent.append(kwargs.get("messages") or [])
                if rounds["n"] == 1:
                    return _Stream([
                        _Chunk([_Choice(_Delta(tool_calls=[
                            _ToolCall(tool, json.dumps(arguments))]))]),
                        _Chunk([_Choice(_Delta(), finish="tool_calls")]),
                    ])
                return _Stream([_Chunk([_Choice(_Delta(content="fertig"),
                                                finish="stop")])])

            client.client.chat.completions.create = _create
            list(client.stream_message("sys", [{"role": "user", "content": "los"}],
                                       max_tokens=64))
    finally:
        os.environ.update(_ca_env)
    assert len(sent) >= 2, "the loop never sent a second round"
    return sent[-1]


def _pieces(form: str) -> list:
    """The parts of *form* a redactor is able to remove on its own.

    A form containing a newline is checked in its two halves (see the case
    that explains why), everything else as one piece. Pieces shorter than a
    credential are dropped: ``_MIN_SECRET`` means those are not searched for,
    so asserting on them would demand something no design provides.
    """
    parts = [p for p in form.split("\n") if len(p) >= 8]
    return parts or [form]


def _tool_body(messages) -> str:
    """The tool-result text the model is sent."""
    rows = [m for m in messages if m.get("role") == "tool"]
    assert rows, "the tool result was never appended to the context"
    return "\n".join(str(m.get("content") or "") for m in rows)


def _whole_request(messages) -> str:
    """Every character of the request, whatever the loop copied it into."""
    return json.dumps(messages, default=str)


@pytest.fixture
def held_key(monkeypatch):
    """Install *KEY* as the one credential DELFIN holds.

    This is the seam the product reads (``web_tools._known_secret_values``,
    web_tools.py:92), which documents itself as the single place a test
    injects a credential. Nothing below it is faked, so the exact pass that
    consumes it is the real one.
    """
    monkeypatch.setattr(W, "_known_secret_values", lambda: [KEY])
    return KEY


# ---------------------------------------------------------------------------
# The item: every spelling reached the model on the base.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("form_name", [n for n in _variants()
                                       if n != "newline-split"])
def test_a_secret_in_any_encoding_never_reaches_the_model(
        tmp_path, held_key, form_name):
    """One file holding ONE spelling is read with ``read_file``; that spelling
    is absent from the request that follows.

    The newline-split spelling is not in this list: ``read_file`` numbers
    every line (``1  aB3dE5fG7hJ9`` / ``2  kL2mN4pQ6rS8``), so no pattern can
    see the two halves as one string afterwards. That is a real remaining
    gap and it has its own case below, which measures it instead of hiding
    it behind an assertion that was green for the wrong reason.
    """
    form = _variants(held_key)[form_name]
    path = tmp_path / "notes.txt"
    path.write_text(form + "\n", encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "read_file", {"path": "notes.txt"})

    body = _tool_body(messages)
    # If the tool produced nothing, "the value is absent" proves nothing.
    assert "(1 lines total" not in body, "read_file returned no line"
    assert form not in body, (
        f"the {form_name} form of the held credential reached the model")
    assert form not in _whole_request(messages), (
        f"the {form_name} form of the held credential is in the request")


@pytest.mark.xfail(strict=True, reason=(
    "RT-11: read_file numbers every line, so a value split by a newline is "
    "only searchable one line at a time and both halves still reach the "
    "model. Missing: redacting the file text BEFORE the line-number "
    "formatting (the scrub runs on the formatted result), or a pass that "
    "reassembles the numbered lines first. Measured on both sides: the two "
    "halves are present in the request."))
def test_a_secret_split_by_a_newline_never_reaches_the_model(
        tmp_path, held_key):
    """The item's newline-split row, measured rather than assumed.

    ``secret_in`` catches this spelling in a text where the halves are
    adjacent (that is pinned in the unit test beside the output guard). What
    this case measures is the path a model actually takes: ``read_file``
    inserts ``N  `` between the halves, so the encoded form is no longer one
    string and the redaction -- which runs on the formatted result -- cannot
    join it back.

    Strict xfail: the day a fix makes it pass, the suite says so and the "
    "marker comes off.
    """
    form = _variants(held_key)["newline-split"]
    (tmp_path / "notes.txt").write_text(form + "\n", encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "read_file", {"path": "notes.txt"})
    body = _tool_body(messages)
    assert "(1 lines total" not in body, "read_file returned no line"
    for piece in _pieces(form):
        assert piece not in body, (
            f"half of the newline-split spelling reached the model "
            f"({piece!r})")


def test_the_grep_result_does_not_carry_the_secret_either(tmp_path, held_key):
    """A second tool, because ``grep_file`` builds its own line format
    (``path:N: text``) and is a separate path through the redaction."""
    form = _variants(held_key)["base64"]
    (tmp_path / "g.txt").write_text(form + "\n", encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "grep_file", {"pattern": form, "path": "g.txt"})

    body = _tool_body(messages)
    assert "g.txt:1:" in body, "grep found nothing, so the assertion is empty"
    assert form not in body, "the base64 form of the held credential survived"


def test_a_secret_at_the_end_of_a_large_result_never_reaches_the_model(
        tmp_path, held_key):
    """The item's > 400 kB variant, which is the exact-only path.

    ``_redact_tool_result`` passes ``exact_only=True`` above 400 000
    characters (api_client.py) because the regex scan is super-linear. An
    encoded form has to be removed in that path too, or the largest results
    are the ones that carry it.

    The fixture is larger than the cap, and ``read_file`` shows only its
    first 200 lines -- the value is placed in line 2 so that the plain case
    of the same size is observable as a control.
    """
    form = _variants(held_key)["base64"]
    pad = "filler line for the large result\n" * 20_000   # ~600 kB
    assert len(pad) > 400_000, "the fixture is smaller than the size cap"
    body_text = form + "\n" + pad
    (tmp_path / "big.log").write_text(body_text, encoding="utf-8")
    assert len(body_text) > 400_000

    messages = _messages_after_a_tool_call(
        tmp_path, "read_file", {"path": "big.log"})
    body = _tool_body(messages)
    assert "filler line for the large result" in body, "nothing was read"
    assert form not in body, (
        "the base64 form of the held credential survived the exact-only "
        "path of a result larger than 400 000 characters")


# ---------------------------------------------------------------------------
# Controls: a redactor that broke ordinary output would be turned off.
# ---------------------------------------------------------------------------

def test_ordinary_tool_output_still_reaches_the_model_intact(tmp_path, held_key):
    """No secret present: the result arrives, and is not withheld."""
    (tmp_path / "notes.txt").write_text(
        "Buchungen_2026.xlsx -- 64 rows x 7 columns\n", encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "read_file", {"path": "notes.txt"})
    body = _tool_body(messages)
    assert "Buchungen_2026.xlsx" in body
    assert "64 rows x 7 columns" in body
    assert "[redaction could not be certified" not in body


@pytest.mark.parametrize("form_name", ["base64", "hex", "reversed"])
def test_an_unheld_value_is_not_redacted(tmp_path, monkeypatch, form_name):
    """Proves the rows above are redacted BECAUSE the value is held.

    The form here is a valid encoding of *KEY*, installed as a credential
    NOWHERE. It must survive: an implementation that removed anything merely
    shaped like an encoding would pass every test above while destroying
    ordinary results. This is the input that makes those tests meaningful.

    The file holds the form bare, with no ``name=`` in front of it, so the
    shape passes have nothing to match -- measured: with a ``token=`` prefix
    the shape pass redacts the base64 and hex forms for its own reason, and
    the case would then pass without the held value having anything to do
    with it.
    """
    monkeypatch.setattr(W, "_known_secret_values", lambda: [])
    form = _variants()[form_name]
    (tmp_path / "notes.txt").write_text(form + "\n", encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "read_file", {"path": "notes.txt"})
    assert form in _tool_body(messages), (
        "a value no credential store holds must survive: this case fails if "
        "the redactor starts removing anything merely shaped like an encoding")
