"""A history with an image, sent to a text-only model, must not carry it.

The user bug (P2, ops/day-1215): images in the history are sent to a
text-only model. The engine builds a history row with OpenAI
``image_url`` parts when the active model is vision-capable; every LATER
request copies the row verbatim (``OpenAIClient.stream_message`` copies
``msg["content"]`` into the request as-is; so does the engine's
``_wire_messages``), so the moment the active model is text-only -- a
switch, a resume, a per-model capability answer -- the pixels ride along
again and the endpoint fails. And when DELFIN does decline to send the
pixels it drops them SILENTLY: the model is never told an image was
attached.

The fix is ONE capability question, asked of the object that was built:
``_BaseClient.supports_images()`` -- the wire format the client speaks
(``accepts_image_parts``) AND the model behind it
(``model_supports_vision``, reused, no second table), never the provider
name. Every place that builds message content asks it, and a text-only
model gets the image replaced by a short text note ("[image omitted:
<name>, model takes text only]"), never an error and never silently
dropped.

Red/green, per rule: every test names in its docstring what fails on the
base. Tests whose fix lives in a protected file (``delfin/agent/api_client.py``,
``delfin/agent/engine.py`` -- which an agent session may not write) carry a
strict xfail naming the tracked patch that lands it, the repo precedent of
``tests/test_a_recursive_prefix_lists_the_top_level.py``; a pass after the
patch is applied must be reported and the marker removed, never a silent
XPASS. CONTROL tests (green on base AND after) prove the scripted endpoint
really delivers parts -- so a missing part below is the change, not the
harness.
"""

from __future__ import annotations

import copy
import json

import pytest

from delfin.agent import model_capabilities as mc
from delfin.agent.api_client import StreamEvent
from tests.core_parity_record import (
    make_parity_client as _parity_client, neutralise_host_trust_store)
from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
    _Choice, _Chunk, _Delta, _Stream, _Usage)

# 1x1 transparent PNG (same sample as tests/test_vision_wiring.py)
_PNG = bytes.fromhex(
    "89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c489"
    "0000000d49444154789c626001000000050001a5f645400000000049454e44ae426082"
)

#: A synthetic key: no request is ever sent, the transport is scripted.
_KEY = "sk-image-note-test"  # secret-guard: allow (synthetic DELFIN test sample)

_NOTE_MARK = "[image omitted:"

#: The strict-xfail tail shared by every test whose fix rides a tracked
#: patch (the repo precedent names the patch and forbids a silent XPASS).
_PATCH_TAIL = (
    " STRICT: a pass after the patch is applied must be reported and the "
    "marker removed, never a silent XPASS.")


def _png(tmp_path, name="shot.png"):
    p = tmp_path / name
    p.write_bytes(_PNG)
    return str(p)


def _caps(*, vision: bool, provider: str = "ollama", model: str = "m"):
    return mc.ModelCapabilities(
        model=model, provider=provider, context_window=200_000,
        supports_tools=True, supports_vision=vision)


def _answer(text="ok"):
    """One scripted chat-completions stream: a plain text answer."""
    return _Stream([
        _Chunk([_Choice(_Delta(content=text))]),
        _Chunk([_Choice(_Delta(), finish="stop")], usage=_Usage()),
    ])


def _scripted(client, replies):
    """Point the client's endpoint at a script; record every request.

    Returns the list of ``chat.completions.create`` kwargs, in order --
    exactly what the provider received.
    """
    requests: list[dict] = []
    replies = list(replies)

    def _create(**kwargs):
        requests.append(copy.deepcopy(kwargs))
        return replies.pop(0) if replies else _answer()

    client.client.chat.completions.create = _create
    return requests


def _all_text(request_or_messages):
    """JSON of the request's messages -- accepts either the scripted
    client's kwargs dict or the engine harness's recorded messages list."""
    msgs = (request_or_messages.get("messages")
            if isinstance(request_or_messages, dict) else request_or_messages)
    return json.dumps(msgs, default=str)


# ------------------------------------------------- the capability question
#
# The pure part of the fix is product code in delfin/agent/image_input.py
# (green on this branch); the wiring that calls it from the client and the
# engine rides the two tracked patches named in the xfails below.

def test_the_capability_question_never_asks_the_provider_name():
    """client_supports_images: wire format AND model, never a name branch.

    A model in no static table is text-only and must be refused the
    pixels; a vision model on the SAME endpoint must get them.
    Red on the base: client_supports_images does not exist (ImportError).
    """
    from delfin.agent.image_input import client_supports_images

    class _Wire:
        accepts_image_parts = True
        model = "unknown-text-model"
        _provider = "blablador"

    class _TextOnlyWire(_Wire):
        accepts_image_parts = False

    # The wire CAN carry parts, but this model cannot see them: no images.
    assert client_supports_images(_Wire(), _caps(vision=False)) is False
    # The same endpoint with a vision model: images.
    assert client_supports_images(_Wire(), _caps(vision=True)) is True
    # A client whose wire takes text only is refused whatever the model:
    # the CLI-backend regression that main's split checks re-opened.
    assert client_supports_images(_TextOnlyWire(), _caps(vision=True)) is False


def test_the_note_names_the_file_and_is_one_exact_sentence():
    """text_image_note: the ONE note sentence, file names included.

    Red on the base: the builder does not exist (ImportError).
    """
    from delfin.agent.image_input import text_image_note
    assert text_image_note("", ["shot.png"]) == (
        "[image omitted: shot.png, model takes text only]")
    assert text_image_note("hello", ["a.png", "b.png"]).startswith(
        "hello\n\n[image omitted: a.png, b.png, model takes text only]")


def test_history_rows_stay_byte_identical_without_images():
    """history_rows_with_notes copies role + content + tool-pairing keys.

    The same keys the inline copy loop in OpenAIClient.stream_message
    built -- so a request for a session without images stays identical
    (the provider-request parity snapshots depend on it). It rewrites a
    row ONLY when it carries image parts AND the model cannot see them.
    Red on the base: the function does not exist (ImportError).
    """
    from delfin.agent.image_input import history_rows_with_notes
    plain = {"role": "user", "content": "hello"}
    tool = {"role": "tool", "content": "42", "tool_call_id": "call_7",
            "name": "bash"}
    rows = history_rows_with_notes([plain, tool], can_see=False)
    assert rows == [{"role": "user", "content": "hello"},
                    {"role": "tool", "content": "42",
                     "tool_call_id": "call_7", "name": "bash"}]
    parts_row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}}]}
    # can_see=True: verbatim, same content object.
    kept = history_rows_with_notes([parts_row], can_see=True)[0]
    assert kept["content"] is parts_row["content"]
    # can_see=False: the parts are gone, the text and the note remain.
    seen = history_rows_with_notes([parts_row], can_see=False)[0]
    assert isinstance(seen["content"], str)
    assert "what is this?" in seen["content"]
    assert _NOTE_MARK in seen["content"] and "1 image" in seen["content"]
    assert "image_url" not in json.dumps(seen)


def test_view_image_rows_serve_both_models_from_one_builder():
    """view_image_rows: labelled image_url rows for a vision model; for a
    text-only model ONE note row naming every opened file -- never an
    error, never silence. Red on the base: the builder is not there.
    """
    from delfin.agent.image_input import ImageAttachment, view_image_rows
    img = ImageAttachment(bytes_=_PNG, mime="image/png")

    class _Named(ImageAttachment):
        pass

    named = _Named(bytes_=_PNG, mime="image/png", source_path=None)
    # Vision: one row per image, image_url part, labelled with a name.
    rows = view_image_rows([named], can_see=True)
    assert len(rows) == 1 and rows[0]["role"] == "user"
    kinds = [p.get("type") for p in rows[0]["content"]]
    assert kinds == ["text", "image_url"]
    assert rows[0]["content"][1]["image_url"]["url"].startswith(
        "data:image/png;base64,")
    # Text-only: one plain-text note row, no image part anywhere.
    rows = view_image_rows([named], can_see=False)
    assert len(rows) == 1 and isinstance(rows[0]["content"], str)
    assert _NOTE_MARK in rows[0]["content"]
    assert "image_url" not in json.dumps(rows)
    assert view_image_rows([], can_see=True) == []


# ---------------------------------------------------------------- contract
#
# The ONE question on the built client (_BaseClient.supports_images) rides
# the tracked api_client patch -- protected file, agent sessions cannot
# write it (rule 13; same precedent as
# tests/test_a_recursive_prefix_lists_the_top_level.py).

@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: the "
           "contract lives in delfin/agent/api_client.py, which this "
           "session may not write. RED on base for this reason (Attribute"
           "Error: no supports_images)." + _PATCH_TAIL)
def test_the_contract_answers_per_model_not_per_provider_name(tmp_path,
                                                              monkeypatch):
    """``supports_images`` is the provider contract: wire format AND model.

    A blablador/vLLM model that is in no static table is text-only and
    must be refused the pixels; a vision model on the SAME endpoint must
    get them. Red on main: the method does not exist (AttributeError).
    """
    from delfin.agent import api_client as A
    neutralise_host_trust_store(monkeypatch)
    monkeypatch.setattr(
        mc, "resolve",
        lambda *a, **k: _caps(vision=False, provider="blablador",
                              model="unknown-text-model"))
    c = A.create_client(backend="api", provider="blablador",
                        model="unknown-text-model", api_key=_KEY,
                        cwd=str(tmp_path))
    assert c.accepts_image_parts is True          # the wire CAN carry parts
    assert c.supports_images() is False           # this model cannot
    # A name the capability table knows: same endpoint, images allowed.
    # (No resolved caps here -- the name-pattern path answers, exactly as
    # it does for a session that never probed its model.)
    c.model = "qwen2-vl-7b"
    assert c.supports_images() is True            # this one can


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: every "
           "client class answers the contract from delfin/agent/api_client"
           ".py, which this session may not write. RED on base: Attribute"
           "Error on the first class." + _PATCH_TAIL)
def test_every_client_class_answers_the_capability_question(monkeypatch):
    """The contract is on the base class: all four backends answer it --
    a CLI backend answers False even with a vision name, because its wire
    takes no image parts at all. Red on main: no such method.
    """
    from delfin.agent import api_client as A
    for cls in (A.OpenAIClient, A.CLIClient, A.APIClient, A.CodexCLIClient):
        assert callable(getattr(cls, "supports_images", None)), cls.__name__
    neutralise_host_trust_store(monkeypatch)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(vision=True))
    cli = A.CLIClient.__new__(A.CLIClient)
    cli.model = "qwen3-vl:4b"
    assert cli.supports_images() is False


# ---------------------------------------------------------------- wire tests
#
# The request-assembly sanitizer lives in OpenAIClient.stream_message
# (protected api_client patch). Two tests ride it; the CONTROL between
# them is green on base and proves the scripted endpoint delivers parts.

def test_the_wire_still_delivers_the_pixels_when_the_model_can_see_them(
        tmp_path, monkeypatch):
    """CONTROL (green on main and on the fix): a vision model on the
    OpenAI-compatible loop gets the image_url parts. This is the control
    the red wire tests need: the scripted endpoint really receives the
    row, so a missing part below is the change, not the harness.
    """
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=True, provider="ollama", model="qwen2.5-vl:7b"))
    _A, client, _gate = _parity_client(monkeypatch, tmp_path,
                                       model="qwen2.5-vl:7b")
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=True, provider="ollama", model="qwen2.5-vl:7b"))
    row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    requests = _scripted(client, [_answer()])
    list(client.stream_message("sys", [row], max_tokens=64))
    assert requests, "the scripted endpoint never saw a request"
    text = _all_text(requests[0])
    assert "image_url" in text, "CONTROL FAILED: the harness delivers no parts"


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: the "
           "history copy loop sits in delfin/agent/api_client.py, which "
           "this session may not write. RED on base: the loop copies the "
           "image part verbatim to a text-only model." + _PATCH_TAIL)
def test_the_wire_never_sends_the_pixels_to_a_text_only_model(tmp_path,
                                                              monkeypatch):
    """The user bug at the wire: a history row with image_url parts sent
    to a text-only model must arrive WITHOUT the part and WITH the note.
    Red on main: the copy loop sends the part verbatim (the endpoint
    rejects it) and says nothing about it.
    """
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=False, provider="ollama", model="text-model-y"))
    _A, client, _gate = _parity_client(monkeypatch, tmp_path,
                                       model="text-model-y")
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=False, provider="ollama", model="text-model-y"))
    row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    requests = _scripted(client, [_answer()])
    list(client.stream_message("sys", [row], max_tokens=64))
    assert requests
    text = _all_text(requests[0])
    assert "image_url" not in text and "data:image" not in text, (
        "image pixels were sent to a text-only model — the endpoint "
        "rejects them (user bug P2)")
    assert _NOTE_MARK in text, "the image was dropped silently"


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: the "
           "history copy loop sits in delfin/agent/api_client.py, which "
           "this session may not write. RED on base: the loop also drops "
           "the pairing keys' counterpart check -- with the sanitizer "
           "live, tool rows must still reach the wire byte-identical "
           "while the image row loses its pixels." + _PATCH_TAIL)
def test_the_sanitizer_keeps_tool_rows_byte_identical(tmp_path, monkeypatch):
    """With the sanitizer live, a tool round in the history must still
    reach the wire with its pairing keys, and only the image row changes.

    Red on main: the FIRST assertion already fails (the image part rides
    along to a text-only model); the tool-key assertions pin that the
    extracted copy loop is not allowed to lose keys when the patch lands.
    """
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=False, provider="ollama", model="text-model-y"))
    _A, client, _gate = _parity_client(monkeypatch, tmp_path,
                                       model="text-model-y")
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=False, provider="ollama", model="text-model-y"))
    history = [
        {"role": "user", "content": [
            {"type": "text", "text": "open it"},
            {"type": "image_url",
             "image_url": {"url": "data:image/png;base64,AANA"}}]},
        {"role": "assistant", "content": None, "tool_calls": [
            {"id": "call_7", "type": "function",
             "function": {"name": "bash", "arguments": "{}"}}]},
        {"role": "tool", "content": "done", "tool_call_id": "call_7",
         "name": "bash"},
    ]
    requests = _scripted(client, [_answer()])
    list(client.stream_message("sys", history, max_tokens=64))
    text = _all_text(requests[0])
    assert "image_url" not in text and "data:image" not in text
    assert '"tool_call_id": "call_7"' in text
    assert '"id": "call_7"' in text
    assert _NOTE_MARK in text


# -------------------------------------------------------------- engine turn
#
# The engine-side gate and wire sanitizer ride the tracked engine patch
# (delfin/agent/engine.py, protected). The harness drives the engine's own
# stream_response; only the transport is faked.

def _engine(tmp_path, monkeypatch, *, vision: bool, model="m"):
    """A real engine whose client answers the capability question.

    Only the transport is a fake (it records the wire and answers); the
    engine's own history, row builder and request assembly are the
    product's. ``mc.resolve`` is pinned before init so the engine's
    capability store holds the given answer without any probe.
    """
    from unittest.mock import MagicMock, patch

    from delfin.agent import engine as E
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    caps = _caps(vision=vision, model=model)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    with patch("delfin.agent.engine.create_client"):
        e = E.AgentEngine(repo_dir=ws, backend="api", provider="ollama",
                          model=model, mode="solo", api_key=_KEY)
    e._active_capabilities = caps
    client = MagicMock()
    client.model = model
    client.supports_images = lambda *a, **k: vision
    seen: list[list] = []

    def _gen(**kw):
        seen.append(copy.deepcopy(kw.get("messages")))
        yield StreamEvent(type="text_delta", text="fine")
        yield StreamEvent(type="message_delta", input_tokens=5,
                          output_tokens=7, cost_usd=0.0)

    client.stream_message = _gen
    e.client = client
    e._wire_seen = seen
    return e


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/engine.images-text-only.patch applied: the gate "
           "sits in delfin/agent/engine.py, which this session may not "
           "write. RED on base: the row is the bare prompt -- the image "
           "was dropped silently, no note." + _PATCH_TAIL)
def test_a_turn_with_an_image_on_a_text_only_model_sends_a_note(tmp_path,
                                                                monkeypatch):
    """The user bug, through the engine's own turn.

    The request must contain NO image part, no data URI, and MUST carry
    the note naming the file -- never an error, never silently dropped.
    Red on main: the row is plain text without any note (the image is
    dropped silently), so the note assertion fails.
    """
    from delfin.agent.image_input import text_image_note
    eng = _engine(tmp_path, monkeypatch, vision=False)
    eng.stream_response("look at this?", images=[_png(tmp_path)])
    wire = eng._wire_seen[-1]
    joined = _all_text(wire)
    assert "image_url" not in joined and "data:image" not in joined, (
        "image pixels were sent to a text-only model")
    user = [m for m in wire if m.get("role") == "user"][-1]
    text = str(user.get("content"))
    assert text_image_note("", ["shot.png"]) in text, (
        f"the image was dropped silently; the model was never told: {text!r}")


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/engine.images-text-only.patch applied: the note "
           "row is built in delfin/agent/engine.py, which this session may "
           "not write. RED on base: the first turn's row is the bare "
           "prompt, so the second request carries neither note nor trace."
           + _PATCH_TAIL)
def test_the_note_survives_into_every_later_request(tmp_path, monkeypatch):
    """A history with an image: the note is in the row's TEXT, so every
    later request carries it and none carries the pixels.

    Red on main: the first turn's row is the bare prompt (silent drop),
    so the second request carries neither note nor trace of the image.
    """
    eng = _engine(tmp_path, monkeypatch, vision=False)
    eng.stream_response("look at this?", images=[_png(tmp_path)])
    eng.stream_response("and now?")
    assert len(eng._wire_seen) == 2, "the second turn never reached the wire"
    joined = _all_text(eng._wire_seen[1])
    assert _NOTE_MARK in joined, (
        "the note vanished before the second request")
    assert "image_url" not in joined
    assert any("now" in str(m.get("content"))
               for m in eng._wire_seen[1] if m.get("role") == "user")


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/engine.images-text-only.patch applied: the "
           "history note is written in delfin/agent/engine.py, which this "
           "session may not write. RED on base: the row is the bare "
           "prompt -- neither note nor name." + _PATCH_TAIL)
def test_the_history_note_names_the_file(tmp_path, monkeypatch):
    """The history row itself: the note names the file so the agent can
    open it later; the pixels never entered it for a text-only model.

    Red on main: the row is the bare prompt -- neither note nor name.
    """
    eng = _engine(tmp_path, monkeypatch, vision=False)
    eng.stream_response("look at this?", images=[_png(tmp_path)])
    row = [m for m in eng.messages if m.get("role") == "user"][-1]
    content = row["content"]
    assert isinstance(content, str) and _NOTE_MARK in content
    assert "shot.png" in content


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: the "
           "history copy loop sits in delfin/agent/api_client.py, which "
           "this session may not write. RED on base: request 2 re-sends "
           "the stored image_url part to the switched text-only model."
           + _PATCH_TAIL)
def test_a_resumed_history_row_loses_its_pixels_on_the_wire(tmp_path,
                                                            monkeypatch):
    """Model switch mid-session (the resume/switch case at the wire).

    A history whose user row carries image parts -- built under a vision
    model, exactly what a resume restores from disk -- is sent FIRST to a
    vision model (row keeps its parts) and then, after the operator
    switches ``client.model`` to a text-only one, must arrive WITHOUT the
    part and WITH the note. Red on main: request 2 copies the stored
    image_url part verbatim to the text-only model.
    """
    row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=True, provider="ollama", model="qwen2.5-vl:7b"))
    _A, client, _gate = _parity_client(monkeypatch, tmp_path,
                                       model="qwen2.5-vl:7b")
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=True, provider="ollama", model="qwen2.5-vl:7b"))
    requests = _scripted(client, [_answer(), _answer()])
    # Turn 1 under the vision model: parts ride along (CONTROL).
    list(client.stream_message("sys", [row], max_tokens=64))
    assert "image_url" in _all_text(requests[0]), (
        "CONTROL FAILED: the vision model must receive the parts")
    # The operator switches the session to a text-only model; the history
    # is untouched -- this is what a resume from disk hands back.
    client.model = "text-model-y"
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: _caps(
        vision=False, provider="ollama", model="text-model-y"))
    list(client.stream_message("sys", [row], max_tokens=64))
    joined = _all_text(requests[1])
    assert "image_url" not in joined and "data:image" not in joined, (
        "the resumed history re-sent stored image pixels to a text-only "
        "model")
    assert _NOTE_MARK in joined, "the stored image vanished without a note"


# ------------------------------------------------------------ view_image

class _Fn:
    def __init__(self, name, arguments):
        self.name = name
        self.arguments = json.dumps(arguments)


class _Call:
    def __init__(self, name, arguments, call_id="call_1"):
        self.index = 0
        self.id = call_id
        self.type = "function"
        self.function = _Fn(name, arguments)


def _tool_round(name, arguments):
    """One scripted assistant round that calls a tool."""
    return _Stream([
        _Chunk([_Choice(_Delta(content="", tool_calls=[_Call(name, arguments)]),
                        finish="tool_calls")]),
    ])


def _view_image_loop(tmp_path, monkeypatch, *, vision: bool):
    """Drive the REAL round loop with a scripted view_image call.

    The client is the product's own; the resolve pin is set AFTER
    ``_make_client`` (which pins its own caps) so the loop -- which
    imports ``resolve`` at call time -- sees the capability under test.
    """
    png = tmp_path / "opened.png"
    png.write_bytes(_PNG)
    _A, client, _gate = _parity_client(monkeypatch, tmp_path, model="m")
    caps = _caps(vision=vision, provider="ollama", model="m")
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    requests = _scripted(client, [
        _tool_round("view_image", {"path": str(png)}),
        _answer("I saw it"),
    ])
    for _ in client.stream_message(
            "sys", [{"role": "user", "content": "open the png"}],
            max_tokens=64):
        pass
    return requests


@pytest.mark.xfail(
    strict=True,
    reason="needs patches/api_client.images-text-only.patch applied: the "
           "injection sits in delfin/agent/api_client.py, which this "
           "session may not write. RED on base: the injection is gated on "
           "vision with no else branch -- the image vanishes without a "
           "trace." + _PATCH_TAIL)
def test_view_image_on_a_text_only_model_leaves_a_note_not_nothing(
        tmp_path, monkeypatch):
    """The agent opens an image on a text-only model: the next request
    must carry the omission note (naming the file), never raw pixels and
    never silence.

    Red on main: the injection is gated on vision and the else branch
    does not exist — the image vanishes without a trace.
    """
    requests = _view_image_loop(tmp_path, monkeypatch, vision=False)
    assert len(requests) == 2, (
        f"the scripted tool round never dispatched (requests={len(requests)})")
    text = _all_text(requests[1])
    assert "image_url" not in text
    assert _NOTE_MARK in text and "opened.png" in text, (
        "the opened image was dropped silently on a text-only model")


def test_view_image_on_a_vision_model_still_delivers_the_pixels(
        tmp_path, monkeypatch):
    """CONTROL: on a vision model the image still rides as an image_url
    row (green on main and on the fix)."""
    requests = _view_image_loop(tmp_path, monkeypatch, vision=True)
    assert len(requests) == 2
    text = _all_text(requests[1])
    assert "image_url" in text and _NOTE_MARK not in text
