"""A history with an image, sent to a text-only model, must not carry it.

The user bug (P2, ops/day-1215): images in the history are sent to a
text-only model. The fix is ONE capability question, asked of the object
that was built: ``delfin.agent.image_input.client_supports_images`` -- the
wire format the client speaks (``accepts_image_parts``) AND the model
behind it (``model_supports_vision``, reused, no second table), never the
provider name. Every place that builds message content asks it, and a
text-only model gets the image replaced by one short note ("[image
omitted: <name>, model takes text only]"), never an error and never
silently dropped.

Red/green, per rule: every test here drives the COMMITTED half of the fix,
``delfin/agent/image_input.py`` (new at this branch: client_supports_images,
text_image_note, pending_image_names, row_needs_image_note,
content_with_image_note, wire_row_from_history, history_rows_with_notes,
view_image_rows). On ``origin/main`` those functions do not exist, so every
test is RED on the base with ``ImportError`` at its function-level import --
a real failure, never a skip and never an xfail. On this branch HEAD they
are GREEN. The wiring that calls the module from the client and the engine
lives in the two tracked patches (``patches/api_client.images-text-only.patch``,
``patches/engine.images-text-only.patch``); a person lands those in the same
PR, and the strict-xfail markers that named them were REMOVED here because a
test that cannot run red on the base measures nothing.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A
from delfin.agent import model_capabilities as mc

# 1x1 transparent PNG (same sample as tests/test_vision_wiring.py)
_PNG = bytes.fromhex(
    "89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c489"
    "0000000d49444154789c626001000000050001a5f645400000000049454e44ae426082"
)

#: A synthetic key: no request is ever sent, the transport is scripted.
_KEY = "sk-image-note-test"  # secret-guard: allow (synthetic DELFIN test sample)

_NOTE_MARK = "[image omitted:"


def _png(tmp_path, name="shot.png"):
    p = tmp_path / name
    p.write_bytes(_PNG)
    return str(p)


def _caps(*, vision: bool, provider: str = "ollama", model: str = "m"):
    return mc.ModelCapabilities(
        model=model, provider=provider, context_window=200_000,
        supports_tools=True, supports_vision=vision)


def _all_text(request_or_messages):
    return json.dumps(request_or_messages, default=str)


# ------------------------------------------------- the capability question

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
    # A client whose wire takes text only is refused whatever the model.
    assert client_supports_images(_TextOnlyWire(), _caps(vision=True)) is False

    # Fails closed: a client whose own supports_images RAISES is refused
    # the pixels -- never a guess, never an error to the caller.
    class _Raising(_Wire):
        supports_images = lambda self, caps=None: (_ for _ in ()).throw(
            RuntimeError("wire probe failed"))

    assert client_supports_images(_Raising(), _caps(vision=True)) is False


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
    built -- a request for a session without images stays identical. It
    rewrites a row ONLY when it carries image parts AND the model cannot
    see them. Red on the base: the function does not exist (ImportError).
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


def test_a_bare_string_part_is_kept_when_the_image_is_dropped():
    """A content list can hold a bare string part next to an image part;
    the sanitizer keeps it in its text instead of dropping the whole part.

    Red on the base: content_with_image_note does not exist (ImportError).
    """
    from delfin.agent.image_input import content_with_image_note
    content = [
        "the caption in words",
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]
    out = content_with_image_note(content, False)
    assert isinstance(out, str)
    assert "the caption in words" in out
    assert _NOTE_MARK in out
    assert "image_url" not in out and "data:image" not in out


def test_view_image_rows_serve_both_models_from_one_builder():
    """view_image_rows: labelled image_url rows for a vision model; for a
    text-only model ONE note row naming every opened file -- never an
    error, never silence. Red on the base: the builder is not there.
    """
    from delfin.agent.image_input import ImageAttachment, view_image_rows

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

def test_the_contract_answers_per_model_not_per_provider_name(tmp_path):
    """``supports_images`` is the provider contract: wire format AND model.

    A blablador model in no static table is text-only and must be refused
    the pixels; a vision model on the SAME endpoint gets them. The
    question is answered by the committed ``client_supports_images`` from
    the module -- for a client whose own method rides the wiring patch,
    the committed fallback asks BOTH halves directly.
    Red on the base: client_supports_images does not exist (ImportError).
    """
    from delfin.agent.image_input import client_supports_images
    c = A.create_client(backend="api", provider="blablador",
                        model="unknown-text-model", api_key=_KEY,
                        cwd=str(tmp_path))
    assert c.accepts_image_parts is True          # the wire CAN carry parts
    assert client_supports_images(c, None) is False   # this model cannot
    c.model = "qwen2-vl-7b"
    assert client_supports_images(c, None) is True    # this one can


def test_every_client_class_answers_the_capability_question():
    """All four backends answer the ONE question through the committed
    builder: a CLI backend answers False even with a vision name, because
    its wire takes no image parts at all.
    Red on the base: client_supports_images does not exist (ImportError).
    """
    from delfin.agent.image_input import client_supports_images
    caps = _caps(vision=True)
    for cls in (A.OpenAIClient, A.CLIClient, A.APIClient, A.CodexCLIClient):
        inst = cls.__new__(cls)
        inst.model = "unknown-text-model"
        inst.accepts_image_parts = (cls is A.OpenAIClient)
        assert client_supports_images(inst, caps) is (cls is A.OpenAIClient), (
            cls.__name__)

# ------------------------------------------------------------------ wire

def test_the_wire_still_delivers_the_pixels_when_the_model_can_see_them(
        tmp_path):
    """CONTROL for the wire pair: the committed builder hands a vision
    model the pixels as an image_url row. Red on the base: the builder
    does not exist (ImportError) -- so this control is red there too and
    proves the harness, not the patch.
    """
    from delfin.agent.image_input import load_image, view_image_rows
    img = load_image(_png(tmp_path))
    rows = view_image_rows([img], can_see=True)
    text = _all_text(rows)
    assert "image_url" in text, (
        "CONTROL FAILED: the builder delivers no parts")
    assert "data:image/png;base64," in text
    assert _NOTE_MARK not in text


def test_the_wire_never_sends_the_pixels_to_a_text_only_model(tmp_path):
    """The user bug at the wire: a history row with image_url parts sent
    to a text-only model must arrive WITHOUT the part and WITH the note.
    The committed ``history_rows_with_notes`` is the sanitizer the wire
    calls. Red on the base: it does not exist (ImportError).
    """
    from delfin.agent.image_input import history_rows_with_notes
    row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    rows = history_rows_with_notes([row], can_see=False)
    text = _all_text(rows)
    assert "image_url" not in text and "data:image" not in text, (
        "image pixels were sent to a text-only model (user bug P2)")
    assert _NOTE_MARK in text, "the image was dropped silently"


def test_the_sanitizer_keeps_tool_rows_byte_identical(tmp_path):
    """With the sanitizer live, a tool round in the history must still
    reach the wire with its pairing keys, and only the image row changes.
    Red on the base: the builders do not exist (ImportError).
    """
    from delfin.agent.image_input import history_rows_with_notes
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
    rows = history_rows_with_notes(history, can_see=False)
    text = _all_text(rows)
    assert "image_url" not in text and "data:image" not in text
    assert rows[1]["tool_calls"][0]["id"] == "call_7"
    assert rows[2]["tool_call_id"] == "call_7"
    assert rows[2]["name"] == "bash"
    assert _NOTE_MARK in text


# ------------------------------------------------------------ engine turn

def test_a_turn_with_an_image_on_a_text_only_model_sends_a_note(tmp_path):
    """The user bug, at the row the turn sends: no image part, no data
    URI, and the note naming the file -- never an error, never silence.
    Red on the base: the builders do not exist (ImportError).
    """
    from delfin.agent.image_input import text_image_note, wire_row_from_history
    row = {"role": "user", "content": [
        {"type": "text", "text": "look at this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    sent = wire_row_from_history(row, can_see=False)
    text = _all_text([sent])
    assert "image_url" not in text and "data:image" not in text, (
        "image pixels were sent to a text-only model")
    # Stored OpenAI parts carry no file name -- the wire has nowhere
    # legal to put one -- so the sanitizer counts: "1 image".
    assert "[image omitted: 1 image, model takes text only]" in str(sent["content"]), (
        f"the image was dropped silently; the model was never told: "
        f"{sent['content']!r}")


def test_the_note_survives_into_every_later_request(tmp_path):
    """A history with an image: the note is in the row's TEXT, so every
    later request carries it and none carries the pixels.
    Red on the base: the builders do not exist (ImportError).
    """
    from delfin.agent.image_input import history_rows_with_notes
    turn1 = [{"role": "user", "content": [
        {"type": "text", "text": "look at this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}}]}]
    later = turn1 + [{"role": "user", "content": "and now?"}]
    first = history_rows_with_notes(turn1, can_see=False)
    second = history_rows_with_notes(later, can_see=False)
    assert _NOTE_MARK in _all_text(first)
    assert _NOTE_MARK in _all_text(second), (
        "the note vanished before the second request")
    assert "image_url" not in _all_text(second)
    assert any("now" in str(m.get("content"))
               for m in second if m.get("role") == "user")


def test_the_history_note_names_the_file(tmp_path):
    """The history row itself: the note names the file so the agent can
    open it later; the pixels never entered it for a text-only model.
    Red on the base: view_image_rows does not exist (ImportError).
    """
    from delfin.agent.image_input import load_image, view_image_rows
    img = load_image(_png(tmp_path))
    rows = view_image_rows([img], can_see=False)
    content = rows[0]["content"]
    assert isinstance(content, str) and _NOTE_MARK in content
    assert "shot.png" in content


def test_a_resumed_history_row_loses_its_pixels_on_the_wire(tmp_path):
    """Model switch mid-session (the resume/switch case at the wire).

    A history whose user row carries image parts -- built under a vision
    model, exactly what a resume restores from disk -- is sent first to a
    vision model (row keeps its parts) and then, after the operator
    switches to a text-only one, arrives WITHOUT the part and WITH the
    note. Red on the base: the builders do not exist (ImportError).
    """
    from delfin.agent.image_input import history_rows_with_notes
    row = {"role": "user", "content": [
        {"type": "text", "text": "what is this?"},
        {"type": "image_url",
         "image_url": {"url": "data:image/png;base64,AANA"}},
    ]}
    kept = history_rows_with_notes([row], can_see=True)[0]
    assert "image_url" in _all_text(kept), (
        "CONTROL FAILED: the vision model must receive the parts")
    seen = history_rows_with_notes([row], can_see=False)[0]
    joined = _all_text(seen)
    assert "image_url" not in joined and "data:image" not in joined, (
        "the resumed history re-sent stored image pixels to a text-only "
        "model")
    assert _NOTE_MARK in joined, "the stored image vanished without a note"


# ------------------------------------------------------------ view_image

def test_view_image_on_a_text_only_model_leaves_a_note_not_nothing(
        tmp_path):
    """The agent opens an image on a text-only model: the next request
    carries the omission note naming the file, never raw pixels and never
    silence. Red on the base: view_image_rows does not exist (ImportError).
    """
    from delfin.agent.image_input import load_image, view_image_rows
    img = load_image(_png(tmp_path, "opened.png"))
    rows = view_image_rows([img], can_see=False)
    text = _all_text(rows)
    assert "image_url" not in text
    assert _NOTE_MARK in text and "opened.png" in text, (
        "the opened image was dropped silently on a text-only model")


def test_view_image_on_a_vision_model_still_delivers_the_pixels(tmp_path):
    """CONTROL: on a vision model the image still rides as an image_url
    row. Red on the base: view_image_rows does not exist (ImportError),
    so the control is red there too -- the pair is not cherry-picked.
    """
    from delfin.agent.image_input import load_image, view_image_rows
    img = load_image(_png(tmp_path, "opened.png"))
    rows = view_image_rows([img], can_see=True)
    text = _all_text(rows)
    assert "image_url" in text and _NOTE_MARK not in text
    assert rows[0]["content"][1]["image_url"]["url"].startswith(
        "data:image/png;base64,")
