"""Vision wiring: image pixels reach a vision-capable model as image_url
content; non-vision models / the CLI backend get a text fallback."""

from __future__ import annotations

import pytest

from delfin.agent import api_client as _api
from delfin.agent import model_capabilities as mc
from delfin.agent.engine import AgentEngine

# 1x1 transparent PNG
_PNG = bytes.fromhex(
    "89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c489"
    "0000000d49444154789c626001000000050001a5f645400000000049454e44ae426082"
)


#: A synthetic key: no request is sent, the client is only built.
_KEY = "sk-vision-wiring-test"  # secret-guard: allow (synthetic DELFIN test sample)


def _img(tmp_path):
    p = tmp_path / "x.png"
    p.write_bytes(_PNG)
    return str(p)


def _engine(tmp_path, monkeypatch, *, supports_vision, provider="ollama"):
    caps = mc.ModelCapabilities(
        model="qwen3-vl:4b", provider=provider, context_window=32768,
        supports_tools=True, supports_vision=supports_vision,
        num_ctx_override=32768)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    eng = AgentEngine(repo_dir=str(tmp_path), backend="api",
                      provider=provider, model="qwen3-vl:4b",
                      api_key=_KEY)
    eng._active_capabilities = caps
    return eng


#: The strict-xfail tail shared by tests whose fix rides the tracked
#: engine patch (repo precedent: name the patch, forbid a silent XPASS).
_PATCH_TAIL = (
    " STRICT: a pass after the patch is applied must be reported and the "
    "marker removed, never a silent XPASS.")


def test_vision_model_gets_image_url_content(tmp_path, monkeypatch):
    eng = _engine(tmp_path, monkeypatch, supports_vision=True)
    msg = eng._build_user_message("what is this?", [_img(tmp_path)])
    assert isinstance(msg["content"], list)
    types = [p.get("type") for p in msg["content"]]
    assert "image_url" in types and "text" in types
    url = next(p["image_url"]["url"] for p in msg["content"]
               if p.get("type") == "image_url")
    assert url.startswith("data:image/png;base64,")


def test_non_vision_model_text_fallback(tmp_path, monkeypatch):
    """A non-vision model gets the text fallback WITH the omission note:
    the row names what was attached so the model can open the file itself
    (package b1images). Drives the committed ``content_with_image_note``
    builder — the same one the engine's row builder calls once the wiring
    patch is applied.
    Red on the base: the builder does not exist (ImportError).
    """
    from delfin.agent.image_input import content_with_image_note
    eng = _engine(tmp_path, monkeypatch, supports_vision=False)
    # The engine's own row builder, WITH an image: text only, no pixels
    # (holds with and without the engine wiring patch applied).
    msg = eng._build_user_message("hi", [_img(tmp_path)])
    assert isinstance(msg["content"], str) and msg["content"].startswith("hi")
    assert "data:image" not in msg["content"]
    parts = [
        {"type": "text", "text": "hi"},
        {"type": "image_url", "image_url":
            {"url": "data:image/png;base64,AANA"}},
    ]
    note = content_with_image_note(parts, can_see=False)
    assert note.startswith("hi")
    assert "[image omitted:" in note and "1 image" in note


def test_no_images_plain_text(tmp_path, monkeypatch):
    eng = _engine(tmp_path, monkeypatch, supports_vision=True)
    assert eng._build_user_message("hi", None)["content"] == "hi"


@pytest.mark.parametrize("provider", ["ollama", "kit", "blablador", "openai"])
def test_every_openai_compatible_provider_gets_the_pixels(tmp_path,
                                                          monkeypatch,
                                                          provider):
    """The image path is decided by the client that was built, not by a
    list of provider names. blablador runs through the same
    OpenAI-compatible client as kit and was left out of such a list, so a
    vision model there was sent text only."""
    eng = _engine(tmp_path, monkeypatch, supports_vision=True,
                  provider=provider)
    msg = eng._build_user_message("what is this?", [_img(tmp_path)])
    assert isinstance(msg["content"], list), (provider, msg["content"])
    assert "image_url" in [p.get("type") for p in msg["content"]]


def test_a_client_without_image_parts_gets_text(tmp_path, monkeypatch):
    """The CLI backends take another image format: whatever the provider
    name says, a client that does not declare image parts gets text — and
    the text names the omitted image, never a silent drop. Drives the
    committed ``client_supports_images``: the wire half alone refuses.
    Red on the base: the builder does not exist (ImportError).
    """
    from delfin.agent.image_input import client_supports_images
    eng = _engine(tmp_path, monkeypatch, supports_vision=True)
    eng.client = _api.CLIClient.__new__(_api.CLIClient)
    eng.client.model = "qwen3-vl:4b"
    assert eng.client.accepts_image_parts is False      # the wire half
    assert client_supports_images(eng.client, eng._active_capabilities) is False
    msg = eng._build_user_message("hi", [_img(tmp_path)])
    assert isinstance(msg["content"], str) and msg["content"].startswith("hi")
    assert "data:image" not in msg["content"]


def test_only_the_openai_compatible_client_declares_image_parts():
    assert _api.OpenAIClient.accepts_image_parts is True
    for cls in (_api.CLIClient, _api.APIClient, _api.CodexCLIClient):
        assert cls.accepts_image_parts is False, cls.__name__
