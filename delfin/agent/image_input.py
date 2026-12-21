"""Multimodal image input helpers.

Some KIT-Toolbox-hosted models accept image content. This module
provides a thin layer that:

  - validates an image (size cap, MIME type)
  - encodes it as base64 with a data: URI
  - converts to OpenAI's chat-completions ``image_url`` content shape
  - falls back gracefully (returns a text-only message) when the
    model is known to NOT support vision

Model capability detection is best-effort: a small allow-list lives
in ``_VISION_CAPABLE_PATTERNS``. Unknown models get an OPT-IN
behaviour — they receive the image only when the caller passes
``force=True``.

Hard caps:

  - 8 MB raw, 12 MB base64
  - PNG / JPEG / WebP / GIF
  - max 10 images per message (the API will reject more anyway)
"""

from __future__ import annotations

import base64
import mimetypes
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

_MAX_BYTES = 8 * 1024 * 1024
_ALLOWED_MIMES = {"image/png", "image/jpeg", "image/webp", "image/gif"}
_MAX_PER_MESSAGE = 10

# Patterns matched against model name (case-insensitive). Models we
# know support vision today; conservative on purpose.
_VISION_CAPABLE_PATTERNS = (
    r"gpt-4\.?\d*",            # GPT-4 family (vision enabled in most variants)
    r"gpt-5",                  # GPT-5 family
    r"o4-mini",
    r"claude-(sonnet|opus|haiku)",
    r"gemini-1\.5",
    r"gemini-2",
    r"llava",
    r"qwen2-vl",
)


@dataclass
class ImageAttachment:
    bytes_: bytes
    mime: str
    source_path: Path | None = None

    def data_uri(self) -> str:
        b64 = base64.b64encode(self.bytes_).decode("ascii")
        return f"data:{self.mime};base64,{b64}"

    def size_bytes(self) -> int:
        return len(self.bytes_)


class ImageError(ValueError):
    pass


def client_supports_images(client: Any, caps: "Any | None" = None) -> bool:
    """Ask the ONE capability question of a built client.

    Prefers the client's own ``supports_images`` (the client's own
    contract); a test double or out-of-tree client that predates the
    method is answered by BOTH halves directly — its wire flag AND
    ``model_supports_vision`` — which is what the engine's split call
    sites asked before, now in one question. Fails closed: a raising
    answer means no images, never a guess.
    """
    ask = getattr(client, "supports_images", None)
    if callable(ask):
        try:
            return bool(ask(caps))
        except Exception:
            return False
    if not getattr(client, "accepts_image_parts", False):
        return False
    return model_supports_vision(getattr(client, "model", "") or "", caps)


def text_image_note(text: str, names: list[str]) -> str:
    """The ONE note an image the model will not receive gets.

    Short, plain, and the same sentence at every site that declines to
    send pixels: the model is told an image was attached and what it is
    called, so it can act on the file (read_file, view_image) instead of
    hallucinating its content. Never an error, never silence.
    """
    head = (text or "").rstrip()
    note = "[image omitted: %s, model takes text only]" % (
        ", ".join(n for n in names if n) or "image")
    return f"{head}\n\n{note}" if head else note


def pending_image_names(images: list) -> list[str]:
    """The file names of loaded ``ImageAttachment``\\ s, as the note says."""
    return [(getattr(img, "source_path", None) and img.source_path.name)
            or "image" for img in images]


def _is_image_part(part: Any) -> bool:
    """One content part that carries an image, in any of the three shapes
    a history row can hold it (OpenAI ``image_url``, Anthropic ``source``,
    or the bare ``image`` type the CLI backends use)."""
    return (isinstance(part, dict)
            and (part.get("type") in ("image", "image_url")
                 or "image_url" in part or "source" in part))


def row_needs_image_note(content: Any, can_see: bool) -> bool:
    """True when THIS content carries image parts a text-only model would
    get anyway. Content without images is never rewritten -- a request to
    a text-only model must stay byte-identical to what it was before
    images existed (the provider-request parity snapshots depend on it).
    """
    return (not can_see) and isinstance(content, list) and any(
        _is_image_part(p) for p in content)


def content_with_image_note(content: Any, can_see: bool) -> Any:
    """One message's content as it goes to a model that cannot see.

    Text parts are kept, image parts are dropped and named in ONE shared
    note (``text_image_note``). Stored OpenAI parts carry no file name --
    the wire has nowhere legal to put one -- so unnamed images are counted
    (``1 image``/``2 images``). Anything already text, or content for a
    model that can see, is returned unchanged (same object, not a copy).
    """
    if not row_needs_image_note(content, can_see):
        return content
    texts: list[str] = []
    images = 0
    for part in content:
        if _is_image_part(part):
            images += 1
        elif isinstance(part, dict) and part.get("text"):
            texts.append(str(part["text"]))
        elif isinstance(part, str):
            texts.append(part)
    names = [f"{images} images" if images != 1 else "1 image"]
    return text_image_note("\n\n".join(texts), names)


def wire_row_from_history(msg: dict, *, can_see: bool) -> dict:
    """One history row as it goes on the OpenAI wire: role, content
    (image parts replaced by the shared note when the model cannot see
    them), plus the tool-pairing keys that keep a tool round sendable.

    Moved verbatim out of ``OpenAIClient.stream_message`` (where it was a
    copy loop inline in the request assembly) with the sanitizing added.
    """
    row = {"role": msg["role"],
           "content": content_with_image_note(msg["content"], can_see)}
    for key in ("tool_calls", "tool_call_id", "name"):
        if msg.get(key) is not None:
            row[key] = msg[key]
    return row


def history_rows_with_notes(messages: "list[dict]", *,
                            can_see: bool) -> "list[dict]":
    """The request rows for a whole history, image-sanitized per model.

    Same keys as the rows the inline copy loop in
    ``OpenAIClient.stream_message`` built before: a session without image
    parts gets byte-identical rows (row_needs_image_note only fires on
    content that carries image parts).
    """
    return [wire_row_from_history(msg, can_see=can_see) for msg in messages]


def view_image_rows(images: list, *, can_see: bool) -> "list[dict]":
    """Rows for images the agent opened with view_image this round.

    Vision model: one image_url row per image, labelled with its file
    name, as before. Text-only model: ONE note row naming every omitted
    file -- never an error, never silence. Returns [] for nothing to do.
    """
    if not images:
        return []
    if can_see:
        rows = []
        for img in images:
            nm = (img.source_path.name if img.source_path else "image")
            rows.append({"role": "user", "content": [
                {"type": "text", "text": f"[Image you opened: {nm}]"},
                {"type": "image_url", "image_url": {"url": img.data_uri()}},
            ]})
        return rows
    return [{"role": "user",
             "content": text_image_note("[Images you opened were omitted]",
                                        pending_image_names(images))}]


def model_supports_vision(model: str, caps: "Any | None" = None) -> bool:
    """True if ``model`` can accept image content.

    When a resolved ``ModelCapabilities`` is passed (preferred), trust its
    ``supports_vision`` flag — this lets local vision models (llava,
    qwen2-vl, llama3.2-vision) discovered via Ollama's ``/api/show``
    capability array be recognised without touching the static allow-list.
    Falls back to the name pattern when ``caps`` is None.
    """
    if caps is not None:
        try:
            return bool(caps.supports_vision)
        except Exception:
            pass
    if not model:
        return False
    m = model.lower()
    return any(re.search(p, m) for p in _VISION_CAPABLE_PATTERNS)


def load_image(path: Path | str) -> ImageAttachment:
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise ImageError(f"image not found: {p}")
    mime, _ = mimetypes.guess_type(str(p))
    if mime is None or mime not in _ALLOWED_MIMES:
        raise ImageError(
            f"unsupported MIME type {mime!r} for {p.name} — "
            f"allowed: {sorted(_ALLOWED_MIMES)}"
        )
    raw = p.read_bytes()
    if len(raw) > _MAX_BYTES:
        raise ImageError(
            f"image too large ({len(raw):,} > {_MAX_BYTES:,} B)"
        )
    return ImageAttachment(bytes_=raw, mime=mime, source_path=p)


def to_openai_content(
    text: str,
    images: list[ImageAttachment] | None = None,
    *,
    model: str = "",
    force: bool = False,
    caps: "Any | None" = None,
) -> Any:
    """Build a chat-completions ``content`` value for a multimodal turn.

    Returns either a plain string (no images / unsupported model) or a
    list of content parts in OpenAI's mixed-content format. ``caps`` is an
    optional resolved ModelCapabilities used for vision detection.
    """
    images = images or []
    if not images:
        return text
    if len(images) > _MAX_PER_MESSAGE:
        raise ImageError(
            f"too many images ({len(images)} > {_MAX_PER_MESSAGE})"
        )
    if not (force or model_supports_vision(model, caps)):
        # The ONE shared note (text_image_note): every site that declines
        # to send pixels says this same sentence, naming the files.
        return text_image_note(text, pending_image_names(images))
    parts: list[dict] = [{"type": "text", "text": text}] if text else []
    for img in images:
        parts.append({
            "type": "image_url",
            "image_url": {"url": img.data_uri()},
        })
    return parts


__all__ = [
    "ImageAttachment",
    "ImageError",
    "client_supports_images",
    "content_with_image_note",
    "history_rows_with_notes",
    "model_supports_vision",
    "load_image",
    "pending_image_names",
    "row_needs_image_note",
    "text_image_note",
    "to_openai_content",
    "view_image_rows",
    "wire_row_from_history",
]
