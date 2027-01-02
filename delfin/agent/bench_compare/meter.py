"""Tokens and models of one run, read at the forwarder, the same for every arm.

The forwarder (``branch_cage.Injection.meter``) hands each finished model
request here: the request body and the relayed answer. An arm's own token
report is not used -- each agent counts differently, and the checked party
does not supply the measurement.

Per request: the ``usage`` the endpoint returned (``prompt_tokens``,
``completion_tokens``), when there is one; and always an estimate, a
quarter token per character of the request's messages and of the answer's
content (text, reasoning and tool-call arguments). A run's ``tokens`` is
the reported sum when every request carried ``usage``, else the estimate
for all of them (``tokens_method`` says which), so two arms are never
compared on two methods.
"""
from __future__ import annotations

import json
import threading
from typing import Optional

#: Characters per token of the estimate.
CHARS_PER_TOKEN = 4


def _content_chars(message: dict) -> int:
    n = 0
    for key in ("content", "reasoning_content", "reasoning"):
        v = message.get(key)
        if isinstance(v, str):
            n += len(v)
        elif isinstance(v, list):
            n += sum(len(str(p.get("text", ""))) if isinstance(p, dict) else len(str(p))
                     for p in v)
    for call in message.get("tool_calls") or []:
        if isinstance(call, dict):
            fn = call.get("function") or {}
            n += len(str(fn.get("name") or "")) + len(str(fn.get("arguments") or ""))
    return n


def _usage(obj) -> Optional[tuple[int, int]]:
    u = obj.get("usage") if isinstance(obj, dict) else None
    if isinstance(u, dict) and isinstance(u.get("prompt_tokens"), int):
        return int(u["prompt_tokens"]), int(u.get("completion_tokens") or 0)
    return None


def read_answer(data: bytes) -> tuple[int, Optional[tuple[int, int]]]:
    """``(content characters, usage or None)`` of one answer: a JSON body
    or an event stream of ``data:`` lines."""
    text = data.decode("utf-8", "replace")
    stripped = text.lstrip()
    if stripped.startswith("{"):
        try:
            obj = json.loads(stripped)
        except ValueError:
            return len(text), None
        chars = sum(_content_chars(c.get("message") or {}) for c in obj.get("choices") or []
                    if isinstance(c, dict))
        return chars, _usage(obj)
    chars, usage = 0, None
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("data:"):
            continue
        payload = line[5:].strip()
        if not payload or payload == "[DONE]":
            continue
        try:
            obj = json.loads(payload)
        except ValueError:
            continue
        usage = _usage(obj) or usage
        for c in obj.get("choices") or []:
            if isinstance(c, dict):
                chars += _content_chars(c.get("delta") or c.get("message") or {})
    return chars, usage


class Meter:
    """The callback for one run's injection, and its totals."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self.requests: list[dict] = []

    def __call__(self, ex: dict) -> None:
        body = ex.get("request") or b""
        model, prompt_chars = "", len(body)
        try:
            req = json.loads(body.decode("utf-8", "replace")) if body else {}
        except ValueError:
            req = {}
        if isinstance(req, dict):
            model = str(req.get("model") or "")
            msgs = req.get("messages")
            if isinstance(msgs, list):
                prompt_chars = sum(_content_chars(m) for m in msgs if isinstance(m, dict))
        chars, usage = read_answer(ex.get("response") or b"")
        row = {"path": ex.get("path", ""), "status": ex.get("status", 0), "model": model,
               "prompt_chars": prompt_chars, "answer_chars": chars, "usage": usage,
               "bytes": ex.get("response_bytes", 0)}
        with self._lock:
            self.requests.append(row)

    def summary(self) -> dict:
        with self._lock:
            rows = list(self.requests)
        chat = [r for r in rows if r["path"].endswith("/chat/completions")]
        est = sum((r["prompt_chars"] + r["answer_chars"]) // CHARS_PER_TOKEN for r in chat)
        reported = all(r["usage"] for r in chat) and bool(chat)
        tokens = sum(a + b for a, b in (r["usage"] for r in chat)) if reported else est
        by_model: dict = {}
        for r in chat:
            by_model[r["model"]] = by_model.get(r["model"], 0) + 1
        return {"requests": len(chat), "tokens": tokens,
                "tokens_method": "usage" if reported else "estimate",
                "tokens_estimate": est, "requests_by_model": by_model,
                "http_errors": sum(1 for r in chat if int(r["status"]) >= 400)}
