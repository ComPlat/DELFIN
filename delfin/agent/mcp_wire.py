"""The MCP payload helpers extracted from ``mcp_client``.

Two pure functions that turn what a server SENT into text or a JSON-RPC
message: flattening an MCP content value, and pulling the matching
reply out of an SSE body. They are imported back into ``mcp_client``
under their old names (its HTTP path and prompt flattening call them
there, and ``tests/test_mcp_http.py`` reaches the SSE parser by name),
and live here because ``mcp_client`` sits at its size-budget ceiling in
``tests/fixtures/module_size_budget.txt`` — the rule that module is to
extract from, not to grow.
"""

from __future__ import annotations

import json
import re
from typing import Any


def _flatten_content(content: Any) -> str:
    """Flatten an MCP content value (str | {type:text,text} | list) to text."""
    if content is None:
        return ""
    if isinstance(content, str):
        return content
    if isinstance(content, dict):
        if content.get("type") == "text" or content.get("text") is not None:
            return str(content.get("text", ""))
        return json.dumps(content)[:1000]
    if isinstance(content, list):
        out: list[str] = []
        for c in content:
            if isinstance(c, dict):
                if c.get("type") == "text" or c.get("text") is not None:
                    out.append(str(c.get("text", "")))
                else:
                    out.append(json.dumps(c)[:1000])
            elif isinstance(c, str):
                out.append(c)
        return "\n".join(out)
    return str(content)


def _extract_jsonrpc_from_sse(raw: str, rid: Any) -> dict:
    """Pull the JSON-RPC message matching ``rid`` out of an SSE body.

    SSE frames are blank-line-separated; ``data:`` lines carry the payload
    (concatenated with newlines per spec). A line ends at CRLF, LF or CR
    (WHATWG "Interpreting an event stream"), so every ending is folded to LF
    before the frames are split. Returns the frame whose ``id`` matches, else
    the first JSON object seen, else an error dict.
    """
    best: dict | None = None
    raw = raw.replace("\r\n", "\n").replace("\r", "\n")
    for frame in re.split(r"\n\n+", raw):
        datas = [ln[len("data:"):].lstrip()
                 for ln in frame.splitlines() if ln.startswith("data:")]
        if not datas:
            continue
        try:
            msg = json.loads("\n".join(datas))
        except json.JSONDecodeError:
            continue
        if isinstance(msg, dict):
            if msg.get("id") == rid:
                return msg
            best = best or msg
    return best or {"error": {"message": "no JSON-RPC payload in SSE stream"}}
