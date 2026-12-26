"""A capped JSON transport for endpoints the guarded stack must not gate.

``delfin.agent.source_apis.fetch_json`` / :func:`~fetch_bytes` are the owner
for PUBLIC fixed-host API calls: they run the SSRF deny-list, the re-checked
redirects and the per-host rate limits of ``web_tools``' guarded stack. That
deny-list is right for a public API and wrong for an endpoint the person
configures: a package registry mirror on a cluster host, or a local
Ollama-style server, is exactly the address the deny-list refuses
(``localhost``, ``10.``, ``*.internal``, ``*.local``). Those calls therefore
could not share the guarded owner — and each one had its own hand-rolled
``urlopen`` with an UNBOUNDED read (measured 2026-12-24: the MCP preflight's
registry reads had no size limit at all; ``delfin/agent/mcp_preflight.py``
``_send``).

This module is the other half of the split: ONE transport decision — a
bounded read, JSON parsed in one place, HTTP status turned into a typed
error — WITHOUT the deny-list, for provider and locally configured
endpoints. Redirects are followed the way any plain HTTP client follows
them: the host is the person's own configuration, and the person who points
DELFIN at a private registry means it. A call site that talks to a PUBLIC
fixed host belongs at the guarded owner instead, and the structural test
``tests/test_a_json_over_http_transport_lives_in_one_place.py`` fails when a
raw-urlopen JSON copy appears outside the two owners and the KEEP sites.

Fail closed: a reply larger than :data:`MAX_BODY_BYTES` is refused with
:class:`TooBig`, never truncated; a non-200 status is :class:`StatusError`;
a body that is not JSON is :class:`BadReply`. There is no empty-answer
return, so a caller cannot read a failed query as a clean one. Every call
takes an explicit ``timeout_s`` — each user passes the named,
purpose-specific timeout it already had (registry queries wait 5 s, an RPC
waits its own budget); a silent shared default here would hide it.
"""
from __future__ import annotations

import json
import urllib.error
import urllib.request
from typing import Any, Optional

#: Refuse a reply larger than this, and never buffer more. The legitimate
#: worst case measured 2026-12-25 is an npm registry full-package document:
#: ``typescript`` 16.1 MB, ``@types/node`` 11.2 MB — the preflight's
#: release-age lookup asks the registry for the whole document, so a page
#: cap (the guarded web stack's 1 MB) would refuse a legitimate query.
#: 64 MB bounds the buffer at ~4x the largest legitimate answer while
#: closing the unbounded read: more than this means something is wrong,
#: and nothing is read further or parsed.
MAX_BODY_BYTES = 64 * 1024 * 1024


class HttpJsonError(Exception):
    """Base of every failure this transport reports."""


class StatusError(HttpJsonError):
    """The endpoint answered with a non-200 status (``code`` is the status)."""

    def __init__(self, code: int, url: str):
        super().__init__(f"HTTP {code}")
        self.code = code
        self.url = url


class TooBig(HttpJsonError):
    """The reply exceeded :data:`MAX_BODY_BYTES`; it was not read further."""


class BadReply(HttpJsonError):
    """The body arrived but is not JSON text (a challenge page, say)."""


def request_bytes(url: str, *, method: str, timeout_s: float,
                  body: Optional[bytes] = None,
                  headers: "dict | None" = None) -> bytes:
    """Ask ``url`` and return the reply body, capped at MAX_BODY_BYTES.

    Plain HTTP semantics: a non-200 raises :class:`StatusError`, a
    transport failure raises what ``urlopen`` raised (``URLError``,
    ``TimeoutError``, ...), an oversized body raises :class:`TooBig`
    without being buffered. ``timeout_s`` is required: the caller's
    purpose-specific timeout stays visible at the call site.
    """
    req = urllib.request.Request(url, data=body, method=method,
                                 headers=dict(headers or {}))
    try:
        with urllib.request.urlopen(req, timeout=float(timeout_s)) as resp:
            status = int(getattr(resp, "status", 0)
                         or getattr(resp, "code", 0) or 0)
            if status and status != 200:
                raise StatusError(status, url)
            raw = resp.read(MAX_BODY_BYTES + 1)
    except urllib.error.HTTPError as exc:
        raise StatusError(exc.code, url) from exc
    if len(raw) > MAX_BODY_BYTES:
        raise TooBig(f"reply from {url} exceeded {MAX_BODY_BYTES} bytes")
    return raw


def request_json(url: str, *, method: str, timeout_s: float,
                 body: "dict | None" = None,
                 headers: "dict | None" = None) -> Any:
    """Ask ``url`` and return the parsed JSON reply (any JSON shape).

    A ``body`` dict is sent as ``application/json``; a reply that is not
    JSON text raises :class:`BadReply`, never an empty stand-in.
    """
    hdrs = dict(headers or {})
    data = None
    if body is not None:
        data = json.dumps(body).encode("utf-8")
        hdrs.setdefault("Content-Type", "application/json")
    raw = request_bytes(url, method=method, body=data, headers=hdrs,
                        timeout_s=timeout_s)
    try:
        return json.loads(raw.decode("utf-8", errors="replace"))
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise BadReply(f"{url} answered with a non-JSON body") from exc
