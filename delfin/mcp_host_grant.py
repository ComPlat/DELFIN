"""Host-granted consent for DELFIN's own MCP servers.

An MCP server runs on behalf of whichever client starts it. Consent for an
action that changes state or spends compute therefore cannot be a tool
argument: an argument travels inside the caller's message, so the party the
consent restrains would be attesting it. The grant is read instead from the
environment of the server process, which the HOST -- the person or program
that launched the server -- sets and the client cannot reach.

This module is the one implementation of that rule, shared by
``delfin.ops_server`` and ``delfin.tools.mcp_server``:

* :func:`grant_value` / :func:`host_grants` read a grant from the
  environment at call time;
* :func:`refusal` builds the refusal payload a gated tool returns;
* :func:`audit` writes one record per gated call, refused or allowed, to the
  agent audit log (best-effort, like the log itself), with the caller
  identity the transport reported;
* :func:`listing_without` hides tools from ``tools/list`` while keeping them
  callable, so a call to an ungranted tool still reaches the gate and is
  refused and recorded instead of disappearing as "unknown tool".
"""

from __future__ import annotations

import json
import os
from typing import Any, Iterable, Optional

#: Values of a grant variable that mean "granted".
GRANTED_VALUES = frozenset({"1", "true", "yes", "on"})


def grant_value(env_name: str) -> str:
    """The normalised value of the host grant variable ``env_name``."""
    return (os.environ.get(env_name) or "").strip().lower()


def host_grants(env_name: str) -> bool:
    """Whether the host that started this process set ``env_name`` to a grant."""
    return grant_value(env_name) in GRANTED_VALUES


def refusal(action: str, error: str, message: str) -> str:
    """The JSON refusal a gated tool returns in place of acting."""
    payload = {"action": action, "ok": False, "error": error,
               "message": message}
    return json.dumps(payload, separators=(",", ":"), ensure_ascii=False)


def caller_identity(ctx: Any) -> dict:
    """The caller as the transport reported it.

    The name is the ``clientInfo`` of the MCP ``initialize`` request. It is
    what the client said about itself, not an authenticated identity, and
    the record says so.
    """
    from delfin.mcp_compat import client_name
    return {"client": client_name(ctx)[:200] or "(none)",
            "source": "client-supplied: MCP initialize clientInfo"}


def audit(server: str, tool: str, decision: str, *, ctx: Any,
          reason: str = "", target: Optional[dict] = None) -> None:
    """Record one gated call in the agent audit log.

    ``decision`` follows the audit log's vocabulary: ``auto`` for a call the
    host grant admitted, ``denied`` for a refusal. Best-effort: never
    raises, and a failed write is reported by the audit log itself as an
    ``audit_write_failed`` security event rather than blocking the call.
    """
    from delfin.agent import audit_log
    extra = {"server": server, "caller": caller_identity(ctx)}
    if target:
        extra["target"] = target
    audit_log.append(audit_log.make_record(
        tool=tool, decision=decision, reason=reason, extra=extra))


def listing_without(server_class: type, hidden: Iterable[str]) -> type:
    """``server_class`` with ``hidden`` tools left out of ``tools/list``.

    Both SDK lines answer ``tools/list`` through the instance's
    ``list_tools`` coroutine, so overriding it filters the listing on each
    while ``tools/call`` still dispatches to the registered function.
    """
    names = frozenset(hidden)

    class _Server(server_class):
        async def list_tools(self):
            listed = await super().list_tools()
            return [t for t in listed if t.name not in names]

    _Server.__name__ = server_class.__name__
    return _Server
