"""The bridge's ``notices`` command: attention events due for the phone.

    {"cmd": "notices", "sent"?}  -> the attention events due for the
                                    owner's phone (opt-in setting
                                    agent.attention.messenger; empty when
                                    off) and how many wait; ``sent``: the
                                    ids the gateway delivered, comma-joined

Owner only (``bridge.OWNER_ONLY``). The bridge keeps the dispatch
(``handler``) and the command's parameters (``SPEC``); everything the
command does is here.

The command reads the inbox file only: no service is asked or started. It
names no recipient: the gateway sends to the owner's phones of its own
pairing store. What it hands out are the fixed short texts of
:func:`delfin.agent.attention.messenger_outbox`.
"""

from __future__ import annotations

import asyncio
import logging
import time

#: What the command takes (``bridge.COMMANDS["notices"]``).
SPEC = {"sent": "string?"}

#: Notices handed to the gateway per look: this many security alerts and
#: this many of the other kinds (``waiting`` counts all that are due).
NOTICES_PER_LOOK = 5

#: Attention ids remembered as handed out; the oldest go first.
NOTICES_OUT_MAX = 256


def handler(bridge, cmd: str):
    """The command's handler bound to ``bridge``; None for another command."""
    if cmd != "notices":
        return None

    async def run(params: dict) -> dict:
        return await cmd_notices(bridge, params)

    return run


def _handed_out(bridge) -> dict:
    """The attention ids this bridge handed to the gateway as notices
    (id -> when): only these can be reported back as sent."""
    return bridge.__dict__.setdefault("_notices_out", {})


async def cmd_notices(bridge, params: dict) -> dict:
    """The attention events due for the owner's phone; first the ids in
    ``sent`` are recorded as delivered."""
    from delfin.agent import attention
    out = _handed_out(bridge)
    # Only an id this bridge handed out as a notice can come back as
    # sent (and only once): the gateway cannot mark an event it was
    # never given, so it cannot keep one from the phone that way.
    sent = [s for s in str(params.get("sent") or "").split(",")
            if out.pop(s, None) is not None]
    # The inbox is a file: read and written off the bridge's event
    # loop, so a slow disk never holds the phone's other commands.
    recorded = (await asyncio.to_thread(attention.messenger_delivered, sent)
                if sent else 0)
    due = await asyncio.to_thread(attention.messenger_outbox, limit=None)
    red = bridge._redactor()
    # Redacted whole, never cut: a notice is short by construction. A
    # notice is fixed words, so the redactor must leave it as it is;
    # one it changed -- it withholds every text when the held
    # credentials cannot be looked up -- is not handed out. Said once
    # per failure, and attention.transport_status reports the same.
    notices, withheld = [], 0
    for n in attention.messenger_batch(due, NOTICES_PER_LOOK):
        if red.text(n["text"]) == n["text"] and red.text(n["id"]) == n["id"]:
            notices.append({"id": n["id"], "text": n["text"]})
        else:
            withheld += 1
    if withheld and not bridge.__dict__.get("_notices_withheld_said"):
        logging.getLogger(__name__).warning(
            "attention notices withheld: redaction failed or changed a "
            "fixed text (%d this look); nothing goes to the phone until "
            "it recovers", withheld)
    bridge._notices_withheld_said = bool(withheld)
    now = time.monotonic()
    for notice in notices:
        out[notice["id"]] = now
    while len(out) > NOTICES_OUT_MAX:
        out.pop(min(out, key=out.get))
    return {"ok": True, "notices": notices, "recorded": recorded,
            "waiting": len(due), "withheld": withheld}
