"""Attention events on the owner's phone (opt-in, off by default).

The agent side decides WHAT is due (``agent.attention.messenger`` and its
filter, delfin.agent.attention.messenger_outbox) and hands fixed short
texts (a line per kind, host, id -- never an event's own text) through the
bridge's ``notices`` command. This step decides WHERE
they go: the owner's first verified phone of the gateway's own pairing
store, through the gateway's one ``send``. No address comes from an event.

The look never wakes a stopped agent service (``wake: false``) and sends
nothing unless the owner's phone is still verified. An event is reported
back as sent only after its send returned; one whose send failed is offered
again at the next look and stays undelivered in the attention inbox until
then.
"""

from __future__ import annotations

import sys

from .people import OWNER

#: A notice is one short message; anything longer is cut, never split.
MAX_CHARS = 400


async def attention_news(rooms) -> int:
    """One look: send what is due, report what went out. Output: how many
    were sent. With the setting off the bridge answers an empty list and
    nothing is sent. A failed send ends the look without raising (said
    once per kind of failure); what was sent before it is still reported."""
    if not rooms.paired() or rooms._person() != OWNER:
        return 0
    reply = await rooms.ask({'cmd': 'notices', 'wake': False})
    due = reply.get('notices') or []
    if reply.get('error') or not due:
        return 0
    phones = rooms._phones(OWNER)
    if not phones:
        return 0
    chat = '@' + phones[0]
    sent = []
    failure = ''
    for notice in due:
        text = str(notice.get('text') or '')[:MAX_CHARS]
        if not text or not notice.get('id'):
            continue
        if not rooms.paired() or not rooms._may_send(chat):
            break
        try:
            await rooms.send(chat, text)
        except Exception as exc:  # noqa: BLE001 - offered again at the next look
            failure = type(exc).__name__
            break
        sent.append(str(notice['id']))
    if failure != getattr(rooms, '_notice_failure', ''):
        rooms._notice_failure = failure
        if failure:
            print(f'[gateway] attention notice not sent: {failure}', file=sys.stderr, flush=True)
    if sent:
        await rooms.ask({'cmd': 'notices', 'sent': ','.join(sent), 'wake': False})
    return len(sent)
