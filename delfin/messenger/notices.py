"""Attention events on the owner's phone (opt-in, off by default).

The agent side decides WHAT is due (``agent.attention.messenger`` and its
filter, delfin.agent.attention.messenger_outbox) and hands fixed short
texts (a line per kind, host, id -- never an event's own text) through the
bridge's ``notices`` command. This step decides WHERE
they go: the owner's first verified phone of the gateway's own pairing
store, through the gateway's one ``send``. No address comes from an event.

A notice is NOT authenticated: the inbox behind it is a file every process
of the account can write. So it says only that something waits, ends with
a fixed line that a reply approves nothing, and is checked once more here
before it is sent (``notice_ok``).

The look never wakes a stopped agent service (``wake: false``) and sends
nothing unless the owner's phone is still verified. An event is reported
back as sent only after its send returned the id of the sent item; one
whose send failed or returned nothing is offered
again at the next look and stays undelivered in the attention inbox until
then.
"""

from __future__ import annotations

import sys
import unicodedata

from delfin.agent.attention import MESSENGER_FOOTER, MESSENGER_ID_RE

from .people import OWNER

#: A notice is one short message; a longer one is refused, never cut.
MAX_CHARS = 400
#: The fixed line of the kind, host and id, the fixed last line.
MAX_LINES = 3


def notice_ok(ident, text) -> bool:
    """Whether the gateway sends this notice: the id has the shape of an
    attention id, and the text is short, ends with the fixed last line and
    holds nothing but visible characters and its own line breaks -- no
    control, bidi or zero-width character, no line or paragraph separator.
    The bridge builds notices that pass; this is the gateway's own look at
    what it is about to send."""
    if not isinstance(ident, str) or not MESSENGER_ID_RE.fullmatch(ident):
        return False
    if not isinstance(text, str) or not 0 < len(text) <= MAX_CHARS:
        return False
    lines = text.split('\n')
    if len(lines) > MAX_LINES or lines[-1] != MESSENGER_FOOTER or not all(lines):
        return False
    return not any(unicodedata.category(ch)[0] == 'C' or unicodedata.category(ch) in {'Zl', 'Zp'}
                   for line in lines for ch in line)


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
        if not isinstance(notice, dict) or not notice_ok(notice.get('id'), notice.get('text')):
            continue
        text = notice['text']
        if not rooms.paired() or not rooms._may_send(chat):
            break
        try:
            items = await rooms.send(chat, text)
        except Exception as exc:  # noqa: BLE001 - offered again at the next look
            failure = type(exc).__name__
            break
        if not items:
            # No item id came back: the gateway refused (unpaired, chat not
            # allowed) or the daemon confirmed nothing. Not sent, so not
            # reported as sent.
            failure = 'no item id'
            break
        sent.append(notice['id'])
    if failure != getattr(rooms, '_notice_failure', ''):
        rooms._notice_failure = failure
        if failure:
            print(f'[gateway] attention notice not sent: {failure}', file=sys.stderr, flush=True)
    if sent:
        await rooms.ask({'cmd': 'notices', 'sent': ','.join(sent), 'wake': False})
    return len(sent)
