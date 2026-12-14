"""Attention events on the owner's phone (opt-in, off by default).

The agent side decides WHAT is due (``agent.attention.messenger`` and its
filter, delfin.agent.attention.messenger_outbox) and hands fixed short
texts (a line per kind, host, id -- never an event's own text) through the
bridge's ``notices`` command. This step decides WHERE they go: every
verified phone of the owner in the gateway's own pairing store, each
through the gateway's one ``send`` and its checks. No address comes from an
event.

A notice is NOT authenticated: the inbox behind it is a file every process
of the account can write. So it says only that something waits, ends with
a fixed line that no notice asks for an approval, and is checked once more here
before it is sent (``notice_ok``). For the same reason the number of
notices is capped (``CAPS``): past the cap the phone gets one line saying
how many more wait, and the rest stay in the inbox.

The look never wakes a stopped agent service (``wake: false``) and sends
nothing unless the owner's phone is still verified. An event is reported
back as sent only after a send returned the id of the sent item; one whose
send failed or returned nothing is offered again at the next look and stays
undelivered in the attention inbox until then.
"""

from __future__ import annotations

import sys
import time
import unicodedata
from collections import deque

from delfin.agent.attention import MESSENGER_FOOTER, MESSENGER_ID_RE

from .people import OWNER

#: A notice is one short message; a longer one is refused, never cut.
MAX_CHARS = 400
#: The fixed line of the kind, host and id, the fixed last line.
MAX_LINES = 3
#: At most this many notices per time span (seconds), all phones together
#: counted once per notice. Kept in the gateway's memory: a restart starts
#: the count again.
CAPS = ((10, 600.0), (30, 86400.0))


def _clock() -> float:
    return time.monotonic()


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


def _left(rooms, now: float) -> int:
    """How many notices the caps still allow now."""
    times = rooms.__dict__.setdefault('_notice_times', deque())
    longest = max(span for _, span in CAPS)
    while times and now - times[0] > longest:
        times.popleft()
    return max(0, min(count - sum(1 for at in times if now - at <= span) for count, span in CAPS))


async def _to_phones(rooms, text: str) -> tuple[bool, str]:
    """``text`` to every verified phone of the owner, each with the
    gateway's own checks. Output: whether at least one phone got it (a
    sent item's id came back), and the last failure ('' for none)."""
    got, failure = False, ''
    for cid in rooms._phones(OWNER):
        chat = '@' + cid
        if not rooms.paired() or not rooms._may_send(chat):
            continue
        try:
            items = await rooms.send(chat, text)
        except Exception as exc:  # noqa: BLE001 - the other phones still get it
            failure = type(exc).__name__
            continue
        if items:
            got = True
        else:
            # No item id came back: the gateway refused or the daemon
            # confirmed nothing. Not sent, so not reported as sent.
            failure = 'no item id'
    return got, failure


async def attention_news(rooms) -> int:
    """One look: send what is due, report what went out. Output: how many
    notices were sent. With the setting off the bridge answers an empty
    list and nothing is sent. A failed send ends the look without raising
    (said once per kind of failure); what was sent before it is still
    reported."""
    if not rooms.paired() or rooms._person() != OWNER:
        return 0
    reply = await rooms.ask({'cmd': 'notices', 'wake': False})
    due = [n for n in reply.get('notices') or []
           if isinstance(n, dict) and notice_ok(n.get('id'), n.get('text'))]
    if reply.get('error') or not due:
        return 0
    waiting = reply.get('waiting')
    waiting = waiting if isinstance(waiting, int) and not isinstance(waiting, bool) else len(due)
    now = _clock()
    left = _left(rooms, now)
    if left:
        rooms._notice_capped = False
    sent, failure = [], ''
    for notice in due:
        if not left:
            break
        got, failure = await _to_phones(rooms, notice['text'])
        if not got:
            failure = failure or 'no phone'
            break
        failure = ''
        sent.append(notice['id'])
        rooms._notice_times.append(now)
        left -= 1
    more = max(waiting, len(due)) - len(sent)
    if not left and more > 0 and not failure and not getattr(rooms, '_notice_capped', False):
        # The cap is reached: one line, once, until notices go out again.
        rooms._notice_capped = True
        await _to_phones(rooms, f'DELFIN: {int(more)} more notices waiting\n{MESSENGER_FOOTER}')
    if failure != getattr(rooms, '_notice_failure', ''):
        rooms._notice_failure = failure
        if failure:
            print(f'[gateway] attention notice not sent: {failure}', file=sys.stderr, flush=True)
    if sent:
        await rooms.ask({'cmd': 'notices', 'sent': ','.join(sent), 'wake': False})
    return len(sent)
