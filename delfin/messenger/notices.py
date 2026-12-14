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
a fixed line that no notice asks for an approval, and is checked once more
here before it is sent (``notice_ok``): its first line must be one of the
fixed sentences, its last line the fixed one.

For the same reason the number of notices is capped. Security alerts have
a budget of their own (``ALERT_CAPS``) that no other kind can use up, and
go first; everything else shares ``CAPS``. Past a cap the phone gets one
line saying how many more wait, and the rest stay in the inbox. When each
notice went out is kept in the gateway's pairing store, so a restart does
not start the count again -- and in this process's memory as well, so a
store that cannot be written does not open the cap: both are counted.

The look never wakes a stopped agent service (``wake: false``) and sends
nothing unless the owner's phone is still verified. An event is reported
back as sent only after a send returned the id of the sent item; one whose
send failed or returned nothing is offered again at the next look and stays
undelivered in the attention inbox until then.
"""

from __future__ import annotations

import re
import sys
import time
import unicodedata
from collections import Counter

from delfin.agent.attention import (MESSENGER_FOOTER, MESSENGER_ID_RE, MESSENGER_TEMPLATES,
                                    messenger_is_alert, messenger_var)

from . import store
from .people import OWNER

#: A notice is one short message; a longer one is refused, never cut.
MAX_CHARS = 400
#: At most this many notices per time span (seconds), all phones together
#: counted once per notice: every kind but a security alert ...
CAPS = ((10, 600.0), (30, 86400.0))
#: ... and security alerts, which only they can spend.
ALERT_CAPS = ((5, 600.0), (20, 86400.0))
_BUDGETS = {'alert': ALERT_CAPS, 'other': CAPS}

#: The one line the gateway writes itself, when a cap is reached.
_MORE_RE = re.compile(r'DELFIN: [1-9][0-9]{0,5} more notices waiting')


def _clock() -> float:
    """Wall-clock seconds: the send times outlive the process."""
    return time.time()


def _visible(lines) -> bool:
    """No control, bidi or zero-width character, no line or paragraph
    separator, no empty line."""
    return all(lines) and not any(
        unicodedata.category(ch)[0] == 'C' or unicodedata.category(ch) in {'Zl', 'Zp'}
        for line in lines for ch in line)


def notice_ok(ident, text) -> bool:
    """Whether the gateway sends this notice. Three lines exactly: one of
    the fixed sentences (``MESSENGER_TEMPLATES``); the id -- an attention
    id -- alone or after a machine name of the admitted shape; the fixed
    last line. Nothing but visible characters. The bridge builds notices
    that pass; this is the gateway's own look at what it is about to
    send."""
    if not isinstance(ident, str) or not MESSENGER_ID_RE.fullmatch(ident):
        return False
    if not isinstance(text, str) or not 0 < len(text) <= MAX_CHARS:
        return False
    lines = text.split('\n')
    if len(lines) != 3 or lines[-1] != MESSENGER_FOOTER or not _visible(lines):
        return False
    if lines[0] not in MESSENGER_TEMPLATES.values():
        return False
    where = lines[1]
    if where == ident:
        return True
    tail = ' · ' + ident
    return where.endswith(tail) and bool(messenger_var(where[:-len(tail)]))


def more_ok(text) -> bool:
    """Whether ``text`` is the gateway's own "N more notices waiting" line
    followed by the fixed last line, and nothing else."""
    if not isinstance(text, str):
        return False
    lines = text.split('\n')
    return len(lines) == 2 and bool(_MORE_RE.fullmatch(lines[0])) and lines[1] == MESSENGER_FOOTER


def _clean(values, now: float, longest: float) -> list:
    """The usable send times out of ``values``: finite numbers, not ahead
    of this clock and not older than ``longest``; the last
    ``store.NOTICE_TIMES_KEPT`` of them. Each entry is judged on its own:
    one that is no number, too large to be one, or dated ahead (a clock
    set back, a written store) is dropped -- it neither breaks the look
    nor holds a budget shut."""
    out = []
    for at in values if isinstance(values, list) else []:
        if isinstance(at, bool) or not isinstance(at, (int, float)):
            continue
        try:
            number = float(at)
        except (OverflowError, ValueError):
            continue
        if number != number or number > now or now - number > longest:
            continue
        out.append(number)
    return sorted(out)[-store.NOTICE_TIMES_KEPT:]


def _memory(rooms) -> dict:
    return rooms.__dict__.setdefault('_notice_mem', {'alert': [], 'other': [], 'capped': False})


def _times(rooms, now: float) -> dict:
    """When notices went out, per budget: what the pairing store holds
    together with what this process remembers (``_clean``; a send that
    both hold is counted once)."""
    try:
        kept = store.notice_times()
    except Exception:  # noqa: BLE001 - the memory still counts
        kept = {}
    memory = _memory(rooms)
    out = {}
    for name, caps in _BUDGETS.items():
        longest = max(span for _, span in caps)
        # Several notices of one look carry the same time: each counts, so
        # the union keeps a time as often as the side that has it most.
        both = Counter(_clean(kept.get(name), now, longest)) | Counter(_clean(memory[name], now, longest))
        out[name] = sorted(both.elements())[-store.NOTICE_TIMES_KEPT:]
        memory[name] = list(out[name])
    out['capped'] = kept.get('capped') is True or memory['capped'] is True
    return out


def _keep(rooms, times: dict, capped: bool) -> None:
    """Remember the send times: in memory always, in the store when it can
    be written. A store that cannot is said once per kind of failure and
    never raises -- the memory keeps the cap shut meanwhile."""
    memory = _memory(rooms)
    memory.update(alert=list(times['alert']), other=list(times['other']), capped=capped)
    problem = ''
    try:
        store.set_notice_times({'alert': times['alert'], 'other': times['other'], 'capped': capped})
    except Exception as exc:  # noqa: BLE001
        problem = type(exc).__name__
    if problem != getattr(rooms, '_notice_store_failure', ''):
        rooms._notice_store_failure = problem
        if problem:
            print(f'[gateway] attention notice times not stored ({problem}): counted in memory',
                  file=sys.stderr, flush=True)


def _left(times: list, caps, now: float) -> int:
    """How many notices this budget still allows now."""
    return max(0, min(count - sum(1 for at in times if now - at <= span) for count, span in caps))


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
    list and nothing is sent. Security alerts go first and spend their own
    budget; a notice whose budget is spent waits. A failed send ends the
    look without raising (said once per kind of failure); what was sent
    before it is still reported."""
    if not rooms.paired() or rooms._person() != OWNER:
        return 0
    reply = await rooms.ask({'cmd': 'notices', 'wake': False})
    due = [n for n in reply.get('notices') or []
           if isinstance(n, dict) and notice_ok(n.get('id'), n.get('text'))]
    if reply.get('error') or not due:
        return 0
    # Alerts first, whatever order the bridge gave (the sort is stable).
    due.sort(key=lambda n: not messenger_is_alert(n['text']))
    waiting = reply.get('waiting')
    waiting = waiting if isinstance(waiting, int) and not isinstance(waiting, bool) else len(due)
    now = _clock()
    times = _times(rooms, now)
    left = {name: _left(times[name], caps, now) for name, caps in _BUDGETS.items()}
    capped = times['capped']
    sent, failure, held = [], '', 0
    try:
        for notice in due:
            budget = 'alert' if messenger_is_alert(notice['text']) else 'other'
            if not left[budget]:
                held += 1
                continue
            got, failure = await _to_phones(rooms, notice['text'])
            if not got:
                failure = failure or 'no phone'
                break
            failure = ''
            sent.append(notice['id'])
            times[budget].append(now)
            left[budget] -= 1
        if held and not failure and not capped:
            # A cap is reached: one line, once, until nothing is held back.
            more = f'DELFIN: {min(max(waiting, len(due)) - len(sent), 999999)} more notices waiting'
            text = more + '\n' + MESSENGER_FOOTER
            if more_ok(text):
                capped = (await _to_phones(rooms, text))[0]
        elif not held and not failure:
            capped = False
    finally:
        if failure != getattr(rooms, '_notice_failure', ''):
            rooms._notice_failure = failure
            if failure:
                print(f'[gateway] attention notice not sent: {failure}', file=sys.stderr, flush=True)
        if sent or capped != times['capped']:
            _keep(rooms, times, capped)
        if sent:
            await rooms.ask({'cmd': 'notices', 'sent': ','.join(sent), 'wake': False})
    return len(sent)
