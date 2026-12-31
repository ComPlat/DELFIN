"""The structure editor's status text: one headline, the rest folded away.

The editor reports into a single overlay on the bottom edge of the viewer, and
its results are written as several full sentences each -- the verdict, how it
was reached, what it does not mean, what to press next.  Measured on the real
editor: a climb from a dragged HCN reported six lines and 937 characters, a
two-ended saddle search on a Diels-Alder pair seven lines and 1282 characters.

So every message is drawn as one headline and a details section that is
closed until it is opened.  The headline carries the verdict and the numbers
it rests on, with their units, and the method and temperature where the text
names them; anything that makes the result uncertain (soft mode, not
converged, another reaction, an estimate) is said in it in a word or two.  The
details hold every original line unchanged, so nothing the editor computed is
lost by folding: the headline is a summary of the lines, never a replacement
for them.

The headline is read off the lines with the patterns below, which follow the
wording of the modules that write them (saddle.verdict, climb, saddle_joins,
editor_saddle_press, gfn_optimize.slope_note and the editor's path walk).  A
message no pattern knows falls back to its first sentence -- or to the clause
before its first colon when that sentence is long -- which is always a prefix
of what the producer wrote, so a wording change elsewhere can make a headline
less compact, never wrong.
"""

from __future__ import annotations

import html
import re
from typing import Iterable, List, Optional, Sequence, Tuple

#: The longest a headline may be: one line on the overlay.  The fallback cuts
#: to a clause, and failing that to a word, so nothing is drawn past it.
HEADLINE_TARGET = 90

#: Methods as the editor names them in its sentences, longest first.
_METHODS = ('GFN2-xTB', 'GFN1-xTB', 'GFN-FF', 'g-xTB', 'PM6-D3H4', 'PM6',
            'PM7', 'MMFF94', 'UFF')
_METHOD = re.compile('|'.join(re.escape(m) for m in _METHODS))
_NUM = r'[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?'

_SLOPE = re.compile(r'It is not standing still: the gradient is (' + _NUM +
                    r') Hartree per Bohr per coordinate, against the (' + _NUM + ')')
_UNCONVERGED = re.compile(r'did not converge: .*?the gradient there is still (' + _NUM +
                          r') Hartree per Bohr against the (' + _NUM + ')')
_CLIMBED = re.compile(r'The climb reached (a transition state|the reaction you pointed at) '
                      r'in (\d+) steps \((' + _NUM + r') s\): one mode goes the wrong way, '
                      r'at (' + _NUM + r') cm-1(?:, and it is the (.+?) stretch)?')
_TS = re.compile(r'is a transition state: one mode goes the wrong way(?:, at (' + _NUM +
                 r') cm-1)?')
_SHALLOW = re.compile(r'has one mode going the wrong way, at (' + _NUM + r') cm-1, and no '
                      r'others -- but that is shallower than the (' + _NUM + r') cm-1')
_HIGHER = re.compile(r'is (a [a-z-]+ saddle|a saddle of order \d+|[^,.:]{1,40}?), not a '
                     r'transition state: (\d+) modes go the wrong way(?: \(([^)]*) cm-1\))?')
_MINIMUM = re.compile(r'is a minimum, not a transition state')
_OFF_TARGET = re.compile(r'It stopped on a point with one mode going the wrong way, but not '
                         r'on the reaction you pointed at')
_JOINS = re.compile(r'joins (\S+) and (\S+): from the first to the second it breaks (.+?) '
                    r'and makes (.+?)\.')
_PATH = re.compile(r'(' + _METHOD.pattern + r') walked (?:(\d+) points|a path) in (' + _NUM +
                   r') s · (' + _NUM + r') kcal/mol forward, (' + _NUM + r') back'
                   r'(?:, (' + _NUM + r') for the reaction)?')
_ORCA_DONE = re.compile(r'ORCA reached a stationary point on (' + _METHOD.pattern +
                        r') in (' + _NUM + r') s')
_ORCA_SHORT = re.compile(r'ORCA walked to a transition state on (' + _METHOD.pattern +
                         r') in (' + _NUM + r') s but did not reach its gradient thresholds')
_FOLLOWED = re.compile(r'Followed the mode at (' + _NUM + r') cm-1 down both ways in (' +
                       _NUM + r') s')
_BELOW = re.compile(r'relaxed to a structure (' + _NUM + r') kcal/mol below the saddle')
_THERMO = re.compile(r'(?:^|\n)G (' + _NUM + r') · .*? kcal/mol at (' + _NUM + r') K')
_ASKED = re.compile(r'(?:^|\n)(' + _METHOD.pattern + r'), (' + _NUM + r') s, (\d+) atoms, '
                    r'structure untouched')


def _qualifiers(text: str) -> List[str]:
    """The words that make a saddle less than it looks, in the order of weight."""
    said = []
    if 'It is a conformational saddle' in text:
        said.append('conformational')
    if ('saddle of another step' in text or 'saddle of another reaction' in text
            or 'Neither side is the structure you started from' in text):
        said.append('other reaction')
    if 'It is a soft one' in text:
        said.append('soft')
    return said


def _joined(text: str) -> str:
    found = _JOINS.search(text)
    return f'breaks {found.group(3)}, makes {found.group(4)}' if found else ''


def _saddle(text: str) -> Optional[str]:
    """The verdict on the structure a search or a climb ended on, or None."""
    unconverged = _UNCONVERGED.search(text)
    if unconverged:
        return (f'Climb not converged: gradient {unconverged.group(1)} Eh/bohr '
                f'(threshold {unconverged.group(2)})')
    words = _qualifiers(text)
    if _ORCA_SHORT.search(text):
        words.append('ORCA not converged')
    climbed = _CLIMBED.search(text)
    joins = _joined(text)
    if climbed:
        cm = climbed.group(4)
        if climbed.group(1).startswith('the reaction'):
            head = f'Transition state, {cm} cm-1, the {climbed.group(5)} stretch'
        else:
            head = f'Transition state, {cm} cm-1'
            if not joins:
                words.append('target not checked')
        if joins:
            head += f': {joins}'
        timed = words + [f'{climbed.group(2)} steps, {climbed.group(3)} s']
        full = head + f' ({"; ".join(timed)})'
        # The steps and seconds are the first thing to go: they are in the
        # details, and the verdict and its qualifiers are what must be seen.
        if len(full) <= HEADLINE_TARGET or not words:
            return full if len(full) <= HEADLINE_TARGET else head
        return head + f' ({"; ".join(words)})'
    if _OFF_TARGET.search(text):
        head = 'First-order saddle, not the targeted reaction'
        return head + (f': {joins}' if joins else '')
    ts = _TS.search(text)
    if ts:
        head = 'Transition state' + (f', {ts.group(1)} cm-1' if ts.group(1) else '')
        if joins:
            head += f': {joins}'
        return head + (f' ({", ".join(words)})' if words else '')
    shallow = _SHALLOW.search(text)
    if shallow:
        return (f'Not a transition state: one mode at {shallow.group(1)} cm-1, '
                f'shallower than {shallow.group(2)} cm-1')
    higher = _HIGHER.search(text)
    if higher:
        modes = f' ({higher.group(3)} cm-1)' if higher.group(3) else ''
        what = higher.group(1)
        what = what[2:] if what.startswith('a ') else what
        return (f'{what[:1].upper()}{what[1:]}, not a TS: {higher.group(2)} '
                f'imaginary modes{modes}')
    if _MINIMUM.search(text):
        return 'Minimum: no imaginary modes'
    return None


def _headline_known(text: str) -> Optional[str]:
    """A headline read off a message whose shape is known, or None."""
    asked = _ASKED.search(text)
    method = f' · {asked.group(1)}' if asked else ''
    slope = _SLOPE.search(text)
    if slope:
        return (f'Not stationary: gradient {slope.group(1)} Eh/bohr '
                f'(threshold {slope.group(2)}), not classified{method}')
    followed = _FOLLOWED.search(text)
    if followed:
        below = [m.group(1) for m in _BELOW.finditer(text)]
        ends = (f'ends {" and ".join(below)} kcal/mol below it'
                if below else 'ends found')
        bonds = ('; different bonds' if 'do not have the same bonds' in text
                 else '; same bonds' if 'have the same bonds' in text else '')
        return f'Mode {followed.group(1)} cm-1 followed down: {ends}{bonds}'
    verdict = _saddle(text)
    path = _PATH.search(text)
    if path:
        # The method is the one in the method box, and is in the details.
        head = f'Path {path.group(4)} fwd / {path.group(5)} back kcal/mol'
        if path.group(6):
            head += f', reaction {path.group(6)}'
        if verdict:
            # Shorter here: the path has already said what it is about.
            if 'not a TS' in verdict:
                verdict = 'estimate is a ' + verdict.split(',')[0].lower()
            elif verdict.startswith('Climb not converged'):
                verdict = 'climb not converged'
            if verdict.startswith('Transition state,'):
                verdict = verdict.replace('Transition state,', 'TS', 1)
            else:
                verdict = verdict[:1].lower() + verdict[1:]
            head += f'; {verdict}'
        return head
    if not verdict:
        return None
    orca = _ORCA_DONE.search(text) or _ORCA_SHORT.search(text)
    if orca:
        return verdict + f' · ORCA on {orca.group(1)}'
    thermo = _THERMO.search(text)
    if thermo and verdict.startswith('Minimum'):
        verdict += f'; G {thermo.group(1)} kcal/mol at {thermo.group(2)} K'
    return verdict + method


def _first_sentence(line: str) -> Tuple[str, str]:
    """The first sentence of *line*, and what is left of it."""
    found = re.search(r'(?<=[.!?])\s+(?=[A-Z"(])', line)
    if not found:
        return line, ''
    return line[:found.start()], line[found.end():]


def _cut(line: str) -> str:
    """*line* cut at a word to fit the headline, marked as cut."""
    room = line[:HEADLINE_TARGET]
    space = room.rfind(' ')
    return room[:space if space >= 15 else HEADLINE_TARGET - 1].rstrip(' ,;:') + '…'


def _fallback(lines: Sequence[str]) -> Tuple[str, List[str]]:
    """A prefix of what was written: the first sentence, its first clause, or its words."""
    first, rest = _first_sentence(lines[0])
    if len(first) > HEADLINE_TARGET:
        for mark in (': ', ' -- ', '; '):
            cut = first.find(mark)
            if 15 <= cut <= HEADLINE_TARGET:
                rest = (first[cut + len(mark):] + (' ' + rest if rest else '')).strip()
                first = first[:cut]
                break
        else:
            # No clause to stop at: the headline is the words that fit, and
            # the details keep the line whole.
            return _cut(first), list(lines)
    return first, ([rest] if rest else []) + list(lines[1:])


def compose(lines: Iterable[object]) -> Tuple[str, List[str]]:
    """(headline, details) for the status lines as the editor wrote them.

    *details* is empty when the headline is the whole message; when the
    headline was read off the lines, *details* is every line unchanged.
    """
    said = [str(one) for one in lines if one not in (None, '')]
    if not said:
        return '', []
    known = _headline_known('\n'.join(said))
    if known:
        return (known if len(known) <= HEADLINE_TARGET else _cut(known)), said
    if len(said) == 1 and len(said[0]) <= HEADLINE_TARGET:
        return said[0], []
    return _fallback(said)


_BOX = ("font-family: monospace; white-space: pre-wrap; font-size: 13px; "
        "line-height: 1.35;")
#: The overlay does not take the mouse (the structure under it is dragged), so
#: the details take it back for themselves -- and scroll inside a height of
#: their own, so an opened section cannot cover the picture.
_MORE = "pointer-events: auto; margin-top: 2px;"
_SUMMARY = "cursor: pointer; color: #555; font-size: 12px;"
_BODY = ("max-height: 9.5em; overflow-y: auto; margin-top: 2px; "
         "padding-left: 10px; border-left: 2px solid #ccc;")


_LIST = ("font-size:12px; line-height:1.4; color:#5a6570; background:#f6f7f9; "
         "border:1px solid #e0e4e8; border-radius:4px; padding:4px 10px;")


def folded_list(head: str, items: Sequence[object]) -> str:
    """A one-line panel, *head*, with *items* as a list folded behind it.

    For notes under the viewer that are read when wanted: closed, so the
    picture keeps its height.  Both are escaped -- notes carry element symbols
    and free text.
    """
    rows = ''.join(f'<li style="margin:0 0 2px 0;">{html.escape(str(one))}</li>'
                   for one in items)
    return (f"<details style='{_LIST}'>"
            f"<summary style='cursor:pointer; color:#455a64;'>{html.escape(head)}"
            f"</summary><ul style='margin:4px 0 0 16px; padding:0;'>{rows}</ul>"
            "</details>")


def render(lines: Sequence[object], spinner_html: str = '', fault: str = '') -> str:
    """The overlay's HTML: the headline (and any fault), the details folded.

    Empty when there is nothing to say and nothing running.
    """
    headline, details = compose(lines)
    if not headline and not fault and not spinner_html:
        return ''
    # A fault goes on the end of the headline, not under it: it is about
    # whatever the row is saying, and it must be seen without opening anything.
    body = spinner_html + html.escape(' '.join(p for p in (headline, fault) if p))
    if details:
        inner = '<br>'.join(html.escape(one) for one in details)
        body += (f"<details class='delfin-status-more' style='{_MORE}'>"
                 f"<summary style='{_SUMMARY}'>Details</summary>"
                 f"<div style='{_BODY}'>{inner}</div></details>")
    return f"<div class='delfin-status-text' style='{_BOX}'>{body}</div>"
