"""What the phone is shown: compact, clean texts in SimpleX markdown.

Input: the bridge's items (questions, approvals) and the gateway's state.
Output: the message text, in the person's language (lang.t), with SimpleX
markdown (``*bold*``, ``_italic_``, `` `code` ``; see docs/design/
messenger-simplex.md for the official syntax). No raw ids, hashes or
internal tags are rendered.
"""
from __future__ import annotations

import re

from delfin.agent.approval_answers import answer_hint, answer_range

from .lang import english, t


def hint(n: int, multi: bool) -> str:
    """The answer line of a question of ``n`` options, in the phone's language."""
    if english():
        return answer_hint(n, multi)
    numbers = answer_range(n, joiner=t('or'))
    if multi:
        return t('Reply one or more of {range}, separated by commas (e.g. 1,3), or type your own answer.').format(range=numbers)
    return t('Reply {range}, or type your own answer.').format(range=numbers)


def question_card(item: dict) -> str:
    """A question: the question in bold, the options numbered, one hint."""
    choices = [str(c) for c in item.get('choices') or []]
    question = str(item.get('question') or item.get('text') or '').strip()
    if choices and not item.get('question'):
        # The bridge's preview carries the options after the question.
        lines = question.splitlines()
        while lines and lines[-1].split(':')[0].strip() in choices:
            lines.pop()
        question = '\n'.join(lines).strip()
    out = [f'❓ *{question}*' if question else '❓']
    out += [f'{i}. {c}' for i, c in enumerate(choices, 1)]
    if choices and item.get('_tap') and not item.get('multiSelect'):
        # Each option is tappable (SimpleX 6.4.3+); the token binds the
        # whole card to this chat, as with an approval's taps.
        out.append(question_tap_line(len(choices), str(item['_tap'])))
    else:
        out.append(hint(len(choices), bool(item.get('multiSelect'))) if choices
                   else t('Please reply with your answer.'))
    return '\n'.join(out)


def question_tap_line(n: int, token: str) -> str:
    """The answer line of a single-choice question: option 1..n tappable
    (/'1 TOKEN', /'2 TOKEN', ...), one token for the whole card."""
    taps = ', '.join(f"/'{i} {token}'" for i in range(1, n + 1))
    return t('Tap {taps}, or type your answer.').format(taps=taps)


#: The tool of an approval, in words (the card's first line).
_WHAT = {
    'bash': 'run a command', 'write_file': 'write a file',
    'edit_file': 'edit a file', 'multi_edit': 'edit a file',
    'apply_patch': 'apply a patch', 'read_file': 'read a file',
    'notebook_edit': 'edit a notebook',
}
_WHAT_BY_ACTION = {'shell': 'run a command', 'write': 'edit a file',
                   'read': 'read a file outside the workspace'}

#: A preview of at most this many lines is shown on the card, in a code
#: block; a longer one on ``show``.
SHORT_PREVIEW = 6
#: A final answer longer than this is cut, with a ``more`` hint.
ANSWER_CUT = 900


def _code(text: str) -> str:
    return '```\n' + text.replace('```', "'''") + '\n```'


def _shown_code(preview: str) -> str:
    """A preview inside a code block, every deceptive character named.

    The phone is a terminal-shaped surface: a real tab, a carriage return
    or a bidi override in a command reads on a handset exactly as it
    reads in a shell. The card draws through the same funnel as the
    terminal prompt (``cli_approve.command_lines``), so the two cannot
    disagree about what the command is. No line cap: a card already says
    "Whole action: reply show" past ``SHORT_PREVIEW``, and the block that
    IS drawn here is the whole of a short action.
    """
    from delfin.agent.cli_approve import command_lines
    rows = command_lines(preview)
    return _code('\n'.join(rows) if rows else '-')


def _diff_file_name(preview: str) -> str:
    """The file a diff preview edits, from its ``+++ b/<path>`` header;
    '' when the preview does not name one."""
    for line in preview.splitlines():
        if line.startswith('+++ b/'):
            return line[6:].strip()
    return ''


def approval_card(item: dict, machine: str = '') -> str:
    """An approval (or a plan) as one compact card: what (a command names
    the ``machine`` it runs on), why, the action when it is short, and how
    to answer. No ids, no rule texts.

    What cannot be undone is said right under the first line, in the
    phone's language: the gate's statement (agent/irreversible.py) is taken
    off the preview, each sentence translated before it is filled (lang.DE
    holds every template), and the command follows without it."""
    said, preview = cannot_be_undone(item.get('text'))
    preview = preview.strip('\n')
    lines = preview.splitlines()
    tool = str(item.get('tool') or '')
    if item.get('kind') == 'plan':
        what = 'approve a plan'
    else:
        what = _WHAT.get(tool) or _WHAT_BY_ACTION.get(item.get('action') or '') or ''
    head = '🔐 *' + (t(what) if what else f'`{tool or "?"}`') + '*'
    if machine and item.get('action') == 'shell':
        head += t(' on {machine}').format(machine=machine)
    if lines and not preview.startswith('$') and len(lines) > SHORT_PREVIEW:
        head += ': ' + lines[0][:80] + t(' ({n} lines)').format(n=len(lines) - 1)
    out = [head]
    if said:
        out.append(said)
    if item.get('purpose'):
        out.append(t('Why, as the agent says (unchecked): {purpose}').format(purpose=item['purpose']))
    # A write/edit preview is a diff whose first line(s) name the file
    # (``--- a/p`` / ``+++ b/p``, from api_client._make_diff). The file
    # name is the person's first decision aid, so it goes on its own
    # line above the code block instead of inside it; the content stays.
    if lines and tool in {'write_file', 'edit_file', 'multi_edit', 'notebook_edit'}:
        file_name = _diff_file_name(preview)
        if file_name:
            out.append(t('File: {name}').format(name=file_name))
            body = '\n'.join(l for l in lines
                             if not l.startswith(('--- a/', '+++ b/', '@@ ')))
            body = body.strip('\n') or preview
            lines, preview = body.splitlines(), body
    if lines and len(lines) <= SHORT_PREVIEW:
        out.append(_shown_code(preview))
    elif lines:
        out.append(t('Whole action: reply `{cmd}`.').format(
            cmd='show' if english() else 'zeige'))
    extra = [o for o in item.get('options') or [] if o.get('key') not in {'y', 'n', 'd', 'e', '?', 'c'}]
    if any(o.get('key') == 'c' for o in item.get('options') or []):
        out.append(t('\n'
                     'Change the command: reply "change: NEW COMMAND" (typed). Your command then runs once, '
                     'exactly so.').strip())
    if extra:
        out.append(t('Other answers: ') + ' · '.join(
            f"`{o['key']}` {o.get('label', '')}".strip() for o in extra))
    if not item.get('phoneApproval'):
        out.append(t('Approve this at the computer; not from the phone.'))
    elif item.get('_tap'):
        out.append(tap_line(str(item['_tap'])))
    else:
        out.append(t('Reply *yes* or *no*.'))
    return '\n'.join(out)


def cannot_be_undone(text: str) -> tuple[str, str]:
    """``(statement, rest)`` of an approval's text: the gate's statement of
    what cannot be undone in the phone's language, one line each ("" when
    the text has none), and the action without it."""
    from delfin.agent import irreversible
    said, rest = irreversible.split(str(text or ''))
    if said is None:
        return '', rest
    head, *sentences = said.render(t)
    return '\n'.join([f'*{head}*', *sentences]), rest


def tap_line(token: str) -> str:
    """The card's answer line with two tappable commands (SimpleX 6.4.3+
    highlights /'...' in a bot's message; a tap sends it). The token binds
    the tap to this one card in this one chat (gateway._taps)."""
    yes, no = ('yes', 'no') if english() else ('ja', 'nein')
    return t("Tap /'{yes} {token}' or /'{no} {token}', or reply *yes* / *no* on the card.").format(
        yes=yes, no=no, token=token)


def preview_block(item: dict) -> str:
    """The whole action of an approval, on ``show``."""
    return _shown_code(str(item.get('text') or '').strip('\n') or '-')


_FENCE = re.compile(r"```.*?```", re.S)
_INLINE_CODE = re.compile(r"`[^`\n]+`")
_LINK = re.compile(r"\[([^\]\n]+)\]\((https?://[^)\s]+)\)")
_STRONG = re.compile(r"(\*\*|__)(?=\S)(.+?)(?<=\S)\1")
_HEADING = re.compile(r"^#{1,6}\s+(.+?)\s*#*\s*$", re.M)
_STAR_BULLET = re.compile(r"^(\s*)\*\s+", re.M)


def simplex_text(text: str) -> str:
    """A model's Markdown in SimpleX's own markup: SimpleX bolds *x* (one
    star) and shows **x**, # headings and [text](url) literally (seen on the
    phone, 2026-11-12). **x** / __x__ -> *x*; a single *x* stays (SimpleX
    shows it bold, which reads right); # heading -> *heading*; [text](url) -> text (url), or the url
    alone when both are the same; a "* " bullet -> "• ". Code (``` blocks
    and `inline`) is kept as it is."""
    kept: list[str] = []

    def keep(match):
        kept.append(match.group(0))
        return f"\x00{len(kept) - 1}\x00"

    out = _FENCE.sub(keep, str(text or ''))
    out = _INLINE_CODE.sub(keep, out)
    out = _LINK.sub(lambda m: m.group(2) if m.group(1).strip('`* ') == m.group(2)
                    else f"{m.group(1)} ({m.group(2)})", out)
    out = _STAR_BULLET.sub(lambda m: m.group(1) + '• ', out)
    bold: list[str] = []

    def strong(match):
        bold.append(match.group(2))
        return f"\x01{len(bold) - 1}\x01"

    out = _STRONG.sub(strong, out)
    out = _HEADING.sub(lambda m: f"*{m.group(1).strip('*')}*", out)
    out = re.sub(r"\x01(\d+)\x01", lambda m: f"*{bold[int(m.group(1))]}*", out)
    return re.sub(r"\x00(\d+)\x00", lambda m: kept[int(m.group(1))], out)


def cut(text: str, limit: int = ANSWER_CUT) -> tuple[str, str]:
    """``text`` cut at a paragraph, sentence or word end at most ``limit``
    characters in, and the rest ('' when it fits)."""
    text = str(text or '').strip()
    if len(text) <= limit:
        return text, ''
    head = text[:limit]
    for mark in ('\n\n', '\n', '. ', ' '):
        at = head.rfind(mark)
        if at >= limit // 2:
            head = head[:at + (1 if mark == '. ' else 0)]
            break
    return head.rstrip(), text[len(head):].strip()


def more_hint() -> str:
    kw = 'mehr' if not english() else 'more'
    return '\n\n… ' + t("full answer: /'{word}'").format(word=kw)


#: A session's state, in words (status).
_STATE = {'idle': 'Ready.', 'running': '⏳ Working …', 'needs_input': 'Waiting for an answer.',
          'ended': 'Session ended.'}


def status_text(reply: dict, details: bool = False) -> str:
    """``status``: the state in words and the last answer (cut);
    ``details`` adds what the session is doing right now."""
    state = str(reply.get('state') or '')
    out = [t(_STATE[state]) if state in _STATE else state]
    if (details or state == 'running') and reply.get('activity'):
        out.append(str(reply['activity']))
    if reply.get('answer'):
        out.append(cut(simplex_text(str(reply['answer'])), 1200 if details else 400)[0])
    return '\n'.join(filter(None, out))


def in_forum(title: str, body: str) -> str:
    """A session's post in the forum: its name in bold, then the text."""
    return f'*{title}*\n{body}'


def _command(keyword: str, label: str, params: str = '') -> dict:
    entry = {'type': 'command', 'keyword': keyword, 'label': label}
    if params:
        entry['params'] = params
    return entry


#: The bot's command menus (SimpleX ChatBotCommand, bots/README.md):
#: (English keyword, the keyword a German phone sends, label, params). The
#: German keywords are command words the gateway recognises (matchers);
#: the German labels are lang.DE's.
_MENU = [('sessions', 'sitzungen', 'Your sessions', ''), ('get', 'hol', 'Bring a session here', '<N>'),
         ('new', 'neu', 'Start a session', '<NAME>'), ('status', 'status', 'Status', ''),
         ('pending', 'pending', 'Open requests', ''), ('more', 'mehr', 'Rest of the answer', ''),
         ('language', 'sprache', 'Language', '<en|de|auto>'), ('help', 'hilfe', 'Help', '')]
_GROUP_MENU = [('status', 'status', 'Status', ''), ('pending', 'pending', 'Open requests', ''),
               ('stop', 'stop', 'Stop the run', ''), ('details', 'details', 'What it is doing', ''),
               ('more', 'mehr', 'Rest of the answer', ''), ('name', 'name', 'Name this session', '<NAME>'),
               ('off', 'weg', 'Take it off the phone', ''), ('help', 'hilfe', 'Help', '')]


def _menu(rows, lang):
    from .lang import DE
    german = lang == 'de'
    return [_command(de if german else en, DE.get(label, label) if german else label, params)
            for en, de, label, params in rows]


def menu(lang: str) -> list[dict]:
    """The command menu of the bot's direct chat, in ``lang``."""
    return _menu(_MENU, lang)


def group_menu(lang: str) -> list[dict]:
    """The command menu of a session chat (a group), in ``lang``."""
    return _menu(_GROUP_MENU, lang)
