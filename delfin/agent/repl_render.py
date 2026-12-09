"""Turning a turn into readable terminal lines. Pure, and only pure.

No engine, no threads, no terminal handle — every rule in here is a
function from data to a string, so it can be tested without a PTY. The
controller in ``repl.py`` owns the streams; this module owns the words.

The one rule that is not cosmetic: tool output is arbitrary file content,
and a terminal renders what it is given. A file containing an escape
sequence must not be able to move the cursor, clear the screen, retitle
the window or hide the line after it. The dashboard got this for free by
escaping into HTML; a terminal has to strip.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import unicodedata
from dataclasses import dataclass

from . import markdown_table as _md_table

__all__ = [
    "Theme", "theme_for", "strip_control", "truncate_middle", "visible_command",
    "cut_lines", "cut_line", "one_row",
    "tool_headline", "tool_result_line", "notice_line", "thinking_line",
    "short_tool_name",
    "denied_line", "terminal_width", "human_size",
    "MarkdownStream",
]

# CSI sequences, OSC strings (both BEL- and ST-terminated), and the C0
# controls except tab and newline. \r goes too: a carriage return can
# overwrite the line just written, which is how output hides itself.
_CONTROL_RE = re.compile(
    r"\x1b\[[0-9;?]*[ -/]*[@-~]"          # CSI ... final
    r"|\x1b\][^\x07\x1b]*(?:\x07|\x1b\\)"  # OSC ... BEL | ST
    r"|\x1b[@-Z\\-_]"                      # two-character escapes
    # C0 minus \t (\x09) and \n (\x0a). \r (\x0d) is IN the class on
    # purpose: a carriage return sends the cursor back to column zero, so
    # whatever is written next overwrites the line just printed. That is
    # how output hides itself, and it is the one control character that
    # looks harmless in a diff.
    r"|[\x00-\x08\x0b-\x1f\x7f]"
)

_WS_RE = re.compile(r"\s+")


def visible_command(text: str, *, max_lines: int = 0, width: int = 0,
                    more: str = "more lines", mask=None) -> list[str]:
    """A command as the lines a person reads before approving it.

    The one renderer of a command for every approval surface -- the
    terminal frame, the dashboard card, the live view, the phone. It is
    ``render_run_command`` split into rows, with an optional mask and an
    optional cut:

    * **Every line stays a line**, split on ``\\n`` only: ``true`` + LF +
      ``git stash pop`` is two rows, never ``true git stash pop``.
    * **Every other character that is not visibly itself is named**
      (``visible_escapes``): a CR is ``\\r`` -- also at the end of a line,
      because ``true`` + CR runs as the command ``true\\r``, not ``true``
      -- an ESC is ``\\x1b``, a TAB ``\\t``, U+202E ``\\u202E``.
    * **``mask`` runs on each RAW line, before the escaping.** The
      credential mask reads what the shell will run: on escaped text a TAB
      is the two characters ``\\t``, so ``TOKEN=x`` + TAB + ``rm -rf ~``
      masked ``x\\trm`` as one value and hid the program that runs. A mask
      that raises withholds the line rather than showing it unmasked.
    * **Nothing is cut silently** (``cut_lines``): ``width`` cuts the
      middle of a long row and ``max_lines`` the tail, each saying how
      much it hid; 0 for either means no cut.

    Output: the rows, including any "... N more lines" row. Never raises.
    """
    return cut_lines(_visible_lines(text, mask), max_lines=max_lines,
                     width=width, more=more)


def cut_lines(lines: "list[str]", *, max_lines: int = 0, width: int = 0,
              more: str = "more lines") -> list[str]:
    """Rows already rendered, cut to fit, every cut counted.

    For a surface that receives a rendering (the service's approval
    payload is ``visible_command`` output already): escaping it again
    would show a ``\\r`` as ``\\\\r`` -- by the renderer's own rule a
    backslash and an ``r``, a different command.
    """
    lines = list(lines)
    hidden_lines = 0
    if max_lines and len(lines) > max_lines:
        # One row is kept for the count, so the reader is told, at the
        # bottom, what is above it.
        keep = max(1, max_lines - 1)
        hidden_lines = len(lines) - keep
        lines = lines[:keep]
    out = [cut_line(line, width) for line in lines]
    if hidden_lines:
        out.append(f"… {hidden_lines} {more}")
    return out


def cut_line(line: str, width: int) -> str:
    """``line`` in at most ``width`` characters, saying how many it hid.

    The middle goes (``truncate_middle``: a command's meaning is at both
    ends) and the count is part of the width, so a framed row stays
    inside its frame. Where the full count does not fit beside five kept
    characters it is said short (``(+N)``), and where not even that fits
    the ellipsis alone marks the cut. ``width`` 0 means no cut.
    """
    line = str(line)
    if not width or len(line) <= width:
        return line
    digits = len(str(len(line)))
    for note in ("  ({} chars hidden)", " (+{})"):
        keep = width - len(note.format("9" * digits))
        if keep >= 5:
            return (truncate_middle(line, keep)
                    + note.format(len(line) - keep + 1))
    return truncate_middle(line, width)


def one_row(text: str, *, width: int = 0, mask=None) -> str:
    """A command as ONE row: the rendering above with each line break
    spelled ``\\n``.

    For a place that has one line to give -- an argument row inside a
    frame, a dialog's subtitle, an HTML ``<code>`` where a line break
    draws as a space. Unambiguous because a literal backslash is shown
    doubled, so ``\\n`` can only be a line break.
    """
    return cut_line("\\n".join(_visible_lines(text, mask)), width)


def _visible_lines(text: str, mask=None) -> list[str]:
    """``text`` split on line feeds, each line masked, then escaped."""
    try:
        raw = str(text if text is not None else "")
    except Exception:
        return ["<unrenderable>"]
    out = []
    for line in raw.split("\n"):
        if mask is not None:
            try:
                line = mask(line)
            except Exception:
                line = "<mask failed>"
        out.append(visible_escapes(line))
    return out


# A markdown blockquote marker at the head of a line. Harness speech is
# never quoting anything, so wherever this appears it is formatting meant
# for the surface that renders markdown.
_QUOTE_RE = re.compile(r"^>\s?")

# The argument that says what a call is actually doing. Anything not
# listed falls back to the first key present in _FALLBACK_KEYS, and a tool
# with none of them renders as its name plus an argument count — never a
# dump of the whole input.
_HEADLINE_ARG: dict[str, tuple[str, ...]] = {
    "bash": ("command",),
    "bash_background": ("command",),
    "bash_output": ("job_id",),
    "bash_kill": ("job_id",),
    "read_file": ("path", "file_path"),
    "write_file": ("path", "file_path"),
    "edit_file": ("path", "file_path"),
    "multi_edit": ("path", "file_path"),
    "notebook_read": ("path", "file_path"),
    "notebook_edit": ("path", "file_path"),
    "apply_patch": ("path", "file_path"),
    "grep_file": ("pattern", "query"),
    "list_files": ("path", "pattern"),
    "find_definition": ("name", "symbol"),
    "find_references": ("name", "symbol"),
    "read_document": ("path", "file_path"),
    "edit_sheet": ("path", "file_path"),
    "create_docx": ("path", "file_path"),
    "create_pdf": ("path", "file_path"),
    "draft_email": ("subject", "to"),
    "publish_report": ("title", "path"),
    "search_docs": ("query",),
    "read_section": ("section", "doc"),
    "search_calcs": ("query",),
    "get_calc_info": ("calc_id", "name"),
    "web_search": ("query",),
    "web_fetch": ("url",),
    "run_tests": ("path", "target"),
    "subagent": ("description", "task", "prompt"),
    "orchestrate": ("description", "goal"),
    "skill": ("name",),
    "task_create": ("title", "subject"),
    "task_update": ("task_id", "title"),
    "remember": ("text", "name"),
    "history_search": ("query",),
    "schedule_wakeup": ("reason",),
    "cron_create": ("name", "schedule"),
    "enter_worktree": ("branch", "name"),
    "ask_user_question": ("question",),
}

_FALLBACK_KEYS: tuple[str, ...] = (
    "command", "path", "file_path", "pattern", "query", "url", "name",
    "title", "description", "task", "text",
)

_DEFAULT_WIDTH = 100
_MIN_WIDTH = 40


@dataclass(frozen=True)
class Theme:
    """ANSI colour, or nothing at all when the output is not a terminal."""

    enabled: bool = False

    def _wrap(self, code: str, text: str) -> str:
        return f"\x1b[{code}m{text}\x1b[0m" if self.enabled and text else text

    def dim(self, text: str) -> str:
        return self._wrap("2", text)

    def bold(self, text: str) -> str:
        return self._wrap("1", text)

    def red(self, text: str) -> str:
        return self._wrap("31", text)

    def green(self, text: str) -> str:
        return self._wrap("32", text)

    def yellow(self, text: str) -> str:
        return self._wrap("33", text)

    def cyan(self, text: str) -> str:
        return self._wrap("36", text)


def theme_for(stream, mode: str = "auto") -> Theme:
    """Colour decision for *stream*.

    ``NO_COLOR`` and ``TERM=dumb`` are honoured because a pipeline, a CI
    log and a screen reader all end up reading this.
    """
    if mode == "always":
        return Theme(enabled=True)
    if mode == "never":
        return Theme(enabled=False)
    if os.environ.get("NO_COLOR"):
        return Theme(enabled=False)
    if os.environ.get("TERM", "") == "dumb":
        return Theme(enabled=False)
    try:
        return Theme(enabled=bool(stream.isatty()))
    except Exception:
        return Theme(enabled=False)


def terminal_width(default: int = _DEFAULT_WIDTH) -> int:
    try:
        cols = shutil.get_terminal_size((default, 24)).columns
    except Exception:
        return default
    return max(_MIN_WIDTH, min(int(cols), 200))


def strip_control(text: str) -> str:
    """Remove escape sequences and C0 controls, keeping tabs and newlines."""
    if not text:
        return ""
    return _CONTROL_RE.sub("", str(text))


# Characters that occupy no width but still steer what is read: the
# bidirectional overrides and isolates (an RLO reorders the line it is in, so
# `\u202egnp.exe` shows as `exe.png`), the joiners, the invisible operators,
# the fillers and blanks a script can hide in, and the combining marks.
# `str.isprintable()` says False for every entry here -- measured, each one --
# which is why each is named: the filter below would otherwise pass it as
# visible. The characters `isprintable()` passes and still occupy no width
# (U+3164, U+115F, U+1160, U+FFA0, U+2800, and the Mn combining and Me
# enclosing marks, e.g. U+0301, U+20DD) are named here too, so the escape
# decides, not the platform's printing filter.
_INVISIBLE = {
    0x00AD: r"\u00AD", 0x034F: r"\u034F", 0x061C: r"\u061C", 0x115F: r"\u115F",
    0x1160: r"\u1160", 0xFFA0: r"\uFFA0",
    0x17B4: r"\u17B4", 0x180E: r"\u180E", 0x200B: r"\u200B", 0x200C: r"\u200C",
    0x200D: r"\u200D", 0x200E: r"\u200E", 0x200F: r"\u200F", 0x202A: r"\u202A",
    0x202B: r"\u202B", 0x202C: r"\u202C", 0x202D: r"\u202D", 0x202E: r"\u202E",
    0x2060: r"\u2060", 0x2066: r"\u2066", 0x2067: r"\u2067", 0x2068: r"\u2068",
    0x2069: r"\u2069", 0x2800: r"\u2800", 0x3164: r"\u3164", 0xFEFF: r"\uFEFF",
}
#: ``\t`` and ``\r`` are C0 and no wider than a space, so the generic branch
#: below would show them as ``\x09`` / ``\x0d``; the short spellings are what
#: a person recognises in a command. "\n" is absent: a line break is handled
#: before this table is consulted, so an entry here could never be reached.
_SHOWN_CONTROLS = {"\t": r"\t", "\r": r"\r"}


def visible_escapes(text: str, *, literal: bool = False) -> str:
    """*text* with every character that is not visibly itself shown as an escape.

    Strip is the wrong verb for something a person is asked to approve: it
    turns ``true`` + CR + ``git stash pop`` into one line that reads as
    ``truegit stash pop``, and the carriage return then overwrites what is
    on screen. So escape sequences, C0 controls, the invisible joiners and
    the bidirectional overrides each become a backslash escape
    (``\\x1b[2K``, ``\\t``, ``\\u200D``, ``\\u202E``) and nothing is deleted.
    Spaces stay spaces: they are what makes a command readable.

    The backslash itself is escaped first, so the spelling of an escape
    never reads as the escape: ``a`` + backslash + ``t`` shows ``a\\\\t``,
    and a TAB shows ``a\\t`` -- one spelling per character, and a person
    can tell a filename that carries the two characters ``\\t`` from one
    that carries a TAB.

    ``literal=True`` is for text that is ALREADY a literal with its own
    escapes -- a ``repr`` or a JSON dump, which spell a newline ``\\n``
    and a backslash ``\\\\``: there the backslash is left alone (doubling
    it would show a different value) and only what the literal leaves raw,
    a printable zero-width or bidi character, is escaped.
    """
    out: list[str] = []
    import unicodedata
    for ch in str(text or ""):
        code = ord(ch)
        if ch in ("\n",):
            out.append(ch)                     # a line break is a line break
        elif ch == "\\":
            # the spelling of an escape; a literal already spells its own
            out.append(ch if literal else "\\\\")
        elif ch in _SHOWN_CONTROLS:
            out.append(_SHOWN_CONTROLS[ch])
        elif code in _INVISIBLE:
            out.append(_INVISIBLE[code])
        elif unicodedata.category(ch) in ("Mn", "Me"):
            # a combining or enclosing mark: no width of its own, steers
            # what is read (U+20DD draws a circle over the previous char).
            out.append(f"\\u{code:04x}")
        elif ch == " " or ch.isprintable():
            out.append(ch)
        elif code < 0x100:
            out.append(f"\\x{code:02x}")
        elif code > 0xFFFF:
            out.append(f"\\U{code:08x}")
        else:
            out.append(f"\\u{code:04x}")
    return "".join(out)


def render_run_command(command: str) -> str:
    """A shell command as it runs: one line per line, nothing invisible.

    The one renderer every approval surface uses for the text a person is
    asked to judge -- the terminal frame, the dashboard card, the approvals
    room and the phone. Its two contracts are:

    * **Every line is shown.** The command's line breaks are its own; a
      second line is never folded into the first with a space, because that
      is how ``true`` + newline + a second command reads as one harmless
      line.
    * **Nothing on the line is invisible.** Tabs, carriage returns, ANSI
      escapes, filenames built from zero-width joiners and a right-to-left
      override are all escaped (``visible_escapes``), so what is shown can
      only be what runs.

    Long lines are not cut here: a truncation belongs to the surface that
    needs it, and it must keep both ends (``truncate_middle``) so a later
    word cannot be lost to an ellipsis.

    Output: the command text, ``$ `` never included -- each surface prefixes
    what it shows. Empty input is ``""`` -- ``visible_escapes("")`` already
    answers ``""``, so there is no separate empty-guard here to maintain.
    """
    return visible_escapes(str(command or ""))


def truncate_middle(text: str, width: int) -> str:
    """Shorten to *width*, keeping both ends.

    Both ends, because a long shell command carries its meaning at the
    front (the program) and at the back (the target), and cutting the
    tail hides which file is about to be written.
    """
    text = str(text)
    if width <= 1 or len(text) <= width:
        return text
    if width <= 4:
        return text[:width]
    keep = width - 1
    head = (keep + 1) // 2
    tail = keep - head
    return f"{text[:head]}…{text[len(text) - tail:]}" if tail else f"{text[:head]}…"


def human_size(n: int) -> str:
    n = int(n or 0)
    if n < 1024:
        return f"{n} B"
    if n < 1024 * 1024:
        return f"{n / 1024:.1f} kB"
    return f"{n / (1024 * 1024):.1f} MB"


def _as_dict(tool_input) -> dict:
    """The engine hands over a JSON STRING; a caller may hand over a dict."""
    if isinstance(tool_input, dict):
        return tool_input
    if not tool_input:
        return {}
    try:
        loaded = json.loads(tool_input)
    except (TypeError, ValueError):
        return {}
    return loaded if isinstance(loaded, dict) else {}


def short_tool_name(name: str) -> str:
    """``mcp__delfin-docs__read_file`` -> ``delfin-docs:read_file``.

    The server stays in the name on purpose. It is the difference between
    a call DELFIN gated and a call that ran somewhere else, outside the
    workspace sandbox and outside the bash deny-list — so it belongs on
    screen, just not as eleven characters of scaffolding.
    """
    name = str(name or "")
    if name.startswith("mcp__"):
        parts = name.split("__", 2)
        if len(parts) == 3 and parts[1] and parts[2]:
            return f"{parts[1]}:{parts[2]}"
    return name


def _bare_name(name: str) -> str:
    """The tool's own name, for looking up which argument matters."""
    short = short_tool_name(name)
    return short.split(":", 1)[-1] if ":" in short else short


def _headline_value(name: str, args: dict) -> str:
    for key in _HEADLINE_ARG.get(_bare_name(name), ()) + _FALLBACK_KEYS:
        value = args.get(key)
        if isinstance(value, (str, int, float)) and str(value).strip():
            if key == "command" and isinstance(value, str):
                # The approval dialog masks a credential in a command; the
                # headline drawn above it printed the same command whole.
                # Same rule, so the two rows cannot disagree. Commands only:
                # the rule withholds any line naming auth/token/secret, which
                # for a file path would hide which file is being touched.
                from .cli_approve import redact
                return redact(value)
            return str(value)
    return ""


def tool_headline(name: str, tool_input, *, width: int = _DEFAULT_WIDTH,
                  theme: Theme | None = None) -> str:
    """One line naming the call and the argument that matters.

    Never raises and never grows: a 400-line heredoc passed as
    ``bash.command`` collapses to one line, or it destroys the transcript
    it is supposed to describe.
    """
    theme = theme or Theme()
    raw = strip_control(str(name or "tool")).strip() or "tool"
    name = short_tool_name(raw)
    args = _as_dict(tool_input)
    value = _headline_value(raw, args)
    if value:
        value = _WS_RE.sub(" ", strip_control(value)).strip()
    elif args:
        value = f"({len(args)} args)"

    marker = "⏺ "
    budget = max(_MIN_WIDTH, width) - len(marker) - len(name) - 2
    if value and budget > 4:
        value = truncate_middle(value, budget)
    head = theme.bold(name)
    return f"{marker}{head}  {theme.dim(value)}" if value else f"{marker}{head}"


#: How many lines of a tool's own output are shown under its summary.
#: Three: enough for a pytest tally, a traceback's last frame or the
#: path something was written to, and few enough that a thousand-line
#: run does not push the conversation off the screen.
_RESULT_TAIL_LINES = 3

# Edits are the one result where the middle, not the tail, is the answer.
# The native editors return a unified diff; apply_patch returns a compact
# success object and keeps the diff in its input.  A bounded, dedicated
# preview makes both paths read like an edit instead of like an arbitrary
# command that happened to return N bytes.
_EDIT_TOOLS = frozenset({
    "write_file", "edit_file", "multi_edit", "apply_patch",
})
_EDIT_DIFF_LINES = 24
_HUNK_RE = re.compile(
    r"^@@\s+-(\d+)(?:,\d+)?\s+\+(\d+)(?:,\d+)?\s+@@")
_PATCH_FILE_RE = re.compile(
    r"^\*\*\*\s+(?:Update|Add|Delete) File:\s*(.+?)\s*$")


#: The field a one-line JSON envelope carries its real output in. Not
#: a list of tool names: the SHAPE decides, so a provider whose wrapper
#: looks different is neither silently mangled nor silently unwrapped.
_CARRYING_FIELDS = ("stdout", "output", "text", "result")

#: The two fields a SHELL envelope puts the command's own words in.
#: ``stderr`` is not a carrying field on its own -- a payload that merely
#: has a ``stderr`` is not a shell -- but for a payload that names its
#: ``exit_code`` it is half of what the command said.
_SHELL_FIELDS = ("stdout", "stderr")


def _shell_output(payload: dict) -> "str | None":
    """What a shell envelope says the command printed, or None.

    ``api_client`` answers a shell call with
    ``exit_code``/``elapsed_s``/``stdout``/``stderr``/``command``/``cwd``.
    Reading only ``stdout`` hid the ordinary failing command: it writes
    its reason to stderr and nothing to stdout, so the carrying field was
    blank and the envelope was drawn instead of the message.

    ``TerminalAgent._shell_lines`` (``repl.py``) already joins the two for
    the ``!cmd`` escape; this is the same rule for the result line, so the
    terminal reads a shell result one way wherever it reads it.

    None for a payload that is not a shell envelope (no ``exit_code``, or
    neither half) -- that shape keeps its own handling. An empty string
    when the command wrote nothing, which the caller draws as "(no
    output)" rather than as a box.
    """
    if "exit_code" not in payload:
        return None
    # The reader rule is TerminalAgent._shell_lines' (repl.py): a refusal
    # names itself first -- api_client puts the reason the command never
    # ran ("the sandbox could not be applied, so the command did not
    # run ...") in `error`, with both halves blank. Measured on the
    # branch that shipped the unwrap: that payload drew "(no output)"
    # and the reason was nowhere on screen.
    if payload.get("error"):
        code = payload.get("exit_code")
        refused = "refused: " + _WS_RE.sub(
            " ", str(payload["error"]).strip())
        if code not in (0, None):
            refused += f"\n(exit {code})"
        return refused
    if not any(field in payload for field in _SHELL_FIELDS):
        return None
    parts = [payload.get(field) for field in _SHELL_FIELDS]
    if not all(isinstance(p, str) for p in parts if p is not None):
        return None
    code = payload.get("exit_code")
    if code in (0, None):
        # A successful command's answer is its stdout; warnings on stderr
        # (a DeprecationWarning, a progress bar) come first, so the tail
        # the row keeps is the answer and not the noise (review of #1009:
        # an energy on stdout vanished behind three warnings).
        parts = list(reversed(parts))
    joined = "\n".join(p for p in parts if p is not None and p.strip())
    if not joined.strip():
        if code not in (0, None):
            # `false`, a grep with no match: the exit code is the ONLY
            # thing the command said. meta.ok stays True for a non-zero
            # exit, so a row without the marker hides the failure.
            joined = f"(exit {code})"
        else:
            # Both halves blank on a SUCCESSFUL command: if another
            # carrying field holds content, that is the answer -- the
            # old single-field unwrap answers for it (measured:
            # {"exit_code": 0, "stderr": "", "result": "42"} drew
            # "(no output)" where the blank halves won the race).
            others = [payload[f] for f in _CARRYING_FIELDS if f in payload]
            if any(isinstance(v, str) and v.strip() for v in others):
                return None
    elif code not in (0, None):
        joined += f"\n(exit {code})"
    notes = payload.get("notes")
    notes = list(notes) if isinstance(notes, (list, tuple)) else []
    # The envelope's own advice rides along like a note: a push that
    # failed for want of credentials says so in `hint`, not in stderr.
    notes += [payload[k] for k in ("hint", "cage_note", "skill_hint")
              if isinstance(payload.get(k), str) and payload[k].strip()]
    if notes:
        # IO2 warn findings ride in the result so they are not silent.
        note_lines = [f"note: {_WS_RE.sub(' ', str(n).strip())}"
                      for n in notes if str(n).strip()]
        if note_lines:
            joined = "\n".join(([joined] if joined.strip() else [])
                               + note_lines)
    return joined


def _envelope_carrying(output: str) -> str | None:
    """The output a ONE-LINE JSON envelope carries, or None.

    ``{"exit_code": 0, "stdout": "136\\n", "cwd": "."}`` is what a shell
    tool returns: the answer rides in ``stdout`` and the envelope's one
    line is exactly the middle ``truncate_middle`` destroys, so the line
    watched during the turn lost the answer while /trace kept it. The
    carrying field alone goes on the screen instead.

    Only the one-line form: a pretty-printed envelope has real lines and
    keeps today's tail behaviour. A payload with no carrying field (a
    search result, a summary table) is data, not packaging; one with
    several is ambiguous. A lone flag like ``exit_code`` is not a
    payload -- unwrapping it would print a bare ``0``.
    """
    if "\n" in output or not output.strip():
        return None
    try:
        payload = json.loads(output)
    except ValueError:
        return None
    if not isinstance(payload, dict):
        return None
    # A shell envelope first: it names BOTH halves, so the one-field rule
    # below would call it ambiguous and draw the box. ``_shell_lines`` in
    # the REPL reads the same shape the same way.
    shell = _shell_output(payload)
    if shell is not None:
        return shell
    values = [payload[field] for field in _CARRYING_FIELDS if field in payload]
    if len(values) != 1 or not isinstance(values[0], str):
        return None
    value = values[0]
    return value if value.strip() else None


_CARRYING_KEY_RE = re.compile(
    r'"(' + "|".join(_CARRYING_FIELDS) + r')"\s*:\s*"')

_SHELL_KEY_RE = re.compile(
    r'"(' + "|".join(_SHELL_FIELDS) + r')"\s*:\s*"')


def _literal_at(text: str, start: int) -> "tuple[str, bool, int]":
    """Decode the JSON string literal whose body starts at *start*.

    Returns ``(value, complete, end)``: ``complete`` when the closing
    quote is inside *text*, ``end`` one past it (or the cut point). A cut
    can land inside an escape (``\\u00e`` or a lone backslash), so the
    literal is shortened until it decodes -- at most six characters.
    """
    i, n = start, len(text)
    complete = False
    while i < n:
        ch = text[i]
        if ch == "\\":
            i += 2
            continue
        if ch == '"':
            complete = True
            break
        i += 1
    literal = text[start:min(i, n)]
    for trim in range(0, 7):
        try:
            return (json.loads('"' + literal[:len(literal) - trim] + '"'),
                    complete, i)
        except ValueError:
            continue
    return "", complete, i


def _cut_envelope_carrying(output: str) -> "tuple[str, bool] | None":
    """The carrying field of a one-line JSON envelope that was CUT short.

    The engine forwards the first 2000 characters of a result to the
    screen. A shell envelope longer than that is no longer valid JSON,
    so ``_envelope_carrying`` declined it and the transcript showed the
    cut packaging -- ``{"exit_code": 0, "elapsed_s": …`` -- for every
    command with more than about 1.9 kB of output.

    Returns ``(value, complete)``: ``complete`` when the string literal
    closes inside the slice (only later envelope fields were cut), False
    when the output itself was cut. None when the text is not an object
    prefix, or names no carrying field, or more than one.

    A shell envelope names two halves; both are read, in the order they
    were written, and joined as ``_shell_output`` joins them, so a blank
    ``stdout`` does not hide the ``stderr`` a failing command wrote.
    """
    if "\n" in output or not output.lstrip().startswith("{"):
        return None
    # A shell envelope cut short: read its halves in the order they were
    # written, so a blank ``stdout`` does not end the search before the
    # ``stderr`` that carries the reason a command failed.
    if '"exit_code"' in output:
        halves = [(m.group(1), m.end()) for m in _SHELL_KEY_RE.finditer(output)]
        if halves:
            parts: list[str] = []
            complete = True
            for _field, start in halves:
                value, closed, _end = _literal_at(output, start)
                if value.strip():
                    parts.append(value)
                if not closed:
                    complete = False
                    break
            joined = "\n".join(parts)
            if joined.strip():
                return joined, complete
            return None
    keys = list(_CARRYING_KEY_RE.finditer(output))
    if len(keys) != 1:
        return None
    value, complete, _end = _literal_at(output, keys[0].end())
    if not value.strip():
        return None
    return value, complete


def result_body(output: str) -> str:
    """A result as its output, not its packaging -- for Ctrl+O."""
    output = output or ""
    carrying = _envelope_carrying(output)
    if carrying is not None:
        return carrying
    cut = _cut_envelope_carrying(output)
    if cut is not None:
        value, complete = cut
        return value if complete else (
            value.rstrip("\n") + "\n… (cut for display)")
    return output


def _result_head(output: str, width: int) -> list[str]:
    """The first few non-empty lines, for output whose end is not here."""
    lines = [ln.rstrip() for ln in output.splitlines() if ln.strip()]
    budget = max(_MIN_WIDTH, width) - 6
    return ["      " + truncate_middle(_WS_RE.sub(" ", ln).strip(), budget)
            for ln in lines[:_RESULT_TAIL_LINES]]


def _result_tail(output: str, width: int) -> list[str]:
    """The last few non-empty lines of a result, ready to print."""
    if not output or not output.strip():
        return []
    lines = [ln.rstrip() for ln in output.splitlines()]
    lines = [ln for ln in lines if ln.strip()]
    if not lines:
        return []
    budget = max(_MIN_WIDTH, width) - 6
    return ["      " + truncate_middle(_WS_RE.sub(" ", ln).strip(), budget)
            for ln in lines[-_RESULT_TAIL_LINES:]]


def _extract_diff(text: str) -> list[str]:
    """Return the unified/apply-patch part of an editor result."""
    lines = strip_control(text or "").splitlines()
    start = None
    patch_form = False
    for i, line in enumerate(lines):
        if line == "*** Begin Patch":
            start, patch_form = i, True
            break
        if line.startswith("diff --git "):
            start = i
            break
        if (line.startswith("--- ") and i + 1 < len(lines)
                and lines[i + 1].startswith("+++ ")):
            start = i
            break
    if start is None:
        return []

    end = len(lines)
    if patch_form:
        for i in range(start + 1, len(lines)):
            if lines[i] == "*** End Patch":
                end = i + 1
                break
    else:
        # Native editor advice is appended after the diff, separated by a
        # truly empty row.  An empty source-code context row is " " in a
        # unified diff, so it cannot be mistaken for this separator.
        for i in range(start + 1, len(lines) - 1):
            if lines[i] == "" and lines[i + 1].lstrip().startswith(
                    ("Tip:", "Note:", "NOTE:")):
                end = i
                break
    return lines[start:end]


def _diff_path(value: str) -> str:
    value = (value or "").strip().split("\t", 1)[0]
    if value in ("", "/dev/null"):
        return ""
    if value.startswith(("a/", "b/")):
        value = value[2:]
    return value


def _diff_paths(lines: list[str], output: str,
                tool_input: dict | None) -> list[str]:
    paths: list[str] = []

    def keep(value: str) -> None:
        value = _diff_path(value)
        if value and value not in paths:
            paths.append(value)

    for line in lines:
        match = _PATCH_FILE_RE.match(line)
        if match:
            keep(match.group(1))
        elif line.startswith("+++ "):
            keep(line[4:])
        elif line.startswith("--- ") and not paths:
            keep(line[4:])

    # apply_patch's result names touched files even though its body carries
    # no diff.  It is also more reliable than parsing a quoted git header.
    try:
        payload = json.loads(output or "")
    except (TypeError, ValueError):
        payload = None
    if isinstance(payload, dict):
        for path in payload.get("files_touched", []) or []:
            keep(str(path))

    args = tool_input or {}
    for key in ("path", "file_path"):
        value = args.get(key)
        if isinstance(value, str) and value.strip():
            keep(value)
            break
    return paths


def _apply_patch_succeeded(output: str, meta: dict,
                           tool_input: dict | None) -> bool:
    args = tool_input or {}
    if bool(args.get("check_only")):
        return False
    try:
        payload = json.loads(output or "")
    except (TypeError, ValueError):
        payload = None
    if isinstance(payload, dict):
        if payload.get("error") or payload.get("check_only"):
            return False
        status = str(payload.get("status", "") or "").lower()
        if status in {"staged", "denied", "error", "failed", "check_failed"}:
            return False
        if status:
            return status in {"ok", "success", "applied"}
        return bool(payload.get("files_touched"))
    lowered = (output or "").lower()
    if any(word in lowered for word in ("error", "failed", "refused", "denied")):
        return False
    return meta.get("ok") is not False


def _numbered_diff_rows(lines: list[str], paths: list[str]
                        ) -> list[tuple[str, str]]:
    """Turn diff rows into (style, text), adding useful line numbers."""
    rows: list[tuple[str, str]] = []
    old_line: int | None = None
    new_line: int | None = None
    current_path = ""
    multi = len(paths) > 1

    for line in lines:
        patch_file = _PATCH_FILE_RE.match(line)
        if patch_file:
            current_path = _diff_path(patch_file.group(1))
            old_line = new_line = None
            if multi:
                rows.append(("file", current_path))
            continue
        if line in {"*** Begin Patch", "*** End Patch"}:
            continue
        if line.startswith("+++ "):
            current_path = _diff_path(line[4:]) or current_path
            if multi and current_path:
                rows.append(("file", current_path))
            continue
        if line.startswith(("--- ", "diff --git ", "index ",
                            "new file mode ", "deleted file mode ",
                            "similarity index ", "rename from ",
                            "rename to ")):
            continue
        if line.startswith("@@"):
            match = _HUNK_RE.match(line)
            if match:
                old_line, new_line = int(match.group(1)), int(match.group(2))
            else:
                old_line = new_line = None
            rows.append(("hunk", line))
            continue
        if not line:
            continue
        if line.startswith("\\ No newline"):
            rows.append(("meta", line))
            continue

        kind = "context"
        number: int | None = None
        if line.startswith("+") and not line.startswith("+++"):
            kind, number = "add", new_line
            if new_line is not None:
                new_line += 1
        elif line.startswith("-") and not line.startswith("---"):
            kind, number = "delete", old_line
            if old_line is not None:
                old_line += 1
        elif line.startswith(" "):
            number = new_line if new_line is not None else old_line
            if old_line is not None:
                old_line += 1
            if new_line is not None:
                new_line += 1
        else:
            # apply_patch's compact format can carry unnumbered metadata.
            kind = "meta"

        if number is not None:
            rows.append((kind, f"{number:>5} {line}"))
        else:
            rows.append((kind, line))
    return rows


def _cut_right(text: str, width: int) -> str:
    """Keep a diff marker and line number visible when a code row is long."""
    width = max(1, int(width))
    if len(text) <= width:
        return text
    return text[:max(0, width - 1)] + "…"


def _edit_result(name: str, output: str, *, meta: dict,
                 tool_input: dict | None, width: int,
                 theme: Theme) -> str | None:
    bare = _bare_name(name)
    if bare not in _EDIT_TOOLS:
        return None

    source = output
    lines = _extract_diff(source)
    if bare == "apply_patch":
        if not _apply_patch_succeeded(output, meta, tool_input):
            return None
        args = tool_input or {}
        source = str(args.get("diff") or args.get("patch") or "")
        lines = _extract_diff(source)
    if not lines:
        return None

    additions = sum(
        1 for line in lines
        if line.startswith("+") and not line.startswith("+++"))
    deletions = sum(
        1 for line in lines
        if line.startswith("-") and not line.startswith("---"))
    paths = _diff_paths(lines, output, tool_input)

    action = "Edited"
    if any(line.startswith("--- /dev/null") for line in lines) or any(
            line.startswith("*** Add File:") for line in lines):
        action = "Created"
    elif any(line.startswith("+++ /dev/null") for line in lines) or any(
            line.startswith("*** Delete File:") for line in lines):
        action = "Deleted"

    label = paths[0] if len(paths) == 1 else f"{len(paths)} files"
    if not label:
        label = "file"
    total_width = max(_MIN_WIDTH, int(width or _DEFAULT_WIDTH))
    counts = f" (+{additions} -{deletions})"
    path_budget = max(8, total_width - len("  ⎿ ") - len(action) - 1
                      - len(counts))
    label = truncate_middle(label, path_budget)
    head = "  ⎿ " + theme.bold(f"{action} {label}{counts}")

    rows = _numbered_diff_rows(lines, paths)
    omitted = max(0, len(rows) - _EDIT_DIFF_LINES)
    rows = rows[:_EDIT_DIFF_LINES]
    budget = total_width - 6
    rendered: list[str] = [head]
    for kind, row in rows:
        row = _cut_right(row, budget)
        if kind == "add":
            row = theme.green(row)
        elif kind == "delete":
            row = theme.red(row)
        elif kind in {"hunk", "file"}:
            row = theme.cyan(row)
        else:
            row = theme.dim(row)
        rendered.append("      " + row)
    if omitted:
        rendered.append(theme.dim(f"      … {omitted} more diff lines"))
    return "\n".join(rendered)


def tool_result_line(name: str, output: str, *, meta: dict | None = None,
                     tool_input: dict | None = None,
                     width: int = _DEFAULT_WIDTH,
                     theme: Theme | None = None) -> str:
    """What came back — and whether it worked.

    Without *meta* the counts come from the head slice the engine
    forwards, so they are reported as a floor (``34+ lines``) rather than
    stated as a measurement.
    """
    theme = theme or Theme()
    meta = meta or {}
    output = strip_control(output or "")

    if meta.get("ok") is False:
        reason = _WS_RE.sub(" ", str(meta.get("error") or "").strip())
        reason = reason or "the call did not succeed"
        budget = max(_MIN_WIDTH, width) - 12
        return "  ⎿ " + theme.red(f"blocked: {truncate_middle(reason, budget)}")

    edit = _edit_result(
        name, output, meta=meta, tool_input=tool_input,
        width=width, theme=theme)
    if edit is not None:
        return edit

    if not output and not meta:
        return "  ⎿ " + theme.dim("(no output)")

    # A one-line JSON envelope is packaging: its byte count is not the
    # answer's size and its single line is the middle truncate_middle
    # cuts. Show what the carrying field says, nothing about the box.
    carrying = _envelope_carrying(output)
    if carrying is not None:
        # json-escaped controls surface only after decoding, so the
        # carrying field needs its own pass.
        carrying = strip_control(carrying)
        tail = _result_tail(carrying, width)
        if tail:
            return "\n".join(theme.dim(t) for t in tail)
        return "  ⎿ " + theme.dim("(no output)")

    cut = _cut_envelope_carrying(output)
    if cut is not None:
        value, complete = cut
        value = strip_control(value)
        if complete:
            # Only fields after the output were cut: its end is here.
            tail = _result_tail(value, width)
            if tail:
                return "\n".join(theme.dim(t) for t in tail)
        else:
            # The output itself was cut, so its last lines are not here
            # and the last lines that ARE here would pass for them.
            shown = len([ln for ln in value.splitlines() if ln.strip()])
            head = _result_head(value, width)
            more = max(0, shown - len(head))
            return "\n".join(
                [theme.dim(h) for h in head]
                + [theme.dim(f"      … {more}+ more lines, cut for display "
                               "(ctrl+o shows what was kept)")])

    if output.lstrip().startswith("{") and "\n" not in output.strip():
        # A one-line JSON envelope whose packaging neither unwrap could
        # recover -- the head slice destroyed the middle, so the line the
        # reader sees is no longer valid JSON and the payload inside it
        # is gone. Only a DESTROYED envelope reaches this branch: if the
        # text still parses, its data is readable and the count-and-tail
        # path below shows it -- the unwraps above declined it for a
        # reason (data with no single carrying field, a null value),
        # not because the packaging was destroyed. Measured on the
        # branch that shipped this guard: intact payloads
        # ({"result": -76.4, "units": "Eh"}, {"output": null}, ...) were
        # hidden behind this line, because the old test was a substring
        # match that never asked whether the JSON was still valid.
        try:
            json.loads(output)
            parses = True
        except ValueError:
            parses = False
        # Only a shell ENVELOPE: data JSON that was cut (a search result
        # list) keeps the count, the size and the fragment below -- the
        # substring test on any carrying key hid those too (review of
        # #1009), while a real envelope always says `exit_code`.
        if not parses and '"exit_code"' in output:
            # A cut is a display limit, not an error: dim, not red.
            return ("  ⎿ " + theme.dim(
                "result packaging cut for display — payload not shown "
                "here; /trace has the full result"))

    lines = len(output.rstrip("\n").splitlines())
    exact = "chars" in meta and int(meta.get("chars") or 0) >= len(output)
    chars = int(meta.get("chars") or len(output))
    truncated = bool(meta.get("truncated"))

    word = "line" if lines == 1 else "lines"
    if exact and not truncated:
        body = f"{lines} {word}, {human_size(chars)}"
    else:
        body = f"{lines}+ {word}, {human_size(chars)}"
    if truncated:
        body += " (truncated)"
    notes = _WS_RE.sub(" ", str(meta.get("notes") or "").strip())
    if notes:
        body += f" · {truncate_middle(notes, 60)}"
    head = "  ⎿ " + theme.dim(body)

    # A count is not a result. "34 lines, 2.1 kB" says a command ran and
    # nothing about what it found, so the reader has to ask the agent
    # what its own tool said. The last few lines are where the answer
    # usually is -- a pytest summary, the bottom of a traceback, the file
    # that was written -- and they cost three rows.
    tail = _result_tail(output, width)
    return head + ("\n" + "\n".join(theme.dim(t) for t in tail)
                   if tail else "")


def notice_line(text: str, *, theme: Theme | None = None) -> str:
    """Harness speech. Visually apart from the answer, on purpose.

    Line structure survives. Collapsing every run of whitespace turned the
    end-of-turn task report — a heading plus one indented line per open
    item — into a single wrapped paragraph where the checkbox glyphs ran
    together and nothing could be counted at a glance. Within a line the
    collapse stays: a notice assembled from tool output must not be able
    to smuggle in columns of its own.
    """
    theme = theme or Theme()
    cleaned = strip_control(text or "")
    lines = [_WS_RE.sub(" ", ln).strip() for ln in cleaned.split("\n")]
    # A notice is written once and read on two surfaces. The dashboard
    # reads it as markdown, where a leading "> " sets the line apart; the
    # terminal has its own marker for that, and both together produced
    #     ! > ⏳ First turn on kit.glm-5.3: the endpoint is building ...
    # on the first line of a session, which is where a user's impression
    # of the whole thing is formed.
    lines = [_QUOTE_RE.sub("", ln, count=1) for ln in lines]
    # Keep interior blanks out; a notice is dense by nature.
    kept = [ln for ln in lines if ln]
    if not kept:
        return ""
    # The marker introduces the notice; continuation lines are indented to
    # its width so the block reads as one thing.
    out = [theme.yellow(f"! {kept[0]}")]
    out.extend(theme.yellow(f"  {ln}") for ln in kept[1:])
    return "\n".join(out)


def thinking_line(text: str, *, width: int = _DEFAULT_WIDTH,
                  theme: Theme | None = None) -> str:
    theme = theme or Theme()
    text = _WS_RE.sub(" ", strip_control(text or "")).strip()
    if not text:
        return ""
    return theme.dim(f"· {truncate_middle(text, max(_MIN_WIDTH, width) - 2)}")


def denied_line(name: str, *, theme: Theme | None = None) -> str:
    theme = theme or Theme()
    name = short_tool_name(strip_control(str(name or "a tool")).strip()) or "a tool"
    return theme.red(f"⏺ {name}  refused")


# ---------------------------------------------------------------------------
# Markdown, in a stream that can never be taken back
# ---------------------------------------------------------------------------

_SGR_RESET = "\x1b[0m"
_SGR_BOLD = "\x1b[1m"
_SGR_DIM = "\x1b[2m"
_SGR_CYAN = "\x1b[36m"


class MarkdownStream:
    """Style a model's answer as it arrives, one delta at a time.

    Two hard constraints shape every decision here.

    A terminal cannot un-print. The renderer sees the answer in whatever
    chunks the provider sends — a fence marker can be split across three
    of them — and by the time the closing marker arrives the opening text
    is already on screen. So this styles only what can be DECIDED at the
    moment a character is emitted: a construct is opened on its opening
    marker and closed on its closing one, never by looking ahead.

    The consequence is stated rather than hidden: an unmatched ``**``
    styles the rest of its line, and the style is dropped at the newline.
    That is the honest failure for a stream, and it is bounded to one
    line. Repainting the block instead would mean owning the region above
    the cursor, which the transcript deliberately does not do — tool
    lines, notices and the status row all write there too.

    Second constraint: the answer on stdout is the deliverable. Nothing
    here runs when colour is off, so ``delfin-agent -p '…' > answer.txt``
    keeps producing exactly the bytes the model produced.

    Handled: fenced code blocks, ATX headings, bullet markers, ``**bold**``,
    ``` `code` ``` and pipe tables. Not handled, deliberately: links,
    nested emphasis, block quotes.

    A table is the one construct that is held back: from a line starting
    with ``|`` until the first line that does not, then drawn at once in
    aligned columns (``draw_table``). The rows of a table cannot be laid
    out before the widest cell is known, and the hold is bounded by the
    table itself. Lines that turn out not to be a table, and tables wider
    than the terminal, are written as the model wrote them.
    """

    __slots__ = ("theme", "_at_line_start", "_in_fence", "_pending",
                 "_bold_open", "_code_open", "_line_styled",
                 "_width", "_tables", "_table", "_table_cur")

    #: A marker is only recognised whole. Holding at most this many
    #: characters back is what lets a fence split across deltas still be
    #: recognised; it also bounds how long a character can be withheld
    #: from the screen, which is the cost side of the same mechanism.
    _MAX_HOLD = 3

    def __init__(self, theme: Theme | None = None, *, width=None,
                 tables: bool = True) -> None:
        """*width*: columns available to a table -- an int, a callable
        asked when a table is drawn (the terminal may have been resized),
        or None for the terminal's width at that moment."""
        self.theme = theme or Theme()
        self._at_line_start = True
        self._in_fence = False
        self._pending = ""
        self._bold_open = False
        self._code_open = False
        self._line_styled = False
        self._width = width
        self._tables = tables
        self._table: list[str] | None = None
        self._table_cur = ""

    # -- public ----------------------------------------------------------

    def feed(self, delta: str) -> str:
        """The styled form of *delta*, ready to write."""
        if not self.theme.enabled:
            return delta or ""
        if not delta:
            return ""
        self._pending += delta
        out: list[str] = []
        while self._pending:
            consumed = self._step(out)
            if not consumed:
                break
        return "".join(out)

    def flush(self) -> str:
        """Whatever is still held back, plus any style still open.

        Called when the answer ends. Without it a two-character tail that
        looked like the start of a marker would simply never be printed.
        """
        if not self.theme.enabled:
            tail, self._pending = self._pending, ""
            return tail
        out = []
        if self._table is not None:
            out.append(self._close_table())
        out.append(self._pending)
        self._pending = ""
        if self._line_styled or self._bold_open or self._code_open \
                or self._in_fence:
            out.append(_SGR_RESET)
        self._bold_open = self._code_open = False
        self._line_styled = self._in_fence = False
        return "".join(out)

    def release(self) -> str:
        """A table still held back, drawn now; "" when none is held.

        For the caller about to write something else to the same screen
        (a tool line, the wait tick): the table ended the model's text, and
        nothing that came after it may appear above it. Unlike ``flush``
        this leaves the rest of the stream state alone.
        """
        if self._table is None or not self.theme.enabled:
            return ""
        return self._close_table()

    # -- one decision ----------------------------------------------------

    def _step(self, out: list[str]) -> bool:
        """Emit what can be decided now. False when more input is needed."""
        buf = self._pending

        if self._table is not None:
            if not self._table_cur and buf[0] != "|":
                out.append(self._close_table())   # the block has ended
            else:
                nl = buf.find("\n")
                if nl < 0:
                    self._table_cur += buf
                    self._pending = ""
                    return True
                self._table.append(self._table_cur + buf[:nl])
                self._table_cur = ""
                self._pending = buf[nl + 1:]
                return True

        if self._at_line_start:
            decided = self._line_opening(out)
            if decided is None:
                return False            # need more to tell a fence apart
            if decided:
                return True
            buf = self._pending

        ch = buf[0]

        if ch == "\n":
            self._pending = buf[1:]
            # Every span this renderer opens is line-scoped, so the
            # newline is where an unmatched marker stops costing anything.
            if self._line_styled or self._bold_open or self._code_open:
                out.append(_SGR_RESET)
                self._bold_open = self._code_open = self._line_styled = False
            out.append("\n")
            self._at_line_start = True
            return True

        if self._in_fence:
            self._pending = buf[1:]
            out.append(ch)
            return True

        if buf.startswith("**"):
            self._pending = buf[2:]
            out.append(_SGR_RESET if self._bold_open else _SGR_BOLD)
            self._bold_open = not self._bold_open
            self._line_styled = self._bold_open or self._code_open
            return True
        if ch == "*" and len(buf) < 2:
            return False                # might be the first half of `**`

        if ch == "`":
            self._pending = buf[1:]
            out.append(_SGR_RESET if self._code_open else _SGR_CYAN)
            self._code_open = not self._code_open
            self._line_styled = self._bold_open or self._code_open
            return True

        self._pending = buf[1:]
        out.append(ch)
        return True

    def _line_opening(self, out: list[str]) -> bool | None:
        """Decide the start of a line. None means "hand me more input"."""
        buf = self._pending

        # A fence can arrive as "`", "``" then "`" — a decision taken on
        # the first backtick would style a whole block as inline code.
        if buf[0] == "`" and len(buf) < self._MAX_HOLD and "\n" not in buf:
            return None
        if buf.startswith("```"):
            self._pending = buf[3:]
            self._in_fence = not self._in_fence
            out.append(_SGR_DIM if self._in_fence else _SGR_RESET)
            self._at_line_start = False
            self._line_styled = self._in_fence
            return True

        if self._in_fence:
            self._at_line_start = False
            return False

        if buf[0] == "|" and self._tables:
            self._table = []
            self._table_cur = ""
            return True

        if buf[0] == "#":
            hashes = len(buf) - len(buf.lstrip("#"))
            if hashes >= len(buf) and "\n" not in buf:
                return None             # the run may continue
            if 1 <= hashes <= 6 and buf[hashes:hashes + 1] == " ":
                self._pending = buf[hashes + 1:]
                out.append(_SGR_BOLD)
                self._line_styled = True
                self._at_line_start = False
                return True

        if buf[0] in "-*+":
            if len(buf) < 2 and "\n" not in buf:
                return None
            if buf[1:2] == " ":
                # The glyph, not the punctuation: a list marker is the one
                # thing a reader scans for, and `-` is also a minus sign.
                self._pending = buf[2:]
                out.append(f"{_SGR_DIM}•{_SGR_RESET} ")
                self._at_line_start = False
                return True

        self._at_line_start = False
        return False

    # -- tables -----------------------------------------------------------

    def _table_width(self) -> int:
        w = self._width
        if callable(w):
            try:
                w = w()
            except Exception:
                w = None
        return int(w) if w else terminal_width()

    def _close_table(self) -> str:
        """The held block, drawn as a table or written as it came."""
        complete = not self._table_cur
        lines = list(self._table or [])
        if self._table_cur:
            lines.append(self._table_cur)
        self._table, self._table_cur = None, ""
        tail = "\n" if complete else ""
        drawn = draw_table(lines, self._table_width())
        if drawn is not None:
            return drawn + tail
        plain = MarkdownStream(self.theme, width=self._width, tables=False)
        return plain.feed("\n".join(lines) + tail) + plain.flush()


def display_width(text: str) -> int:
    """Terminal columns *text* occupies: wide characters (most emoji, CJK)
    take two, combining and format characters none."""
    n = 0
    for ch in text:
        if unicodedata.combining(ch) or unicodedata.category(ch) in (
                "Mn", "Me", "Cf"):
            continue
        n += 2 if unicodedata.east_asian_width(ch) in ("W", "F") else 1
    return n


_CELL_MARKUP = re.compile(r"`([^`]+)`|\*\*(.+?)\*\*|\\\|")


def _cell(text: str) -> tuple[str, int]:
    """A cell's styled form and its visible width: code spans cyan, strong
    bold, ``\\|`` a plain pipe; the markers themselves are not printed."""
    out, visible, pos = [], [], 0
    for m in _CELL_MARKUP.finditer(text):
        out.append(text[pos:m.start()])
        visible.append(text[pos:m.start()])
        if m.group(1) is not None:
            out.append(_SGR_CYAN + m.group(1) + _SGR_RESET)
            visible.append(m.group(1))
        elif m.group(2) is not None:
            out.append(_SGR_BOLD + m.group(2) + _SGR_RESET)
            visible.append(m.group(2))
        else:
            out.append("|")
            visible.append("|")
        pos = m.end()
    out.append(text[pos:])
    visible.append(text[pos:])
    return "".join(out), display_width("".join(visible))


def draw_table(lines: list[str], width: int) -> str | None:
    """A pipe table as aligned columns, or None.

    Input: the table's source lines (header, alignment row, body) and the
    columns available. Output: the rows separated by ``│`` with a ``─┼─``
    rule under a bold header, no trailing newline. None when the lines are
    not a table, or when the table would be wider than *width* -- wrapping
    cells inside a stream that cannot repaint would make an unreadable
    grid, and the source of a table is still a table to read.
    """
    if len(lines) < 2:
        return None
    aligns = _md_table.alignment(lines[0], lines[1])
    if aligns is None:
        return None
    header = _md_table.split_row(lines[0])
    rows = [_md_table.split_row(ln) for ln in lines[2:]]
    header, rows, aligns = _md_table.normalise(header, rows, aligns)
    grid = [[_cell(c) for c in header]] + [[_cell(c) for c in r]
                                            for r in rows]
    ncols = len(header)
    widths = [max(row[c][1] for row in grid) for c in range(ncols)]
    total = 1 + sum(widths) + 3 * (ncols - 1)
    if total > width:
        return None

    def pad(cell: tuple[str, int], col: int) -> str:
        text, w = cell
        gap = widths[col] - w
        if aligns[col] == "r":
            return " " * gap + text
        if aligns[col] == "c":
            return " " * (gap // 2) + text + " " * (gap - gap // 2)
        return text + " " * gap

    sep = f"{_SGR_DIM}│{_SGR_RESET}"
    out = []
    for k, row in enumerate(grid):
        cells = [pad(cell, c) for c, cell in enumerate(row)]
        if k == 0:
            cells = [_SGR_BOLD + c + _SGR_RESET for c in cells]
        out.append(" " + f" {sep} ".join(cells))
        if k == 0:
            rule = "┼".join("─" * (w + 2) for w in widths[:-1])
            rule = (rule + "┼" if ncols > 1 else "") + "─" * (widths[-1] + 1)
            out.append(_SGR_DIM + rule + _SGR_RESET)
    return "\n".join(out)
