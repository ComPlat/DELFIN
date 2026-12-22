"""Approvals for the CLI agent: one keypress at a terminal.

The dashboard asks in a panel; a terminal has no panel. This module is the
attended half of the CLI: the command is shown whole, a write shows its
diff, and one keypress answers — [y] allow, [n] deny, [s] allow every
further call of this tool for the rest of the session.

**The contract is the dashboard broker's.** ``callback(tool_name, args,
preview) -> bool`` is a bound method on purpose — the permission gate reads
``__self__.last_timed_out`` to tell an expired window from a refusal
(see delfin/agent/terminal_confirm.py, module docstring). Wrapping it in a
lambda destroys that distinction and the gate records timeouts as denials.

**Expiry is absence, not refusal.** When the countdown runs out the answer
line says the window expired and no answer arrived; ``last_timed_out`` is
set so the gate does NOT count it as a denial, and the model may ask again.

**Nothing that looks like a credential is echoed.** Preview and argument
values whose key or name smells like a secret are masked before rendering,
so a token never lands on a shared screen or a scrollback.
"""

from __future__ import annotations

import json
import re
import select
import sys
import threading
import time
from typing import Any, TextIO

from . import repl_render as rr

__all__ = ["Confirm"]

# Tools whose preview is a diff-shaped write; shown as a diff block.
_WRITE_TOOLS = frozenset({
    "write_file", "edit_file", "multi_edit", "apply_patch", "notebook_edit",
    "edit_sheet", "create_docx", "create_pdf", "fill_pdf_form",
    "fill_docx_template", "fill_series",
})

# A key or filename that matches this is a credential until proven otherwise.
# ``auth`` is a word of its own (``Authorization``, ``GITHUB_AUTH``,
# ``basic_auth``, ``x-auth-token``, ``--auth``), not a part of one: as a
# bare substring it matched ``Co-Authored-By`` and ``--author``, and every
# commit command was shown as "<redacted: looks like a credential>".
_CRED_KEY = re.compile(
    r"(?i)(api[_-]?key|token|secret|password|passwd|credential|"
    r"(?<![a-z])auth(?:orization|[_-]?(?:token|key))?(?![a-z])|"
    r"\.env|\.pem|\.key|\.netrc|cookie|session[_-]?id)")

# Lines that make a preview "a diff" rather than prose — write tools get the
# preview rendered verbatim under a "diff:" heading; see _WRITE_TOOLS.


#: `NAME=value`, `--flag value`, `"value"` after a credential-looking key.
#: The VALUE is what must not be shown; the shape of the command is what
#: the person is deciding about.
#: Only the shapes where the value is unambiguous: NAME=value and
#: --flag value. A header like `Authorization: Bearer sk-…` is NOT one of
#: them -- the value is the rest of the line, and a pattern that guessed
#: at it masked the word "Bearer" and left the secret standing (caught by
#: probe, 2026-09-18). Those fall through to the whole-line redaction.
_CRED_ASSIGNMENT = re.compile(
    r"(?i)((?:api[_-]?key|token|secret|password|passwd|credential)"
    r"[\w.-]*\s*=\s*|--(?:api[_-]?key|token|secret|password)[= ]\s*)"
    # The value ends where the SHELL ends a word (space, TAB, newline or an
    # operator), not at every character Python calls whitespace: masked on
    # the raw line, a CR, NBSP or U+3000 inside the value stopped the mask
    # and the rest of the secret was shown (second review of w253).
    r"(['\"]?)([^ \t\n'\";|&]+)\2")


def redact(value: str) -> str:
    """Mask a credential VALUE, keeping the command that carries it.

    Redaction is shown, not silent. It is also as narrow as it can be:
    an approval prompt that prints "<redacted>" for the whole line asks
    the person to approve something they can no longer read, which is
    the opposite of what a confirmation is for. So
    ``export TOKEN=sk-live-1234 && curl x`` becomes
    ``export TOKEN=<redacted> && curl x`` -- the decision stays possible,
    the secret still never reaches the screen.

    A value that carries no recognisable assignment (a bare secret, a
    path to a key file) is withheld whole: there is nothing to keep.
    """
    if not value:
        return value
    masked, hits = _CRED_ASSIGNMENT.subn(r"\1<redacted>", value)
    if hits:
        return masked
    if _CRED_KEY.search(value):
        return "<redacted: looks like a credential>"
    return value


def redact_args(args: dict) -> str:
    """Render the arguments whole, masking credential-looking values."""
    safe: dict[str, Any] = {}
    for key, val in (args or {}).items():
        if _CRED_KEY.search(str(key)):
            safe[str(key)] = "<redacted>"
        elif isinstance(val, str):
            safe[str(key)] = redact(val)
        else:
            safe[str(key)] = val
    try:
        return json.dumps(safe, ensure_ascii=False, indent=2, sort_keys=True,
                          default=str)
    except (TypeError, ValueError):
        return repr(safe)


def redact_preview(preview: str) -> str:
    """The approval body as the person must see it: credentials masked,
    every character that is not visibly itself escaped, every line kept.

    It is :func:`command_lines` joined, so this text and every surface that
    draws rows cannot disagree. The mask runs on the raw line, BEFORE the
    escaping (``repl_render.visible_command``): masking the escaped text
    read a TAB as part of a credential's value and hid the command after it.
    """
    return "\n".join(command_lines(str(preview or "")))


def command_lines(preview: str, *, max_lines: int = 0, width: int = 0,
                  more: str = "more lines") -> list[str]:
    """The rows an approval surface draws for the raw *preview*.

    :func:`redact` as the mask of ``repl_render.visible_command``: masked
    on the raw line, then escaped, then cut with a count. ``max_lines`` /
    ``width`` 0 means no cut. A surface that receives text this already
    rendered (the service's approval payload) cuts it with
    ``repl_render.cut_lines`` instead -- rendering it twice shows a
    different command.
    """
    return rr.visible_command(preview, max_lines=max_lines, width=width,
                              more=more, mask=redact)


def command_row(preview: str, *, width: int = 0) -> str:
    """The raw *preview* as ONE row: :func:`command_lines`' rendering with
    each line break spelled ``\\n`` (``repl_render.one_row``), cut with a
    count past ``width``.

    For a place with one line to give -- a dialog's subtitle, an HTML
    ``<code>`` -- where a line break would draw as a space and
    ``true`` + LF + ``git stash pop`` would read as one command.
    """
    return rr.one_row(preview, width=width, mask=redact)


def _inline_args(args: dict) -> str:
    """One-line argument rendering with the same redaction as the JSON form.

    The value is ESCAPED before it is joined (``repl_render.visible_escapes``)
    and not only redacted: the frame prints this line above the body, and a
    live carriage return in an argument jumped the cursor back to column 0 and
    overwrote the line being read. The body already escapes its text, so this
    is the same contract for the line above it.
    """
    parts = []
    for key, val in (args or {}).items():
        if _CRED_KEY.search(str(key)):
            continue
        if isinstance(val, str):
            # ONE row: a newline in an argument would start a row outside
            # the frame, so the break is spelled (repl_render.one_row).
            parts.append(f"{key}={rr.one_row(val, mask=redact)}")
        else:
            # repr already spells a newline or a TAB as an escape; only
            # what repr leaves raw (a printable zero-width character) is
            # escaped, so its own backslashes are not doubled.
            parts.append(f"{key}={rr.visible_escapes(repr(val), literal=True)}")
    return " ".join(parts) or "{}"


class Confirm:
    """Terminal approvals with the broker's contract.

    ``callback`` is the permission-gate binding and MUST stay a bound
    method: the gate reads ``last_timed_out`` off its ``__self__``.
    """

    def __init__(self, *, timeout_s: float = 0.0,
                 stdin: TextIO | None = None,
                 stdout: TextIO | None = None,
                 clock: Any = None,
                 key_source: Any = None) -> None:
        # ``key_source(deadline) -> "y" | "n" | "s" | None`` stands in for
        # the terminal. Without it the single-keypress branch could only
        # run against a real tty, so the tests reached the line-read
        # fallback and the branch people actually use was never
        # exercised -- said so by the session that wrote it.
        self._key_source = key_source
        self.timeout_s = float(timeout_s or 0.0)
        self.last_timed_out = False
        self.aborted = False
        self._stdin = stdin if stdin is not None else sys.stdin
        self._stdout = stdout if stdout is not None else sys.stdout
        self._clock = clock or time.monotonic
        self._lock = threading.Lock()
        # Tool names allowed for the rest of this session.
        self._session_allowed: set[str] = set()

    # -- the gate binding ---------------------------------------------------
    def callback(self, tool_name: str, args: dict, preview: str) -> bool:
        """Bound on purpose: the gate reads last_timed_out off __self__."""
        tool = str(tool_name or "")
        with self._lock:
            if self.aborted:
                self.last_timed_out = False
                return False
            if tool in self._session_allowed:
                self.last_timed_out = False
                return True

        self._render(tool, args, preview)
        answer = self._read_answer()
        if answer is None:  # window expired: absence, not a refusal
            with self._lock:
                self.last_timed_out = True
            self._say("⏳ approval window expired — no answer received "
                      "(this was not a refusal; ask again if needed)")
            return False

        with self._lock:
            self.last_timed_out = False
        if answer == "y":
            return True
        if answer == "s":
            with self._lock:
                self._session_allowed.add(tool)
            self._say(f"✓ {tool or 'this tool'} allowed for the rest of "
                      "this session")
            return True
        return False

    def abort_all(self) -> None:
        """Deny everything in flight and everything that arrives after."""
        with self._lock:
            self.aborted = True

    # -- rendering ----------------------------------------------------------
    def _render(self, tool: str, args: dict, preview: str) -> None:
        name = rr.short_tool_name(tool) or tool or "?"
        body = redact_preview(preview)
        lines = [f"┌─ {name}"]
        if tool in _WRITE_TOOLS:
            lines.append("│  command:")
            # A JSON dump spells its own escapes: only what it leaves raw
            # (ensure_ascii=False keeps a bidi override) is named, and it is
            # split on line feeds only -- a raw U+2028 in a value is not a
            # row of the dump.
            for ln in redact_args(args).split("\n"):
                lines.append("│    " + rr.cut_line(
                    rr.visible_escapes(ln, literal=True), 96))
            if body.strip():
                lines.append("│  diff:")
                lines.extend(self._diff_lines(body))
        else:
            lines.append("│  command: " + rr.cut_line(_inline_args(args), 96))
            body_lines = body.splitlines()
            for ln in body_lines[:24]:
                lines.append("│  " + rr.cut_line(ln, 96))
            # A cut is said, never silent: what is not shown is counted.
            if len(body_lines) > 24:
                lines.append(f"│  … {len(body_lines) - 24} more lines")
        keys = ("[y] allow   [n] deny   [s] allow for this session"
                + (f"   ({int(self.timeout_s)}s)" if self.timeout_s else ""))
        lines.append("└─ " + keys)
        self._say("\n".join(lines))

    @staticmethod
    def _diff_lines(body: str, max_lines: int = 40) -> list[str]:
        # ``body`` is redact_preview's text, rendered once already.
        rows = body.splitlines()
        shown = rows[:max_lines]
        out = []
        for ln in shown:
            out.append("│    " + ln)
        hidden = max(0, len(rows) - max_lines)
        if hidden:
            out.append(f"│    … {hidden} more diff lines")
        return out

    def _say(self, text: str) -> None:
        try:
            self._stdout.write(text + "\n")
            self._stdout.flush()
        except Exception:
            pass

    # -- input ---------------------------------------------------------------
    def _read_answer(self) -> str | None:
        """One keypress where possible, a line read as the fallback.

        Returns 'y' | 'n' | 's', or None when the window expired.
        """
        deadline = (self._clock() + self.timeout_s
                    if self.timeout_s > 0 else None)
        if self._key_source is not None:
            return self._keypress_loop(deadline, self._key_source)
        try:
            fileno = self._stdin.fileno()
            use_select = True
        except (AttributeError, OSError, ValueError):
            fileno, use_select = None, False  # e.g. a fake stdin

        if not use_select:
            # No fileno (tests, pipes): read one line, honour the deadline
            # only if the caller supplied a clock we can consult — a line
            # read blocks, so absence is reported by the expiry check after.
            return self._read_line(deadline)

        # A real terminal: single keypress, countdown in the status line.
        import termios
        import tty
        try:
            old = termios.tcgetattr(fileno)
        except termios.error:
            return self._read_line(deadline)
        try:
            tty.setcbreak(fileno)
            while True:
                remaining = (deadline - self._clock()
                             if deadline is not None else None)
                if remaining is not None and remaining <= 0:
                    return None
                wait = remaining if remaining is not None else 1.0
                ready, _, _ = select.select([fileno], [], [], min(wait, 1.0))
                if deadline is not None:
                    self._say(f"\r  … {max(0, int(deadline - self._clock()))}s"
                              " left (y / n / s)")
                if not ready:
                    continue
                ch = self._stdin.read(1)
                if ch in ("y", "n", "s"):
                    return ch
                # Anything else (including Enter) is ignored — the choice
                # is exactly these three keys, shown in the footer.
        finally:
            try:
                termios.tcsetattr(fileno, termios.TCSADRAIN, old)
            except termios.error:
                pass

    def _keypress_loop(self, deadline, keys) -> str | None:
        """The single-key branch, over a source that can be supplied.

        The terminal path builds its own source; a test hands one in.
        Same loop either way, so what is tested is what runs.
        """
        while True:
            if deadline is not None and self._clock() >= deadline:
                return None
            if deadline is not None:
                self._say(f"\r  … {max(0, int(deadline - self._clock()))}s"
                          " left (y / n / s)")
            ch = keys(deadline)
            if ch is None:
                if deadline is not None and self._clock() >= deadline:
                    return None
                continue
            if ch in ("y", "n", "s"):
                return ch
            # Anything else (including Enter) is ignored -- the choice is
            # exactly these three keys, shown in the footer.

    def _read_line(self, deadline: float | None) -> str | None:
        """Fallback: read a whole line, first character decides.

        A line read blocks, so the deadline is checked before reading:
        a window already expired never reaches for the keyboard.
        """
        if deadline is not None and deadline - self._clock() <= 0:
            return None
        line = (self._stdin.readline() or "").strip().lower()
        if not line:
            return None  # EOF: absence, not a refusal
        if line[0] in ("y", "n", "s"):
            return line[0]
        return "n"  # an answer that is none of the three is a refusal


#: The names these helpers had while they lived only in this module.
_redact = redact
_redact_args = redact_args
_redact_preview = redact_preview
