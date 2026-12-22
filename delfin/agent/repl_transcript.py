"""What happened during a turn, and the two streams it is written to.

``RenderItem`` is one event on its way from the worker to the screen, and
``Transcript`` owns both streams and the cursor column. ``TurnResult`` is the
turn's conclusion as a program reads it.

Out of ``repl.py`` unchanged: the three definitions below are the verbatim
bodies that were there, and ``repl`` re-exports them as the same objects. The
split exists because ``repl.py`` had grown to 5269 lines around a 3734-line
class, and this group -- the types -- is what the rest of it depends on and
depends on least. Nothing here imports ``repl``; the direction is
``repl`` -> ``repl_transcript``, and the import-time cycle ratchet depends on
that direction.

Stream discipline is the class's, not this module's: **stdout is the answer,
stderr is everything else.** The markdown, the theme and the width all come
from :mod:`delfin.agent.repl_render`, which decides what a line says; this
module decides when it is written and to which stream.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field
from typing import Any

from . import repl_render as rr

@dataclass(frozen=True)
class RenderItem:
    """One thing that happened, on its way from the worker to the screen."""

    kind: str                      # text|thinking|tool_use|tool_result
                                   # |notice|denied|error|done
    text: str = ""
    name: str = ""
    data: dict | None = None
    # Kept on a result because apply_patch returns only a success object;
    # the actual diff lives in the matching call's input.  Carrying it
    # here lets the renderer show what changed without reading the file a
    # second time or guessing from the current worktree.
    tool_input: dict | None = None


class Transcript:
    """Owns both streams and the cursor column.

    The column tracking is not decoration. The model streams
    ``"Let me check the tests"`` with no trailing newline and then calls a
    tool; without closing the line first, the tool line is appended to the
    middle of the sentence and the transcript stops being readable exactly
    when it matters most.
    """

    def __init__(self, out=None, err=None, *, theme: rr.Theme | None = None,
                 show_tools: bool = True, show_thinking: bool = False,
                 width: int | None = None, color: str = "auto") -> None:
        self.out = out if out is not None else sys.stdout
        self.err = err if err is not None else sys.stderr
        self.theme = theme if theme is not None else rr.theme_for(self.err)
        self.show_tools = show_tools
        self.show_thinking = show_thinking
        # A fixed width or a live one. Read once, a terminal resized after
        # launch went on truncating to the size it had at startup — every
        # tool line and every status row cut at the wrong column for the
        # rest of the session. The fixed form stays available because the
        # tests need a stable width to assert against.
        self._fixed_width = int(width) if width else 0
        self._width_cache = self._fixed_width or rr.terminal_width()
        # A SECOND colour decision, taken about stdout. The theme above
        # is about stderr, where the chrome goes; the answer goes to
        # stdout, and the two streams are redirected independently. Asking
        # stderr about stdout is how `delfin-agent -p "..." > answer.txt`
        # in a terminal would end up writing escape codes into the file.
        self._answer_theme = rr.theme_for(self.out, color)
        # A table is laid out against the width at the moment it is drawn.
        self._markdown = rr.MarkdownStream(
            self._answer_theme, width=lambda: self.width)
        # stdout and stderr normally name the same terminal.  Remember
        # that fact explicitly: while an answer is streaming the turn UI
        # is painted on stderr, then the next answer delta continues on
        # stdout.  A redirected stdout is a different surface and must
        # never influence where the stderr cursor is restored.
        self._shared_terminal = self._streams_share_terminal(
            self.out, self.err)
        self._screen_answer_open = False
        self._screen_answer_column = 0
        # Two flags, because one had to answer two different questions and
        # got one of them wrong. `_out_open` is about the FILE: stdout ends
        # mid-line and needs closing before the process exits.
        # `_break_pending` is about the SCREEN: the next chrome line needs a
        # visual break first, and only the first one does. Sharing a flag
        # meant the first tool line cleared it and stdout was left without
        # its final newline.
        self._out_open = False
        self._break_pending = False
        # A transient line (the wait tick) is on screen and the next
        # write must erase it first. `_transient_said` is the pipe case:
        # with no cursor to move, the tick is said once and then dropped
        # rather than repeated for every tick of the round.
        self._transient_open = False
        self._transient_said = False

    @property
    def width(self) -> int:
        return self._fixed_width or self._width_cache

    @width.setter
    def width(self, value: int) -> None:
        """Assigning a width PINS it, which is what assigning one meant
        before this became a property. Callers that set it are saying
        "this is the width", not "start following the terminal from
        here", and a resize must not undo that."""
        self._fixed_width = int(value or 0)

    def refresh_width(self) -> int:
        """Re-ask the terminal. Called from the resize handler."""
        if not self._fixed_width:
            self._width_cache = rr.terminal_width()
        return self.width

    # -- primitives ------------------------------------------------------
    def answer(self, delta: str) -> None:
        """Answer text. The only thing that ever reaches stdout.

        The line-open flags follow the MODEL's text, never the styled
        form: an SGR reset is not a newline, and a delta that ends in one
        would otherwise be read as a closed line and let the status row
        repaint over the sentence being written.
        """
        if not delta:
            return
        self._clear_transient()
        rendered = self._markdown.feed(delta)
        self.out.write(rendered)
        self._flush(self.out)
        self._track_screen_answer(rendered)
        self._out_open = not delta.endswith("\n")
        self._break_pending = self._out_open

    def _release_held_answer(self) -> None:
        """Write a table the markdown stream is still holding.

        Called before anything else reaches the screen: a held table ends
        the model's text, and a tool line written first would stand above
        the table it came after."""
        held = self._markdown.release()
        if held:
            self._clear_transient()
            self.out.write(held)
            self._flush(self.out)
            self._track_screen_answer(held)

    def _err_is_tty(self) -> bool:
        try:
            return bool(self.err.isatty())
        except Exception:
            return False

    def _clear_transient(self) -> None:
        """Erase the wait tick before anything else is written.

        Left standing, the next chrome line or answer byte would start
        halfway along "waiting for the model ... 240s"."""
        if self._transient_open:
            self.err.write("\r\x1b[K")
            self._flush(self.err)
            self._transient_open = False

    def transient(self, line: str) -> None:
        """A progress line that the next one replaces.

        The wait tick: the endpoint has not sent a byte yet, and the
        producer repeats the line every tenth of the request deadline
        (capped at ten seconds), so a round stalling to the default 600 s
        deadline produces sixty of them. As chrome that was sixty rows of
        one sentence; here it is one row, rewritten.

        Written to stderr like all chrome, for the same reason: a
        redirected stdout must capture the model's bytes and nothing
        else. With stderr redirected too there is no cursor to move, so
        the tick is said once as ordinary chrome and the rest are
        dropped -- a log needs to record that the endpoint went quiet,
        not to record it sixty times.
        """
        if not line:
            return
        self._release_held_answer()
        if not self._err_is_tty():
            if not self._transient_said:
                self._transient_said = True
                self.chrome(line)
            return
        if self._break_pending:
            self.err.write("\n")
            self._break_pending = False
            if self._shared_terminal:
                self._screen_answer_open = False
                self._screen_answer_column = 0
        self.err.write("\r\x1b[K" + line)
        self._flush(self.err)
        self._transient_open = True
        if self._shared_terminal:
            self._screen_answer_open = False
            self._screen_answer_column = 0

    def chrome(self, line: str) -> None:
        """Everything that is not the answer, on stderr, on its own line.

        The break that closes a half-written answer line is written to
        STDERR, not stdout. Both streams share one cursor when they share a
        terminal, so the visual effect is identical — but a newline on
        stdout would land inside the answer, and `delfin-agent -p "..." >
        answer.txt` would capture a line break that the model never wrote.
        Redirecting stderr alone costs the visual break and keeps the
        answer exact, which is the right way round.
        """
        if not line:
            return
        self._clear_transient()
        self._release_held_answer()
        if self._break_pending:
            self.err.write("\n")
            self._break_pending = False
            if self._shared_terminal:
                self._screen_answer_open = False
                self._screen_answer_column = 0
        self.err.write(line + "\n")
        self._flush(self.err)
        if self._shared_terminal:
            # Chrome always owns complete lines.  The logical stdout
            # answer may still be open (and must stay exact in a pipe),
            # but visually the next answer byte starts on a fresh row.
            self._screen_answer_open = False
            self._screen_answer_column = 0

    def finish(self) -> None:
        """Close the answer stream, so a redirected stdout ends in a newline."""
        self._clear_transient()
        tail = self._markdown.flush()
        if tail:
            # Held-back bytes and any style still open. Without this a
            # two-character tail that looked like the start of a marker
            # would never be printed at all.
            self.out.write(tail)
            self._flush(self.out)
            self._track_screen_answer(tail)
        if self._out_open:
            self.out.write("\n")
            self._flush(self.out)
            self._track_screen_answer("\n")
            self._out_open = False
            self._break_pending = False

    @property
    def answer_open(self) -> bool:
        """True while the logical stdout answer ends mid-line.

        This is the file/output contract.  ``screen_answer_open`` is the
        separate cursor contract used by the live terminal composer.
        """
        return self._out_open

    @property
    def screen_answer_open(self) -> bool:
        """Whether the shared terminal cursor is after answer text.

        This differs deliberately from :attr:`answer_open`.  A chrome
        line may visually break a partial answer while stdout must remain
        byte-for-byte contiguous for redirection.  The bottom composer
        cares about the former; output correctness cares about the latter.
        """
        return self._shared_terminal and self._screen_answer_open

    @property
    def screen_answer_column(self) -> int:
        return self._screen_answer_column if self.screen_answer_open else 0

    @staticmethod
    def _streams_share_terminal(out, err) -> bool:
        try:
            if not (out.isatty() and err.isatty()):
                return False
        except Exception:
            return False
        try:
            import os
            return os.fstat(out.fileno()).st_rdev == os.fstat(err.fileno()).st_rdev
        except Exception:
            # String-backed model terminals used by tests have no fd.  If
            # both claim to be TTYs they model the ordinary shared screen.
            return True

    def _track_screen_answer(self, rendered: str) -> None:
        """Track the physical column reached by styled answer bytes.

        ANSI styling costs no columns; wide and combining characters do.
        Only the column is needed: the live composer is drawn immediately
        below the answer cursor and can therefore return with one relative
        move, even if painting it made the terminal scroll.
        """
        if not self._shared_terminal or not rendered:
            return
        from .repl_box import char_width

        width = max(2, int(self.width or 80))
        clean = rr.strip_control(rendered)
        for ch in clean:
            if ch == "\n":
                self._screen_answer_column = 0
                self._screen_answer_open = False
                continue
            if ch == "\r":
                self._screen_answer_column = 0
                continue
            if ch == "\t":
                step = 8 - (self._screen_answer_column % 8)
            else:
                step = char_width(ch)
            self._screen_answer_column = (
                self._screen_answer_column + step) % width
            self._screen_answer_open = True

    @staticmethod
    def _flush(stream) -> None:
        try:
            stream.flush()
        except Exception:
            pass

    # -- dispatch --------------------------------------------------------
    def render(self, item: RenderItem) -> None:
        kind = item.kind
        if kind == "text":
            self.answer(item.text)
        elif kind == "notice":
            self.chrome(rr.notice_line(item.text, theme=self.theme))
        elif kind == "wait":
            # Progress, not a line of the record: the tick replaces the
            # one before it instead of adding a row.
            self.transient(rr.notice_line(item.text, theme=self.theme))
        elif kind == "thinking":
            if self.show_thinking:
                self.chrome(rr.thinking_line(
                    item.text, width=self.width, theme=self.theme))
        elif kind == "tool_use":
            if self.show_tools:
                self.chrome(rr.tool_headline(
                    item.name, item.text, width=self.width, theme=self.theme))
        elif kind == "tool_result":
            if self.show_tools:
                self.chrome(rr.tool_result_line(
                    item.name, item.text, meta=item.data,
                    tool_input=item.tool_input,
                    width=self.width, theme=self.theme))
        elif kind == "denied":
            self.chrome(rr.denied_line(item.name, theme=self.theme))
        elif kind == "error":
            self.chrome(self.theme.red(f"[error] {item.text}"))


@dataclass
class TurnResult:
    text: str = ""
    tool_calls: list[dict] = field(default_factory=list)
    input_tokens: int = 0
    output_tokens: int = 0
    error: str = ""
    schema_version: int = 1
    stop_reason: str = "done"
    denials: list[dict] = field(default_factory=list)
    files_changed: list[str] = field(default_factory=list)
    model_switches: list[dict] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "text": self.text,
            "tool_calls": self.tool_calls,
            "input_tokens": self.input_tokens,
            "output_tokens": self.output_tokens,
            "error": self.error,
            "schema_version": self.schema_version,
            "stop_reason": self.stop_reason,
            "denials": self.denials,
            "files_changed": self.files_changed,
            "model_switches": self.model_switches,
        }
