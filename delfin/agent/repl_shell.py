"""`!cmd` and the multi-line reader, for every surface that has them.

``shell_escape`` and ``shell_escape_result`` run a command through the agent's
OWN gate -- the same deny-list, secret scan, auto-allow list and approval a
model's bash call goes through -- and hand back the answer as lines (the
terminal) or as fields (the dashboard, which renders the streams itself).
``read_block`` and ``read_block_wakeable`` turn several typed lines into one
message, and ``_fit_to_width``/``_is_a_note`` are the two text rules the
terminal paths apply to what a person typed.

Out of ``repl.py`` unchanged: the definitions below are the verbatim bodies
that were there, and ``repl`` re-exports them as the same objects.

Two notes about the move, because both are invisible:

**One global is read, and it is ``repl``'s.** ``shell_escape`` returns
``TerminalAgent._shell_lines(out)`` -- the terminal's own reader of a gated
shell result, which stays on the class because it is the terminal's formatting
rule (the dashboard's equivalent is ``repl_render._shell_output``).
``TerminalAgent`` is therefore resolved through the module at CALL time, so
this module can be imported before ``repl`` has defined it and the import-time
cycle stays one-way.

**One name is patched by tests, and the patch still lands on ``repl``.**
``read_block_wakeable`` is patched there, and it still bites: its caller,
``TerminalAgent.run``, stayed in ``repl.py`` and resolves the name as a
``repl`` global, so the attribute the test replaces is the one the code reads.
A patch reaches the code that resolves the name -- not the object the name
points at -- which is why nothing had to be rewired here.

Nothing here imports ``repl`` at import time: the direction is
``repl`` -> ``repl_shell``, and the import-time cycle ratchet depends on it.
"""

from __future__ import annotations

from typing import Callable

from . import repl_render as rr

_BLOCK_FENCE = '"""'


def _read_block_tail(read_line: Callable[[str], str], first: str, *,
                     cont: str = "… ") -> str:
    """What follows the first line of a read_block message.

    Both read_block and read_block_wakeable share this so there is ONE
    source of truth for the continuation grammar: a bare \"\"\" line opens
    and closes a block, and a line ending in a backslash continues onto the
    next. ``first`` is the line already read (by a blocking read for
    read_block, or by the wake-aware first read for read_block_wakeable).
    """
    if first.strip() == _BLOCK_FENCE:
        lines: list[str] = []
        while True:
            line = read_line(cont)
            if line.strip() == _BLOCK_FENCE:
                break
            lines.append(line)
        return "\n".join(lines)

    parts = [first]
    while parts[-1].endswith("\\"):
        parts[-1] = parts[-1][:-1]
        parts.append(read_line(cont))
    return "".join(parts) if len(parts) > 1 else parts[0]


def read_block(read_line: Callable[[str], str], *, prompt: str = "> ",
               cont: str = "… ") -> str:
    """One message, which may span several lines.

    Two forms, both deterministic and both testable without a terminal: a
    line ending in a backslash continues onto the next, and a line that is
    exactly \"\"\" opens a block that ends at the next one.

    Bracketed paste is the real fix for a multi-line paste becoming N
    separate turns, and it needs raw mode — so it arrives with the key
    layer, and the fence is what the help text points at until then.
    """
    return _read_block_tail(read_line, read_line(prompt), cont=cont)


def read_block_wakeable(read_line: Callable[[str], str],
                        wake: Callable[[], str], *,
                        ready: Callable[[], bool],
                        prompt: str = "> ", cont: str = "… ",
                        tick: float = 0.25) -> tuple[str, bool]:
    """Idle-capable read_block for the readline (non-raw terminal) path.

    readline's read blocks on ``input()`` with no wake timer, so an idle
    session on that path never saw an incoming session_message until a key
    was pressed (wave-12 finding 3; the raw path already wakes via
    read_boxed). This variant polls the terminal with ``ready`` (True when a
    key is already waiting); while nothing is typed it calls ``wake`` — the
    caller's throttled message check, e.g. repl._wake_text — and returns a
    non-empty wake result as the NEXT PROMPT without ever blocking on a key.
    Returns ``(text, from_wake)``; ``from_wake`` is True exactly when the
    prompt came from ``wake`` rather than a typed first line. Only the FIRST
    line is wake-aware; the continuation tail reads through ``read_line`` as
    before. ``tick`` is the idle sleep between polls (tests pass 0).
    """
    import time as _time
    while True:
        try:
            if ready():
                first = read_line(prompt)
                return _read_block_tail(read_line, first, cont=cont), False
        except (EOFError, KeyboardInterrupt):
            raise
        woke = wake()
        if woke:
            return woke, True
        _time.sleep(tick)


def _is_a_note(text: str) -> bool:
    """True when ``text`` is a "#" note rather than a pasted document.

    The check used to be ``startswith("#")`` against the whole
    submission, and a brief pasted into a terminal arrives as ONE
    submission. A task beginning "# Gemeinsamer Teil" therefore went
    into the memory store instead of to the model -- done to five
    sessions at once on 2026-09-20, each of which printed a line about
    remembering and then sat at an empty prompt with its assignment
    gone.

    A note is one line. A document has more than one, and that is the
    whole distinction: "#" plus a few words is still a note, because
    guessing otherwise would take the feature away from the people who
    use it.
    """
    body = str(text or "")
    if not body.startswith("#"):
        return False
    if not body[1:].strip():
        return False                       # a lone "#" says nothing
    return len([ln for ln in body.strip().splitlines() if ln.strip()]) == 1


def _fit_to_width(text: str, width: int) -> str:
    """*text* cut to *width* display columns, never folded.

    Measured in columns rather than characters: the spinner and the
    notices carry emoji, and one of those is two columns wide. Counting
    characters let a line that "fit" wrap anyway, which is the fault this
    exists to stop.
    """
    from .repl_box import string_width

    if width <= 0:
        return ""
    # UI strings may carry trusted SGR colour.  It occupies no terminal
    # columns; counting its bytes both shortens a line unnecessarily and
    # can cut an escape sequence in half.  Keep styling when the visible
    # text fits, and fall back to safe plain text when truncation is needed.
    visible = rr.strip_control(text)
    if string_width(visible) <= width:
        return text
    cut = visible
    while cut and string_width(cut) > max(1, width - 1):
        cut = cut[:-1]
    return cut + "…"


def shell_escape(engine, command: str) -> list[str]:
    """`!cmd` for any surface: through the agent's gate, lines for a person.

    Input: the engine and the command after the `!`. Output: the lines to
    show. Semantics: identical to the terminal's `_shell_out` -- the same
    deny-list, secret scan, auto-allow list and approval the model's own
    bash calls go through, because a shell escape that skipped them would
    let someone do from the agent's prompt exactly what the agent may not.

    Extracted so the dashboard runs the same code: it had no `!` at all
    (goal 5 of the 2026-10-08 brief), and a second implementation would be
    a second place for the gate to be forgotten. Never raises.
    """
    command = str(command or "").strip()
    if not command:
        return []
    executor = getattr(engine, "run_gated_bash", None)
    if not callable(executor):
        return ["! is not available on this backend — it runs through the "
                "same gate the agent uses, and this one has none"]
    try:
        out = executor(command)
    except Exception as exc:
        return [f"[error] {exc}"]
    # Resolved at CALL time through the module, not bound at import: the
    # reader stays a TerminalAgent method because it is the terminal's
    # formatting rule, and repl defines the class after importing this
    # module. Binding it here would either need an import back into repl or
    # freeze a None.
    from . import repl as _repl
    return _repl.TerminalAgent._shell_lines(out)


def shell_escape_result(engine, command: str) -> dict:
    """`!cmd` through the agent's gate, as fields rather than lines.

    Input: the engine and the command after the `!`. Output: a dict with
    ``command``, ``stdout``, ``stderr`` (escape sequences and C0 controls
    removed, tabs and newlines kept), ``exit_code`` (None when nothing
    ran), ``refused`` (the gate's reason, "" when it let the command
    through) and ``error`` ("" or why nothing could run). Never raises.

    The same executor call as shell_escape, so the same gate. For a
    surface that renders the streams itself -- the dashboard puts them
    in preformatted blocks -- where shell_escape's lines would have to be
    parsed back apart, and its 200-line cap is the terminal's choice.

    stdout and stderr arrive on separate pipes, so their interleaving is
    not recoverable here; each keeps its own order. Merging them with
    2>&1 would change the command the user approved.
    """
    command = str(command or "").strip()
    run = {"command": command, "stdout": "", "stderr": "",
           "exit_code": None, "refused": "", "error": ""}
    if not command:
        return run
    executor = getattr(engine, "run_gated_bash", None)
    if not callable(executor):
        run["error"] = ("! is not available on this backend — it runs "
                        "through the same gate the agent uses, and this one "
                        "has none")
        return run
    try:
        out = executor(command)
    except Exception as exc:
        run["error"] = str(exc)
        return run
    import json

    text = str(out or "")
    try:
        payload = json.loads(text)
    except (TypeError, ValueError):
        payload = None
    if not isinstance(payload, dict):
        run["stdout"] = rr.strip_control(text)
        return run
    if payload.get("error"):
        run["refused"] = str(payload["error"])
        return run
    run["stdout"] = rr.strip_control(str(payload.get("stdout", "") or ""))
    run["stderr"] = rr.strip_control(str(payload.get("stderr", "") or ""))
    code = payload.get("exit_code")
    run["exit_code"] = code if isinstance(code, int) else None
    return run
