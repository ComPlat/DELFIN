"""The commands a shell on a line reads from its standard input.

Input: a command line. Output: :func:`stdin_scripts`, the texts an
interpreter on the line receives as DATA on stdin and runs as commands --
``sh <<< 'x'``, ``echo 'x' | bash``, ``printf 'x' | sh -s``,
``echo 'x' | xargs -I{} sh -c '{}'`` -- so the deny rule can judge each of
them as the command it is. A here-document read by a shell is found by the
heredoc reader (``api_client._shell_read_heredoc_bodies``); this module
covers the other two ways a command becomes a shell's stdin: a here-string
and a pipe.

The walk is ``shell_words``' own: :func:`shell_words._scan_expansions`
takes substitutions and here-document bodies out, the segment walk
(:data:`shell_words.SHELL_ARGV`) cuts the pipelines, :func:`shell_words.
_words_of` reads the words and :func:`shell_words._past_command_head` steps
over the launchers. Nothing here walks quotes itself.

What a stage writes is approximated towards refusal: ``echo`` and
``printf`` write their words (escapes decoded as well as kept), any other
stage is taken to pass on what it read (its here-string, else the pipe), and a
word built by a command substitution stands for what that substitution
writes. Over-reading can only refuse a line that pipes a denied command's
text into a shell; a line that feeds a shell nothing denied is unchanged.
A stdlib-only leaf beside ``shell_words``: it imports no agent client.
"""

from __future__ import annotations

import os
import re

from .shell_words import (SHELL_ARGV, SUBSTITUTED, _MAX_NESTING,
                          _SCAN_BUDGET, _SHELL_PROGRAMS, _Unread,
                          _ansi_c_text, _past_command_head, _REDIRECTION,
                          _scan_expansions, _scan_segments_ops, _words_of)

__all__ = ["stdin_scripts"]

#: The shells whose stdin is their script when no ``-c`` and no script file
#: is given (``eval``, ``source`` and ``.`` read no stdin by themselves).
_STDIN_SHELLS = _SHELL_PROGRAMS - {"eval", "source", ".", "busybox"}
#: A script operand that names the shell's own stdin.
_STDIN_NAMES = frozenset({"-", "/dev/stdin", "/dev/fd/0", "/proc/self/fd/0"})
#: Shell options that take the next word as their value.
_SHELL_VALUE_OPTS = frozenset({"-o", "+o", "-O", "+O", "--rcfile",
                               "--init-file"})
#: Interpreters that take a program text after a flag, read when xargs
#: puts its items into that text; the version suffix is dropped first.
_CODE_FLAG = {"python": "-c", "perl": "-e", "ruby": "-e", "node": "-e"}
_INTERPRETER = re.compile(r"[\d.]+$")


def _shell_mode(words: list) -> "tuple[str, str | None]":
    """``("stdin", None)`` when the shell *words* runs its stdin,
    ``("c", body)`` for ``-c`` (body None when no word follows), else
    ``("file", None)``. ``ssh`` always hands its stdin to a shell."""
    if words[0] == "ssh":
        return "stdin", None
    i = 1
    while i < len(words):
        w = words[i]
        if w == "--":
            i += 1
            break
        if w in _SHELL_VALUE_OPTS:
            i += 2
            continue
        if w[:1] in "-+" and len(w) > 1 and not w.startswith("--"):
            if "c" in w[1:]:
                return "c", words[i + 1] if i + 1 < len(words) else None
            if "s" in w[1:]:
                return "stdin", None
        elif not w.startswith("--"):
            break
        i += 1
    operand = words[i] if i < len(words) else None
    if operand is None or operand in _STDIN_NAMES:
        return "stdin", None
    return "file", None


def _xargs_items(words: list, data: str) -> "tuple[list, str | None]":
    """The items xargs (options in *words*) reads from *data*, and its
    replace string (``-I R``, ``-iR``, ``--replace[=R]``) or None."""
    repl, sep = None, None
    for k, w in enumerate(words):
        if w == "-I" and k + 1 < len(words):
            repl = words[k + 1]
        elif w.startswith("-I") and len(w) > 2:
            repl = w[2:]
        elif w.startswith(("-i", "--replace")):
            repl = w.partition("=")[2] if "=" in w else (w[2:] or "{}")
            repl = repl if not w.startswith("--replace") or "=" in w else "{}"
        elif w in ("-0", "--null"):
            sep = "\0"
        elif w == "-d" and k + 1 < len(words):
            sep = _ansi_c_text(words[k + 1])
    items = data.split(sep) if sep else data.splitlines()
    return [x for x in items if x.strip()], repl


def _stage(seg: str):
    """``(words, wrappers, launch, herestrings)`` of one pipeline stage: the
    program's words past its head, the launchers stepped over, the words
    before the program, and each here-string's text."""
    words, here, k = [], [], 0
    raw = _words_of(seg)
    while k < len(raw):
        w = raw[k]
        left, mark, right = w.partition("<<<")
        if mark:
            if left and not re.fullmatch(r"\d*", left):
                words.append(left)
            if not right and k + 1 < len(raw):
                k, right = k + 1, raw[k + 1]
            here.append(right)
        elif _REDIRECTION.match(w):
            k += 0 if _REDIRECTION.match(w).group(2) else 1
        else:
            words.append(w)
        k += 1
    found = _past_command_head(words)
    if not found:
        return [], (), words, here
    prog, wrappers = found
    return prog, wrappers, words[:len(words) - len(prog)], here


#: Stands in a stage's output for what the line's command substitutions
#: write, expanded once per text (see :func:`_read`): copying every
#: substitution's output into every stage made a line of ``echo $(x) |``
#: stages cost the square of its length.
_SUBS = object()
#: A ``printf`` conversion, replaced by the next argument.
_PRINTF_SPEC = re.compile(r"%[-+ #0-9.]*[a-zA-Z]")


def _variants(words: list, join: str) -> list:
    """What a command that writes *words* joined by *join* writes: as
    written, with escapes decoded (``echo -e``, ``$'...'``, which shlex
    reads as a ``$`` and the escapes), and :data:`_SUBS` when a command
    substitution built one of them."""
    decoded = [_ansi_c_text(w[1:] if w.startswith("$") else w) for w in words]
    out = [join.join(words), join.join(decoded)]
    if any(SUBSTITUTED in w for w in words):
        out.append(_SUBS)
    return out


def _printf(words: list) -> list:
    """What ``printf FORMAT ARG...`` writes: the format with each conversion
    filled from the arguments, and every word on a line of its own."""
    if not words:
        return []
    args = iter(words[1:])
    fmt = _ansi_c_text(words[0])
    filled = _PRINTF_SPEC.sub(lambda m: next(args, ""), fmt.replace("%%", "%"))
    return [filled] + _variants(words, "\n")


def _read(text: str, state: dict, depth: int) -> list:
    """Add the stdin scripts of *text* to ``state["out"]``; answer what its
    last pipeline writes, as texts."""
    state["budget"] -= len(text)
    if state["budget"] < 0 or depth > _MAX_NESTING:
        raise _Unread("the line's bodies exceed the stdin reader's budget")
    outer, runs, _docs, _ = _scan_expansions(text)
    subs = [t for r in runs for t in _read(r, state, depth + 1)]
    unsent = [True]

    def expand(texts: list) -> list:
        out = [t for t in texts if t is not _SUBS]
        if unsent[0] and any(t is _SUBS for t in texts):
            unsent[0] = False
            out.extend(subs)
        return out

    written: list = []
    feed: list = []
    for seg, op in _scan_segments_ops(outer, SHELL_ARGV):
        prog, wrappers, launch, here = _stage(seg)
        # A here-string replaces what the pipe hands the stage.
        fed = [t for h in here for t in _variants([h], "")] or feed
        name = os.path.basename(prog[0]) if prog else ""
        if name == "busybox" and len(prog) > 1:
            prog, name = prog[1:], os.path.basename(prog[1])
        if name in _STDIN_SHELLS:
            mode, body = _shell_mode([name] + prog[1:])
            if "xargs" in wrappers and mode == "c":
                for data in expand(fed):
                    items, repl = _xargs_items(launch, data)
                    if body is None or "$" in body:
                        state["out"].extend(items)
                    elif repl and repl in body:
                        state["out"].extend(body.replace(repl, x) for x in items)
            elif mode == "stdin":
                state["out"].extend(expand(fed))
        elif "xargs" in wrappers and _CODE_FLAG.get(_INTERPRETER.sub("", name)):
            # ``xargs -I{} python3 -c "os.system('{}')"``: each item, put
            # into the program text, is a text the deny rule reads whole.
            flag = _CODE_FLAG[_INTERPRETER.sub("", name)]
            body = next((prog[k + 1] for k in range(1, len(prog) - 1)
                         if prog[k] == flag), None)
            for data in expand(fed) if body else ():
                items, repl = _xargs_items(launch, data)
                if repl and repl in body:
                    state["out"].extend(body.replace(repl, x) for x in items)
        if name == "echo":
            args = [w for w in prog[1:] if not re.fullmatch(r"-[neE]+", w)]
            written = _variants(args, " ")
        elif name == "printf":
            written = _printf(prog[1:])
        else:
            written = fed
        feed = written if op.strip() in ("|", "|&") else []
    # What the text writes reaches its caller's words once, not per stage.
    unsent[0] = True
    return expand(written)


def stdin_scripts(text: str) -> list:
    """The texts a shell on *text* reads from its stdin as commands (see the
    module docstring); the whole line when the reader gives it up. It gives
    up where the quote-aware reader does (``_SCAN_BUDGET``, ``_MAX_NESTING``),
    and the bash gate refuses such a line (``shell_words._reader_gave_up``)."""
    text = text or ""
    if "<<<" not in text and "|" not in text:
        return []
    state = {"out": [], "budget": _SCAN_BUDGET * len(text) + 4096}
    try:
        _read(text, state, 0)
    except Exception:  # noqa: BLE001 -- any failure to read: fail closed
        return [text]
    return [s for s in dict.fromkeys(state["out"]) if s.strip()]
