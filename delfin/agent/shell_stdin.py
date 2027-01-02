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
import shlex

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
    ``("file", None)``. ``ssh`` always counts as running its stdin: what
    the remote side does with it (a login shell, ``bash``, ``exec sh``,
    ``cat | sh``) is not read here, so the reader fails closed."""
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


def _fill(word: str, fills) -> str:
    """*word* with each :data:`SUBSTITUTED` in it replaced by the next text
    of *fills* (an iterator), or kept when *fills* is None or runs out."""
    if fills is None or SUBSTITUTED not in word:
        return word
    parts = word.split(SUBSTITUTED)
    return parts[0] + "".join(next(fills, SUBSTITUTED) + p for p in parts[1:])


def _tokens(seg: str) -> list:
    """*seg* as shlex words, with every UNQUOTED ``<``, ``<<<`` a token of
    its own (``bash<<<'x'`` is ``bash``, ``<<<``, ``x``); a ``<<<`` inside a
    quoted word (``sh -c 'sh <<< "$1"'``) stays in that word. shlex's own
    reading of quotes, as :func:`shell_words._words_of` uses it, whose
    white-space fallback serves a segment shlex cannot read."""
    try:
        lex = shlex.shlex(seg, posix=True, punctuation_chars="<")
        lex.whitespace_split = True
        lex.commenters = ""
        return list(lex)
    except ValueError:
        return _words_of(seg)


def _stage(seg: str, fills=None):
    """``(words, wrappers, launch, herestrings, raw)`` of one pipeline stage:
    the program's words past its head, the launchers stepped over, the words
    before the program, each here-string's text, and every word as written
    (a quoted ``'>f'`` is a redirection only to the first reading, and is
    text to ``echo``). *fills* puts what each substitution writes in its
    place (:func:`_fill`)."""
    words, here, k = [], [], 0
    raw = [_fill(w, fills) for w in _tokens(seg)]
    while k < len(raw):
        w = raw[k]
        nxt = raw[k + 1] if k + 1 < len(raw) else None
        if w == "<<<":
            if nxt is not None:
                here.append(nxt)
                k += 1
        elif re.fullmatch(r"\d+", w) and nxt is not None and nxt.startswith("<"):
            pass                        # the descriptor of ``0<<<x``, ``0< f``
        elif _REDIRECTION.match(w):
            k += 0 if _REDIRECTION.match(w).group(2) else 1
        else:
            words.append(w)
        k += 1
    found = _past_command_head(words)
    if not found:
        return [], (), words, here, raw
    prog, wrappers = found
    return prog, wrappers, words[:len(words) - len(prog)], here, raw


#: One redirection word at the end of a segment (``2>/dev/null``, ``>&2``,
#: ``> f``, ``&>> log``).
_TRAILING_REDIRECT = re.compile(r"\s(?:\d*|&)(?:>>?|<|>&|<&|>\|)\s*[^\s()]+$")


def _grouping(seg: str) -> "tuple[str, int, int]":
    """*seg* without the subshell and brace-group marks around it, and how
    many groups it opens and closes: ``( echo x ) | sh``, ``{ echo x; } |
    bash`` and ``echo x | (sh)`` hand the group's output on, or its input in."""
    text, opens, closes = seg.strip(), 0, 0
    while text.startswith("(") or text == "{" or text.startswith(
            ("{ ", "{\t", "{\n")):
        text, opens = text[1:].lstrip(), opens + 1
    # ``{ ...; } 2>/dev/null`` and ``( ... ) >&2``: a redirection after the
    # closer belongs to the group, not to its last command.
    while True:
        m = _TRAILING_REDIRECT.search(text)
        if not m or not text[:m.start()].rstrip().endswith((")", "}")):
            break
        text = text[:m.start()].rstrip()
    while (text.endswith(")") and not text.endswith("\\)")) or text == "}" \
            or text.endswith((" }", "\t}", ";}")):
        text, closes = text[:-1].rstrip(), closes + 1
    return text, opens, closes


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


def _charge(state: dict, n: int) -> None:
    """Take *n* characters from the reader's budget; past it, give up."""
    state["budget"] -= n
    if state["budget"] < 0:
        raise _Unread("the line's scripts exceed the stdin reader's budget")


#: A positional parameter in a shell body (``$1``, ``${12}``, ``$@``,
#: ``"$*"``, ``$0``), with the quotes around it when it stands alone in them.
_POSITIONAL = r"\$(?:\{(?:[@*]|\d+)\}|[@*0-9])"
_POSITIONAL_RE = re.compile(_POSITIONAL)
_POSITIONAL_QUOTED_RE = re.compile(r"([\"']?)" + _POSITIONAL + r"\1")


def _xargs_scripts(state: dict, launch: list, body, texts: list,
                   shell: bool) -> None:
    """The scripts xargs (its options in *launch*) builds from *texts* for a
    program text *body*: each item in place of the replace string and, for
    a shell, in place of every positional parameter (``"$@"``, ``$1``,
    ``${1}``, ``$*``, ``$0``), once with the quotes around it kept and once
    without, so ``bash -c "$1"``, ``echo "$1" | sh`` and ``"$@"`` are read
    as the command the item makes. A shell with no body runs the item
    itself. Every script is charged to the budget: a replace string used
    many times over many items made a 15 kB line build 27 MB."""
    for data in texts:
        items, repl = _xargs_items(launch, data)
        for item in items:
            if shell and body is None:
                state["out"].append(item)
                continue
            if not body:
                continue
            # Each script is charged BEFORE it is built: its size is known
            # from the count of places the item fills.
            filled = None
            if repl and repl in body:
                _charge(state, len(body) + body.count(repl)
                        * max(0, len(item) - len(repl)))
                filled = body.replace(repl, item)
                state["out"].append(filled)
            base = filled if filled is not None else body
            if shell and _POSITIONAL_RE.search(base):
                places = len(_POSITIONAL_RE.findall(base))
                for pattern in (_POSITIONAL_RE, _POSITIONAL_QUOTED_RE):
                    _charge(state, len(base) + places * len(item))
                    state["out"].append(pattern.sub(lambda _m: item, base))


def _read(text: str, state: dict, depth: int) -> list:
    """Add the stdin scripts of *text* to ``state["out"]``; answer what its
    last pipeline writes, as texts."""
    _charge(state, len(text))
    if depth > _MAX_NESTING:
        raise _Unread("command substitutions nest too deep")
    outer, runs, _docs, _ = _scan_expansions(text)
    outs = [_read(r, state, depth + 1) for r in runs]
    subs = [t for o in outs for t in o]
    # Each substitution's output in its own place (``"$(echo git) stash
    # pop"``) when the placeholders and the bodies pair up one to one; an
    # unquoted here-document body adds bodies with no placeholder, and then
    # every word built by a substitution stands for all of them (_SUBS).
    fills = ([o[0] if o else SUBSTITUTED for o in outs]
             if len(outs) == outer.count(SUBSTITUTED) else None)
    taken = 0
    unsent = [True]

    def expand(texts: list) -> list:
        out = [t for t in texts if t is not _SUBS]
        if unsent[0] and any(t is _SUBS for t in texts):
            unsent[0] = False
            out.extend(subs)
        return out

    written: list = []
    feed: list = []
    level, grouped = 0, []
    for seg, op in _scan_segments_ops(outer, SHELL_ARGV):
        seg, opens, closes = _grouping(seg)
        mine = None
        if fills is not None:
            count = seg.count(SUBSTITUTED)
            mine, taken = iter(fills[taken:taken + count]), taken + count
        prog, wrappers, launch, here, raw = _stage(seg, mine)
        # A here-string replaces what the pipe hands the stage, but a quoted
        # ``'<<<'`` argument reads the same to shlex: both are judged.
        fed = [t for h in here for t in _variants([h], "")] + feed
        name = os.path.basename(prog[0]) if prog else ""
        if name == "busybox" and len(prog) > 1:
            prog, name = prog[1:], os.path.basename(prog[1])
        if name in _STDIN_SHELLS:
            mode, body = _shell_mode([name] + prog[1:])
            if "xargs" in wrappers and mode == "c":
                _xargs_scripts(state, launch, body, expand(fed), True)
            elif mode == "stdin":
                state["out"].extend(expand(fed))
        elif "xargs" in wrappers and _CODE_FLAG.get(_INTERPRETER.sub("", name)):
            # ``xargs -I{} python3 -c "os.system('{}')"``: each item, put
            # into the program text, is a text the deny rule reads whole.
            flag = _CODE_FLAG[_INTERPRETER.sub("", name)]
            body = next((prog[k + 1] for k in range(1, len(prog) - 1)
                         if prog[k] == flag), None)
            _xargs_scripts(state, launch, body, expand(fed), False)
        if name in ("echo", "printf"):
            # The words as the program reads them, and every word as written:
            # a quoted ``'>f'`` or ``'<<<x'`` is text to echo, not a
            # redirection the first reading stepped over.
            at = next((j for j, w in enumerate(raw)
                       if os.path.basename(w) == name), len(raw))
            if name == "echo":
                flags = re.compile(r"-[neE]+")
                written = [t for ws in (prog[1:], raw[at + 1:])
                           for t in _variants([w for w in ws
                                               if not flags.fullmatch(w)], " ")]
            else:
                written = _printf(prog[1:]) + _printf(raw[at + 1:])
        else:
            written = fed
        if level + opens > 0:
            grouped.extend(written)
        level += opens - closes
        if opens or closes:
            if level <= 0:
                written, grouped, level = grouped, [], 0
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
