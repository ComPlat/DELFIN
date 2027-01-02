"""Shell-word parsing helpers, moved out of api_client.py so that the
callers that only need to read a command line (approval_guard, kit_settings,
irreversible, reversibility, auto_guard, engine, cluster_tools,
workspace_selfservice, unrestorable) no longer pull the 39k-line core module
into their import graph.

Pure text parsing over stdlib only (re, os, shlex); imports nothing else from
delfin.agent. api_client re-exports every name below, so no importer changed.
"""

from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass


def _shell_segments(cmd: str) -> list[str]:
    """``cmd`` split at ``;``, ``&``, ``|`` and newlines OUTSIDE quotes.

    Splitting inside quotes cut `sh -c "a; b"` into pieces with a stray
    quote each, and the stray quote then became part of a "path".

    A lone ``&`` separates here and the ``&`` of a ``2>&1`` / ``&>file``
    redirect does not: that redirect is one word, not a pipe. No here-document
    is consumed -- this reader never looked for one -- and the segments come
    back verbatim, with emptiness judged on the stripped form.
    """
    return [seg for seg, _ in _shell_segments_ops(cmd)]


def _shell_segments_ops(cmd: str) -> list:
    """``(segment, operator after it)`` for each of :func:`_shell_segments`:
    ``;``, ``&``, ``&&``, ``|``, ``||``, ``|&``, a newline, or "" at the end.

    The walk is :func:`_scan_segments_ops` under :data:`SHELL_ARGV`. Operators
    with only white space between them are ONE operator of the segment before
    (``|&``, ``;\n``), because the empty piece between them is dropped."""
    return _scan_segments_ops(cmd, SHELL_ARGV)


_SHELL_BODY_RE = re.compile(
    r"(?:\b(?:sh|bash|zsh|dash|ksh)\s+(?:-\w+\s+)*-[A-Za-z]*c\s+|\beval\s+)"
    r"(['\"])(.*?)\1", re.DOTALL)



def _with_shell_bodies(cmd: str) -> str:
    """``cmd`` plus every command line it hands to a shell as a string."""
    parts = [cmd or ""]
    for m in _SHELL_BODY_RE.finditer(cmd or ""):
        parts.append(m.group(2))
    return "\n".join(parts)



_GH_SEGMENT_SPLIT_RE = re.compile(r"\|\||&&|[;\n|&()`]")



_COMMAND_WRAPPERS = frozenset({"sudo", "command", "exec", "env", "nohup",
                               "time", "nice", "stdbuf", "timeout",
                               "xargs", "eval"})



#: Commands that run the rest of their argument list as a command, with the
#: options of each that take a separate value (``patch_targets._unwrap`` and
#: ``_command_words`` both step over such an option together with its value).
_WRAPPER_VALUE_OPTS: dict[str, frozenset] = {
    "env": frozenset({"-u", "--unset", "-C", "--chdir", "-S",
                      "--split-string"}),
    "command": frozenset(),
    "builtin": frozenset(),
    "exec": frozenset({"-a"}),
    "nice": frozenset({"-n", "--adjustment"}),
    "nohup": frozenset(),
    "time": frozenset({"-f", "--format", "-o", "--output"}),
    "timeout": frozenset({"-s", "--signal", "-k", "--kill-after"}),
    "stdbuf": frozenset({"-i", "-o", "-e", "--input", "--output",
                         "--error"}),
    "ionice": frozenset({"-c", "--class", "-n", "--classdata", "-p",
                         "-P", "-u"}),
    "chrt": frozenset(),
    "taskset": frozenset(),
    "sudo": frozenset({"-u", "--user", "-g", "--group", "-h", "--host",
                       "-p", "--prompt", "-C", "--close-from", "-r",
                       "--role", "-t", "--type", "-U", "--other-user",
                       "-T", "--command-timeout", "-D", "--chdir"}),
    "doas": frozenset({"-u", "-C"}),
    # GNU xargs' -i, -e and -l take their value attached or not at all
    # (``-i{}``): a separate word after them is the command.
    "xargs": frozenset({"-a", "--arg-file", "-d", "--delimiter", "-E",
                        "-I", "-L", "-n", "--max-args",
                        "-P", "--max-procs", "-s", "--max-chars"}),
}


#: Every launcher the head walk steps over: the wrappers above, each
#: command of :data:`_WRAPPER_VALUE_OPTS` (``ionice -c3 gh ...``, ``chrt``,
#: ``taskset``, as ``patch_targets`` reads them) and ``setsid``, each of which
#: execs the rest of its words.
_HEAD_WRAPPERS = _COMMAND_WRAPPERS | frozenset(_WRAPPER_VALUE_OPTS) | {"setsid"}

#: Launchers with a word of their own before the command, after their
#: options: taskset's mask or CPU list (``taskset 0x3``, ``taskset -c 0-3``).
_HEAD_POSITIONALS = {"taskset": 1}


_GH_OPTS_WITH_VALUE = frozenset({"--hostname", "--repo", "-R"})



#: What a command substitution (``$(...)`` or a backtick pair) leaves in the
#: word it stood in, once its body is read as a command of its own. The shell
#: decides that text at run time, so a reader must not take the word for a
#: literal: :func:`_is_dynamic_word` says so.
SUBSTITUTED = "`...`"

#: Shell reserved words that come before a command without being its program
#: (``{ git branch x; }``, ``if git ...; then``, ``! git ...``).
_RESERVED_HEADS = frozenset({"{", "}", "!", "if", "then", "else", "elif",
                             "do", "while", "until"})


#: Programs that run a here-document's body as shell commands
#: (``bash <<EOF``, ``cat <<EOF | sh``).
_SHELL_PROGRAMS = frozenset({"sh", "bash", "rbash", "zsh", "dash", "ksh",
                             "ksh93", "mksh", "lksh", "ash", "yash", "posh",
                             "fish", "csh", "tcsh", "ssh", "busybox", "eval",
                             "source", "."})


#: How deep command substitutions may nest in the quote-aware reader. Deeper
#: text is not read by it (:class:`_Unread`), and the line split alone reads
#: the line (:func:`_command_words_wrapped`).
_MAX_NESTING = 64

#: The quote-aware reader's work, in characters scanned per character of the
#: command line, before it gives the line up to the line split: every body
#: is read again as text of its own, and nested here-documents that never
#: end made that quadratic (``cat <<A`` repeated: 105 s at 40 KB).
_SCAN_BUDGET = 8


class _Unread(Exception):
    """The quote-aware reader gave a line up (nesting, work budget)."""


def _ansi_c_text(body: str) -> str:
    """The text bash makes of the body of a ``$'...'`` word (``E\\x41`` is
    ``EA``); left as written when it does not decode."""
    import codecs
    try:
        return codecs.decode(body, "unicode_escape")
    except Exception:  # noqa: BLE001 -- read as written
        return body


def _heredoc_delimiter(text: str, i: int):
    """``(tag, quoted, tabs, end)`` for the ``<<`` or ``<<-`` at *i*, or
    None: the delimiter is the shell word after it, read as the shell reads
    it -- any run of characters up to a blank or an operator, quotes and
    backslashes removed, quoted when any of them was there (``<<\\EOF``,
    ``<<'E F'``, ``<<E"OF"``, ``<<$'EOF'``, ``<<E@F``). Inside ``"..."`` a
    backslash escapes only ``$ ` " \\``; a ``$'...'`` part is decoded
    (``<<$'E\\x41'`` ends at ``EA``, measured with bash 5.2). A quote that
    does not close gives None."""
    n = len(text)
    j = i + 2
    tabs = text.startswith("-", j)
    j += 1 if tabs else 0
    while j < n and text[j] in " \t":
        j += 1
    tag: list[str] = []
    quoted = False
    while j < n and text[j] not in " \t\n;&|<>()":
        ch = text[j]
        if ch == "\\":
            tag.append(text[j + 1:j + 2])
            quoted = True
            j += 2
            continue
        if ch == "$" and text[j + 1:j + 2] == "'":
            k = j + 2
            while k < n and text[k] != "'":
                k += 2 if text[k] == "\\" else 1
            if k >= n:
                return None
            tag.append(_ansi_c_text(text[j + 2:k]))
            quoted = True
            j = k + 1
            continue
        if ch == "$" and text[j + 1:j + 2] == '"':
            j += 1
            continue
        if ch == "'":
            close = text.find(ch, j + 1)
            if close == -1:
                return None
            tag.append(text[j + 1:close])
            quoted = True
            j = close + 1
            continue
        if ch == '"':
            k = j + 1
            while k < n and text[k] != '"':
                if text[k] == "\\" and text[k + 1:k + 2] in ('$', '`', '"',
                                                              "\\"):
                    k += 1
                tag.append(text[k])
                k += 1
            if k >= n:
                return None
            quoted = True
            j = k + 1
            continue
        tag.append(ch)
        j += 1
    word = "".join(tag)
    if not word:
        return None
    return word, quoted, tabs, j


def _arithmetic_end(text: str, i: int) -> int:
    """Just past the ``))`` that closes the ``((`` at *i*, or the ``]`` that
    closes the ``$[`` there, on the same line; *i* when there is none. bash
    reads ``((...))`` as arithmetic when its parentheses close as ``))``,
    and as two subshells when the first closes alone (``((cd x); ...)``)."""
    opening, closing = ("[", "]") if text.startswith("$[", i) else ("(", ")")
    depth = 0
    for j in range(i + 2, len(text)):
        ch = text[j]
        if ch == "\n":
            break
        if ch == opening:
            depth += 1
        elif ch == closing and depth:
            depth -= 1
        elif ch == closing:
            if closing == "]":
                return j + 1
            return j + 2 if text.startswith("))", j) else i
    return i


def _heredoc_close(text: str, pos: int, tag: str, quoted: bool,
                   tabs: bool) -> "tuple[int, int] | None":
    """``(start, stop)`` of the delimiter line of the here-document whose
    body starts at *pos* -- where that line starts and just past it -- or
    None when no line closes the body. Every reader of a body ends it here.

    bash ends the body at a line that IS the delimiter (``<<-``: leading
    tabs removed), a blank or a CR around it part of the line. In an
    unquoted body it first joins a line that ends in an unescaped
    backslash with the next (``EO\\`` newline ``F`` ends ``<<EOF``);
    in a quoted one it joins nothing (measured with bash 5.2)."""
    joined, first = "", None
    for start, line in _lines_from(text, pos):
        piece = line.lstrip("\t") if tabs else line
        first = start if first is None else first
        if not quoted and (len(piece) - len(piece.rstrip("\\"))) % 2:
            joined += piece[:-1]
            continue
        if joined + piece == tag:
            return first, start + len(line)
        joined, first = "", None
    return None


def _heredoc_body(text: str, pos: int, tag: str, quoted: bool,
                  tabs: bool) -> tuple[str, int]:
    """``(body, stop)`` for the here-document whose body starts at *pos*:
    its lines as written, and the offset just past its delimiter line (the
    end of *text* when no line closes it; :func:`_heredoc_close`)."""
    close = _heredoc_close(text, pos, tag, quoted, tabs)
    if close is None:
        return text[pos:].removesuffix("\n"), len(text)
    return text[pos:max(pos, close[0] - 1)], close[1]


def _scan_expansions(text: str, i: int = 0, *, closing: bool = False,
                     body: bool = False,
                     nesting: int = 0) -> tuple[str, list, list, int]:
    """``(outer, runs, docs, end)`` for *text* read from *i*.

    ``outer`` is the text with every command substitution the shell runs
    (``$(...)``, a backtick pair) replaced by :data:`SUBSTITUTED` and every
    here-document body taken out; ``runs`` are the substitution bodies, the
    commands the shell runs to build a word (also those inside an unquoted
    here-document body); ``docs`` are the here-document bodies as
    ``(body, quoted)``. ``end`` is where the read stopped: with *closing*,
    just past the ``)`` that closes a ``$(`` whose body starts at *i*.
    *body* reads *text* as an unquoted here-document body: no quote opens,
    a substitution still runs.

    A substitution runs outside quotes and inside ``"..."``, never inside
    ``'...'``, ``$'...'``, a comment or after a backslash, and its body is
    read in a context of its own (``"$(cat <<'EOF' ... it's ... EOF)"``).
    The segment walk (:func:`_scan_segments_ops`) does not model that
    nesting, so this is the reader of what runs INSIDE a word; the walk
    then splits the outer text into commands. A ``$(`` that never closes
    takes the rest of the text as its body (fail closed). Nesting deeper
    than :data:`_MAX_NESTING` raises :class:`_Unread`."""
    if nesting > _MAX_NESTING:
        raise _Unread("command substitutions nest too deep")
    out: list[str] = []
    runs: list[str] = []
    docs: list[tuple[str, bool]] = []
    pending: list[tuple[str, bool, bool]] = []
    quote: "str | None" = '"' if body else None
    depth, n = 1, len(text)
    # Where an arithmetic ``((...))`` or ``$[...]`` ends: a ``<<`` before
    # that is a shift, not a here-document (``((x=1<<2))`` took the rest of
    # the line for a body, read as data).
    arith = 0
    while i < n:
        ch = text[i]
        if ch == "\\" and quote not in ("'", _ANSI_C):
            # A backslash-newline is removed before words are split: the
            # line goes on (``g\\`` newline ``it`` is ``git``).
            if text[i + 1:i + 2] != "\n":
                out.append(text[i:i + 2])
            i += 2
            continue
        if quote in ("'", _ANSI_C):
            out.append(ch)
            if ch == "'":
                quote = None
            i += 1
            continue
        if text.startswith("$(", i):
            end = _scan_expansions(text, i + 2, closing=True,
                                   nesting=nesting + 1)[3]
            closed = text[end - 1:end] == ")" and end > i + 2
            runs.append(text[i + 2:end - 1] if closed else text[i + 2:])
            out.append(SUBSTITUTED)
            i = end
            continue
        if ch == "`":
            close = i + 1
            while close < n and text[close] != "`":
                close += 2 if text[close] == "\\" else 1
            runs.append(text[i + 1:close])
            out.append(SUBSTITUTED)
            i = close + 1
            continue
        if quote == '"':
            if ch == '"' and not body:
                quote = None
            out.append(ch)
            i += 1
            continue
        if ch == "#" and (i == 0 or text[i - 1] in " \t\n;&|()<>"):
            nl = text.find("\n", i)
            nl = n if nl == -1 else nl
            out.append(text[i:nl])      # a comment: nothing in it runs
            i = nl
            continue
        if text.startswith(_ANSI_C, i):
            quote = _ANSI_C
            out.append(_ANSI_C)
            i += 2
            continue
        if i >= arith and (text.startswith("$[", i) or (
                text.startswith("((", i) and text[i - 1:i] != "$")):
            arith = _arithmetic_end(text, i)
        if ch in "'\"":
            quote = ch
        elif closing and ch == "(":
            depth += 1
        elif closing and ch == ")":
            depth -= 1
            if depth == 0:
                return "".join(out), runs, docs, i + 1
        elif ch == "<" and text.startswith("<<<", i) and i >= arith:
            # A here-string is one operator: read from its second ``<``, it
            # was a here-document named after the string (``sh <<< 'x'``
            # lost the string and every line after it into a body).
            out.append("<<<")
            i += 3
            continue
        elif ch == "<" and text.startswith("<<", i) and i >= arith:
            start = _heredoc_delimiter(text, i)
            if start:
                tag, quoted, tabs, i = start
                pending.append((tag, quoted, tabs))
                out.append(" ")
                continue
        elif ch == "\n" and pending:
            # Each pending here-document's body follows this line, in order.
            out.append(ch)
            i += 1
            for tag, quoted, tabs in pending:
                doc, stop = _heredoc_body(text, i, tag, quoted, tabs)
                docs.append((doc, quoted))
                if not quoted:
                    runs.extend(_scan_expansions(doc, body=True,
                                                 nesting=nesting)[1])
                i = stop
            pending = []
            continue
        out.append(ch)
        i += 1
    return "".join(out), runs, docs, n


def _is_dynamic_word(word: str, *, glob: bool = False) -> bool:
    """Does the shell decide *word* at run time -- a parameter (``$x``,
    ``${x}``), a command substitution (:data:`SUBSTITUTED`) and, with
    *glob*, a pattern it expands against file names (``gi?``)?"""
    w = word or ""
    return ("$" in w or "`" in w
            or (glob and any(c in w for c in "*?[")))


def _simple_command(part: str, data: bool = False):
    """``(words, wrappers)`` for one simple command's text, or None: see
    :func:`_past_command_head`. A part that does not parse is split on white
    space."""
    try:
        words = shlex.split(part)
    except ValueError:
        words = part.split()
    return _past_command_head(words, data)


def _past_command_head(words: list, data: bool = False):
    """``(words, wrappers)`` for one simple command's words, or None: leading
    assignments, reserved words, redirections and wrappers stepped over,
    the program as its base name. Every reader of a command's program steps
    over its head here, through :func:`_simple_command`."""
    wrappers: list[str] = []
    while words:
        head = words[0]
        if os.path.basename(head) in _HEAD_WRAPPERS:
            # The wrapper's options, each with the SEPARATE value it takes
            # (``env -u FOO``, ``timeout -s KILL``, ``xargs -I {}``):
            # dropped one word at a time, the value became the program.
            name = os.path.basename(head)
            wrappers.append(name)
            takes = _WRAPPER_VALUE_OPTS.get(name, frozenset())
            words = words[1:]
            while words and words[0].startswith("-") and words[0] != "-":
                opt = words[0]
                words = words[1:]
                if opt == "--":
                    break
                if opt in takes and words:
                    words = words[1:]
            words = words[_HEAD_POSITIONALS.get(name, 0):]
            continue
        redirect = _REDIRECTION.match(head)
        if redirect:
            # ``>out git ...``: a redirection may come first, and one with
            # no target attached takes the next word.
            words = words[2 if not redirect.group(2) else 1:]
            continue
        if (head in _RESERVED_HEADS or head.startswith("-")
                or re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", head)
                or re.match(r"^\d+(?:\.\d+)?[smhd]?$", head)):
            words = words[1:]
            continue
        break
    if not words:
        return None
    if data:
        wrappers.append("<<")
    return [os.path.basename(words[0])] + words[1:], tuple(wrappers)


def _line_split_commands(cmd: str) -> list:
    """The commands of *cmd* as the line split reads them: the line and its
    shell bodies cut at every operator, parenthesis and backtick, quotes or
    not (:data:`_GH_SEGMENT_SPLIT_RE`). Coarse, but no quote it misreads
    can join two commands into one."""
    out = []
    for part in _GH_SEGMENT_SPLIT_RE.split(_with_shell_bodies(cmd or "")):
        found = _simple_command(part)
        if found:
            out.append(found)
    return out


def _quote_aware_parts(cmd: str) -> list:
    """``(text, data)`` for each simple command of *cmd* as the quote-aware
    walk reads it (see :func:`_command_words_wrapped`): its text verbatim,
    and whether it comes from a here-document body no shell on its line
    runs. Raises :class:`_Unread` past :data:`_MAX_NESTING` or
    :data:`_SCAN_BUDGET`."""
    out = []
    items = [(_with_shell_bodies(cmd or ""), False)]
    budget = _SCAN_BUDGET * len(items[0][0]) + 4096
    while items:
        text, data = items.pop(0)
        budget -= len(text)
        if budget < 0:
            raise _Unread("the line's bodies exceed the reader's budget")
        outer, runs, docs, _ = _scan_expansions(text)
        parts = [part for part, _ in _scan_segments_ops(outer, COMMAND_WORDS)]
        out.extend((part, data) for part in parts)
        # A here-document body is read as commands either way (a reader of
        # literal words keeps seeing them); unless a shell on the line runs
        # it, it is DATA -- prose, a program -- and its commands carry "<<".
        # A shell anywhere on the line counts, not only as a program: a
        # launcher that is no wrapper here hands the body on (``| setsid
        # sh``, ``| flock f bash``).
        found = [f for f in map(_simple_command, parts) if f]
        shell = any(_is_dynamic_word(f[0][0], glob=True) for f in found) or any(
            os.path.basename(w) in _SHELL_PROGRAMS for f in found
            for w in f[0])
        items.extend((r, data) for r in runs)
        items.extend((d, data or not shell) for d, _ in docs)
    return out


#: The bash gate's answer to a line :func:`_reader_gave_up` names.
READER_GAVE_UP = ("blocked: this command nests command substitutions or "
                  "here-documents deeper than the gate reads, so what it runs "
                  "cannot be judged. Split it into simpler commands.")


def _reader_gave_up(cmd: str) -> str:
    """:data:`READER_GAVE_UP` when the quote-aware reader gives *cmd* up
    (:class:`_Unread`, or any error in it), else "". The line split that
    then reads the line alone is quote-blind (``y='a;b' gh auth token``
    behind 70 nested ``$(``), so a gate refuses the line instead."""
    try:
        _quote_aware_parts(cmd)
    except Exception:  # noqa: BLE001 -- any failure to read is a give-up
        return READER_GAVE_UP
    return ""


def _quote_aware_commands(cmd: str) -> list:
    """:func:`_quote_aware_parts` as ``(words, wrappers)``."""
    return [found for part, data in _quote_aware_parts(cmd)
            if (found := _simple_command(part, data))]


def _command_words_wrapped(cmd: str) -> list:
    """``(words, wrappers)`` for each simple command of *cmd*: the words of
    :func:`_command_words`, and the base names of the wrappers stepped over
    to reach the program (``xargs``, ``env``, ...), in order.

    The commands are those of the line, of every shell body it hands on
    (``sh -c '...'``, ``eval``), of every command substitution in any of
    them and of every here-document body (:func:`_scan_expansions`), the
    substitution itself left as :data:`SUBSTITUTED` in the word it stood
    in. The split is the one quote-aware walk (:func:`_scan_segments_ops`,
    :data:`COMMAND_WORDS`), so an operator or a parenthesis inside quotes
    splits nothing. A command read from a here-document body that no shell
    on its line runs carries the pseudo-wrapper ``"<<"``: its words are
    data (``cat <<'EOF'`` prose), read for what they say literally.

    Every command of the line split (:func:`_line_split_commands`) is
    returned too, marked ``"<<"`` when the walk did not read the same
    words: a quote the walk reads where the shell reads none (an apostrophe
    in a here-document body whose delimiter it misread) joins the commands
    after it into one, and a rule reading words must not see less than the
    line split showed it. A line the walk gives up (:class:`_Unread`, any
    error) is read by the line split alone, its commands unmarked."""
    split = _line_split_commands(cmd)
    try:
        out = _quote_aware_commands(cmd)
    except Exception:
        return split
    seen = {tuple(words) for words, _ in out}
    out.extend((words, (*wrappers, "<<")) for words, wrappers in split
               if tuple(words) not in seen)
    return out


def _command_words(cmd: str) -> list:
    """Each simple command of *cmd*, and of every shell body and command
    substitution it runs, as words: leading assignments, reserved words and
    wrappers dropped, the program as its base name. A part that does not
    parse is split on white space. :func:`_command_words_wrapped` also
    names the wrappers."""
    return [words for words, _ in _command_words_wrapped(cmd)]


#: git's own options that carry a value, so the subcommand is not mistaken
#: for one of their arguments.
_GIT_GLOBAL_OPTS_WITH_VALUE = frozenset({
    "-C", "-c", "--git-dir", "--work-tree", "--namespace", "--exec-path",
})

#: ``alias.<name>=<sub>`` -- the only ``-c`` value that changes which
#: subcommand runs. A bare name on each side; anything else is left to fail
#: closed.
_GIT_ALIAS_ASSIGN = re.compile(r"^alias\.([A-Za-z0-9_-]+)=([A-Za-z0-9_-]+)$")


#: git only where the quoted argument is a message or a pattern; a quoted
#: ``-c`` value before the subcommand (``alias.x='!...'``, ``core.editor``)
#: and ``git config alias.x '!...'`` carry a script.
_GIT_MESSAGE_SUBCOMMANDS = frozenset(
    {"commit", "tag", "merge", "log", "grep", "show", "notes", "stash"})


def _unquoted(word: str) -> "str | None":
    """The word as the program receives it, or None if it cannot be read."""
    try:
        parts = shlex.split(word)
    except ValueError:
        return None
    return parts[0] if len(parts) == 1 else None


def _git_message_word(vals: list) -> "int | None":
    """Index in *vals* (one command's words, unquoted, ``None`` for a word
    that does not read) of a git subcommand that takes a message or a
    pattern; None when the command is no such call.

    The subcommand is found past git's global options, as
    :func:`_git_call_at` reads them: ``git -c user.name=x commit -m "a > b"``
    is a commit. Leading ``NAME=value`` words are skipped.
    """
    if any(v is None for v in vals):
        return None
    k = 0
    while k < len(vals) and re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", vals[k]):
        k += 1
    if k >= len(vals) or os.path.basename(vals[k]) != "git":
        return None
    _, sub, _, idx = _git_call_at(vals[k + 1:])
    return k + 1 + idx if sub in _GIT_MESSAGE_SUBCOMMANDS else None


def _git_subcommand(rest: list) -> str:
    """The subcommand in a git argument list, or "" when there is none.

    Also resolves a ``-c alias.<name>=<sub>`` given on the SAME command line:
    ``git -c alias.c=clone c a b`` runs ``clone``, so the subcommand is what
    the alias expands to, not the alias name. Measured 2026-12-07: the parser
    answered ``"c"`` for that call, so a rule keyed on ``clone`` let it
    through. An alias whose body is shell text (``alias.x='!git clone'``,
    ``alias.x='status; clone'``) is not resolved here -- it answers the alias
    name, which no list of subcommands calls harmless.
    """
    i, sub, _ = _git_call(rest)
    return sub


def _git_call(rest: list) -> tuple[str, str, list]:
    """``(program, subcommand, args)`` of one git argument list.

    See :func:`_git_call_at`, which also answers where the subcommand is.
    """
    program, sub, args, _ = _git_call_at(rest)
    return program, sub, args


def _git_call_at(rest: list) -> tuple[str, str, list, int]:
    """``(program, subcommand, args, index)`` of one git argument list;
    ``index`` is the position of the subcommand word in *rest*, or
    ``len(rest)`` when there is none.

    ``program`` is the word the call runs (``git``, or what a
    ``-c alias.<n>=<sub>`` on the same line makes it), ``subcommand`` the
    word that decides what it does, and ``args`` the rest of the line with
    the global options already resolved away -- the value ``-C``/``-c``
    carried is not an argument, so it is not one here.

    A subcommand alone is not enough for a deny pattern: ``worktree add`` and
    ``init --bare`` are rules about the FLAG or the VERB after it, so the
    caller gets the whole call, not one word.
    """
    aliases: dict[str, str] = {}
    args: list = []
    i = 0
    program = "git"
    while i < len(rest):
        arg = rest[i]
        if arg == "-c" and i + 1 < len(rest):
            m = _GIT_ALIAS_ASSIGN.match(rest[i + 1])
            if m:
                aliases[m.group(1)] = m.group(2)
            i += 2                  # a config, not an argument
            continue
        if arg.startswith("-c") and len(arg) > 2:
            m = _GIT_ALIAS_ASSIGN.match(arg[2:])
            if m:
                aliases[m.group(1)] = m.group(2)
            i += 1
            continue
        if not arg.startswith("-"):
            sub = aliases.get(arg, arg)
            program = aliases.get(program, program)
            return program, sub, args + list(rest[i + 1:]), i
        if "=" not in arg and arg in _GIT_GLOBAL_OPTS_WITH_VALUE:
            i += 2                  # the option AND its value: a destination,
                                    # not something the call does
            continue
        args.append(arg)            # --bare, --no-pager: the reach it carries
        i += 1
    return program, "", args, len(rest)


def _git_calls(cmd: str) -> list:
    """Every git call *cmd* runs, as ``(subcommand, flags)``: the global
    options before the subcommand, and the flags after it.

    Only a REAL call yields an entry. *cmd* may be the whole line or one of
    its views; a view that mentions git inside a quoted argument
    (``grep -rn "git clone" docs/``) yields nothing, because
    :func:`_command_words` names ``grep`` as the program there.
    """
    out = []
    for w in _command_words(cmd or ""):
        if w and w[0] == "git":
            _, sub, args = _git_call(w[1:])
            if sub:
                out.append((sub, list(args)))
    return out


def _split_shell_segments(cmd: str) -> list[str]:
    r"""Split a shell command into the segments chained by ``||``, ``&&``,
    ``;``, ``|`` or newline, ignoring operators inside single/double quotes.

    Used so the auto-allow check can require EVERY segment to be safe rather
    than trusting a compound by its first segment. Redirect ``&`` (``2>&1``,
    ``>&``) is preserved — only ``&&`` splits, not a lone ``&`` — so common
    redirects don't fragment a segment. Quoted operators (``grep 'a|b'``) are
    left intact. Empty/whitespace-only segments are dropped.

    A backslash escapes outside quotes, inside ``"..."`` and inside ANSI-C
    ``$'...'``, and stays verbatim inside ``'...'``: without that
    ``"not\":\|x"`` closed its quote at the escaped ``\"`` and the ``\|``
    after it split a grep pattern into a pseudo-command (asked, 2026-09-25).

    A here-document body is DATA and stays with its command. Splitting on its
    newlines turned ``python3 - <<'EOF' … EOF`` into one pseudo-segment per
    line of the program, and with a user grant of ``^\s*python3\b`` a body
    of ``ls`` / ``cat`` was then allowed without one line of it being read as
    Python. ``<<<`` is a here-STRING and is stepped over whole.

    The walk is :func:`_scan_segments` under :data:`AUTO_ALLOW`.
    """
    return _scan_segments(cmd, AUTO_ALLOW)


def _heredoc_at(cmd: str, i: int, regex=None):
    """``(tag, quoted, tabs, end)`` of the ``<<`` token at *i*, or None: the
    delimiter as the shell reads it (:func:`_heredoc_delimiter`), or as a
    caller's own *regex* reads it (the batch gate's)."""
    if regex is None:
        return _heredoc_delimiter(cmd, i)
    m = regex.match(cmd, i)
    tag = m and (m.group(3) or m.group(4))
    return (tag, bool(m.group(2)), bool(m.group(1)), m.end()) if tag else None


def _heredoc_unclosed(cmd: str) -> bool:
    """True when a ``<<`` here-document in *cmd* has no line that closes it:
    bash then reads the rest of the input as its body (and warns)."""
    i = cmd.find("<<")
    while i != -1:
        m = cmd[i:i + 3] != "<<<" and _heredoc_at(cmd, i)
        i = cmd.find("<<", i + (3 if cmd[i:i + 3] == "<<<" else 2))
        if m:
            nl = cmd.find("\n", m[3])
            if nl == -1 or _heredoc_close(cmd, nl + 1, *m[:3]) is None:
                return True
    return False


def _terminated_body(cmd: str, i: int, consumed, policy,
                     regex) -> tuple[int, int] | None:
    """``(start, end)`` of the body of the here-document at *i*, when a
    terminator line closes it; ``None`` otherwise.

    For a policy that does not consume the body: those lines are data, so
    the walk reads them without quotes. An UNTERMINATED body is left to the
    ordinary walk, which reads it as commands -- the stricter reading.
    """
    if consumed is None:
        return None
    _, end = consumed
    start = _heredoc_at(cmd, i, regex)
    nl = cmd.find("\n", i, end)
    if start is None or nl == -1 or _heredoc_close(cmd, nl + 1, *start[:3]) is None:
        return None
    return nl + 1, end


def _consume_heredoc(cmd: str, i: int, *, policy: "ScanPolicy | None" = None,
                     regex=None) -> tuple[str, int] | None:
    """From ``<<`` at *i*, return (the whole redirect + body, next index).

    None when it does not look like a here-document at all (``<<<`` is a
    here-STRING and needs no terminator, and a bare ``<<`` with nothing
    after it is a syntax error the shell would reject).

    An unterminated body runs to the end of the string: that is what the
    shell would read, and stopping early would hand the caller a segment
    the shell never sees.

    The ``<<`` token is read by :func:`_heredoc_at`: the shell's own reading
    of the delimiter, unless a gate passes its own *regex* through
    :func:`_consume_heredoc_with`.
    """
    if cmd[i:i + 3] == "<<<":
        return None
    start = _heredoc_at(cmd, i, regex)
    if start is None:
        return None
    # The body starts after the rest of the redirect's own line.
    nl = cmd.find("\n", start[3])
    if nl == -1:
        return cmd[i:], len(cmd)
    # The newline AFTER the terminator is left behind on purpose: it is the
    # separator between this command and the next, and swallowing it hid
    # `echo done` in `cat <<'X' … X\necho done` inside the heredoc's own
    # segment.
    end = _heredoc_body(cmd, nl + 1, *start[:3])[1]
    return cmd[i:end], end



def _strip_heredoc_bodies(cmd: str) -> str:
    """``cmd`` with every here-document body (and its ``<<tag`` token) gone.

    A heredoc body is DATA -- the program the interpreter runs, or file
    content delivered to cat/tee -- never a shell argument of the outer
    command. When the read scan shlex-split it together with the command
    line, a string in the body was asked about as an outside-workspace
    read: ``python - <<'PY' … '/agent' … PY`` asked about the nonexistent
    /agent, and a body carrying ``'/'`` asked about the filesystem root --
    approving the second would have opened the whole filesystem for the
    session (2026-10-29). Blanked so the read scan never sees it.

    Only the body lines and the ``<<tag`` token are removed. The REST of
    the redirect's own line is kept verbatim: ``cat <<EOF > /outside/x``
    must still let the write gate see ``/outside/x``, and
    ``python - <<'PY'; cat /outside/secret`` must still let the read scan
    see ``/outside/secret``. Blanking the whole ``<<tag … tag`` span would
    hide both -- a new hole. When there is no newline at all the body is
    empty (``cat <<EOF > /outside/x`` in one line), so only the token is
    removed and ``/outside/x`` stays. Position is preserved so upstream
    offset-based annotations keep their meaning. Here-strings (``<<<``)
    need no terminator and are left as they are.
    """
    out: list[str] = []
    i, n = 0, len(cmd)
    while i < n:
        if cmd[i:i + 3] == "<<<":
            # A here-STRING needs no terminator and is ordinary text here;
            # stepping one or two of its three `<<` would let the rest be
            # re-read as a heredoc named after the string's first word.
            out.append(cmd[i:i + 3])
            i += 3
            continue
        if cmd[i:i + 2] == "<<":
            consumed = _consume_heredoc(cmd, i)
            if consumed is None:
                out.append(cmd[i])
                i += 1
                continue
            _, end = consumed
            token_end = _heredoc_at(cmd, i)[3]
            nl = cmd.find("\n", token_end, end)
            out.append(" " * (token_end - i))      # the <<TAG token
            if nl == -1:
                out.append(cmd[token_end:end])     # one line, no body: keep it all
            else:
                out.append(cmd[token_end:nl + 1])  # the redirect line's own words
                out.append(" " * (end - (nl + 1))) # blank the body lines
            i = end
            continue
        out.append(cmd[i])
        i += 1
    return "".join(out)



def _lines_from(text: str, start: int):
    """(offset, line) for each line of *text* from *start*, no newlines."""
    pos = start
    n = len(text)
    while pos <= n:
        nl = text.find("\n", pos)
        if nl == -1:
            if pos < n:
                yield pos, text[pos:]
            return
        yield pos, text[pos:nl]
        pos = nl + 1


# ---------------------------------------------------------------------------
# The one shell-text scanner
# ---------------------------------------------------------------------------
#
# A dozen modules walk a command line character by character: to split it into
# commands, to find a here-document, to blank a quoted span, to find a
# redirection's file. The duplication census counted 21 heredoc readers, 19
# quote-state scanners and 12 segment splitters of that shape. They differ only
# in POLICY -- which characters separate, whether a lone ``&`` separates, how a
# here-document is consumed, whether quotes are kept, whether a backslash
# escapes. So the walk is written ONCE, below, and each policy is a
# :class:`ScanPolicy` value. A caller keeps its own name and its own docstring
# and calls :func:`_scan_segments` with the policy it needs, so its behaviour
# is unchanged while the mechanism exists once.
#
# This module is a stdlib-only leaf (see the header), so the scanner uses
# nothing but ``re``; api_client re-exports every new name like the rest.


#: The opening of ANSI-C quoting, tracked as a quote kind of its own.
_ANSI_C = "$'"


@dataclass(frozen=True)
class ScanPolicy:
    """How ONE reader reads a shell line: the walk's parameters as data.

    Every field is a place where the readers measured so far actually
    disagreed. Where the difference is the shell's own rule it is said so;
    where it is the caller's choice, the caller's own docstring carries the
    reason.

    ``separators``
        Characters that end a segment at quote depth 0. ``;``, ``|`` and a
        newline run one command after another. ``&`` is listed for the readers
        that treat a background command as a command of its own.
    ``double_separators``
        Two-character operators that end a segment. ``&&`` and ``||`` always
        do; ``;;`` is the ``case`` separator, and a reader that does not model
        ``case`` gets the same segments whether it reads ``;;`` as one operator
        or as two ``;``.
    ``keep_double``
        Keep the two-character operator in the segment text instead of
        dropping it. A reader that re-tokenises the segment with shlex needs it
        gone: a trailing ``&&`` became the last positional argument (the batch
        gate's measured bug). A reader that passes the segment on as text may
        keep it.
    ``lone_ampersand``
        Whether a lone ``&`` separates. When it does NOT (the auto-allow
        reader), a redirect such as ``2>&1`` and ``&>file`` stays whole.
    ``redirect_ampersand``
        When ``lone_ampersand`` is off: the ``&`` of a redirect is kept in the
        segment. ``2>&1``, ``>&``, ``&>file`` are one word each, not a pipe.
    ``heredoc``
        Whether ``<<`` starts a here-document whose body is consumed into the
        segment that starts it. A body is DATA -- a program, or the batch
        script ``sbatch`` reads -- so it belongs to its command and must never
        be split into pseudo-commands.
    ``herestring``
        ``keep``: append the whole ``<<<`` token, so the operator stays visible
        to the segment-level reader. ``step``: step over it, leaving it out of
        the segment text. Either way it is stepped over WHOLE: taking its first
        two ``<`` as a here-document named after the following word was a
        measured bug, which truncated ``sbatch <<< 'text'`` to ``sbatch <``.
    ``crlf``
        Treat ``\\r\\n`` as one separator, dropping the ``\\r``. Bash does not
        split on a lone CR, but a command pasted from a Windows editor must not
        have its lines glued into one segment.
    ``strip``
        ``.strip()`` each segment before returning it, for a reader that wants
        a clean word list. Off for a reader that wants the segment's bytes as
        they were. Either way the EMPTINESS test is on the stripped form: the
        read-only reader dropped a whitespace-only segment and still returned
        the leading space of ``; then …``, and collapsing the two lost that.
    ``drop_empty``
        Drop whitespace-only segments.
    ``backslash``
        Where ``\\`` takes the next character literally. bash escapes in
        ``"..."`` and outside quotes, and keeps the backslash verbatim in
        ``'...'``; reading an escaped quote inside single quotes as a close
        split a grep pattern into a pseudo-command (asked, 2026-09-25).
    """

    separators: str = ";&|\n"
    double_separators: tuple[str, ...] = ("&&", "||")
    keep_double: bool = False
    lone_ampersand: bool = False
    redirect_ampersand: bool = True
    heredoc: bool = True
    herestring: str = "keep"
    crlf: bool = False
    strip: bool = True
    drop_empty: bool = True
    backslash: str = "unquoted+double"

    def splits_backslash(self, quote: str) -> bool:
        """Is ``\\`` an escape in *quote* (``""``, ``"'"``, ``'"'``, ``"$'"``)?

        Inside ANSI-C ``$'...'`` a backslash ALWAYS escapes, whatever the
        policy: that is bash's grammar, not a reader's choice, and reading
        ``$'a\\'b'`` as ``'a\\'`` + an open quote hid the command after it
        (the batch gate allowed ``echo $'a\\'b' ; sbatch <<EOF``).
        """
        if quote == _ANSI_C:
            return True
        if quote == "'":
            return False               # bash keeps the backslash verbatim here
        if quote == '"':
            return "double" in self.backslash or self.backslash == "all"
        return "unquoted" in self.backslash


#: The auto-allow reader: every redirect whole, a lone ``&`` NOT a separator
#: (only ``&&`` splits, which is what keeps ``2>&1`` and ``&>file`` in one
#: word), a here-document consumed, segments stripped and empties dropped.
AUTO_ALLOW = ScanPolicy(separators=";|\n")

#: The batch gate: a lone ``&`` backgrounds, the operator is dropped from the
#: text, a CRLF ending is one separator, and segments come back verbatim
#: because the gate re-reads each one.
GATE = ScanPolicy(lone_ampersand=True, crlf=True, strip=False,
                  drop_empty=False)

#: :func:`_shell_segments` / :func:`_shell_segments_ops` (the read scan and
#: shell_walk): a lone ``&`` separates, the ``&`` of a redirect does not, no
#: here-document is consumed (those readers strip bodies first, with
#: :func:`_strip_heredoc_bodies`), and segments come back VERBATIM -- emptiness
#: is judged on the stripped form and the bytes are kept.
SHELL_ARGV = ScanPolicy(separators=";&|\n", heredoc=False, strip=False)

#: :func:`_command_words`: :data:`SHELL_ARGV`, and a parenthesis outside
#: quotes ends a command too -- a subshell ``(cd x; git ...)``, a process
#: substitution ``<(git ...)``. Command substitutions are taken out before
#: this walk (:func:`_scan_expansions`), so none is left for it to split.
COMMAND_WORDS = ScanPolicy(separators=";&|\n()", heredoc=False, strip=False)

#: The read-only pipeline's reader: segments come back VERBATIM (that reader
#: tests emptiness on the stripped form and returns the text it read), a
#: ``;;`` case separator is one operator, a here-document is not consumed, and
#: ``&`` does NOT separate -- neither a lone one (``a & b`` stayed one segment)
#: nor the ``&`` of a ``|&`` pipe.
READONLY = ScanPolicy(separators="|;\n", heredoc=False,
                      double_separators=("&&", "||", ";;"), strip=False)


def _consume_heredoc_with(cmd: str, i: int, regex) -> tuple[str, int] | None:
    """A here-document under a CALLER's own ``<<`` pattern.

    The batch gate's pattern is wider than this module's (``<<$TAG`` is a
    delimiter bash expands, so the gate reads it), and a gate keeps its own
    pattern rather than take a narrower one -- narrower is the fail-open
    direction. The walk is this module's :func:`_consume_heredoc`.
    """
    return _consume_heredoc(cmd, i, regex=regex)


def _is_redirect_ampersand(text: str, i: int) -> bool:
    """Is the ``&`` at *i* part of a redirect (``2>&1``, ``&>f``, ``<&0``)?

    The shapes bash treats as a redirection rather than as a background
    operator. Without this a ``2>&1`` cut its command in two and the second
    half was read as a command of its own.
    """
    # `"" in "<>"` is True, so the first character needs its own guard:
    # a leading `&` has no `<`/`>` before it.
    after_angle = i > 0 and text[i - 1] in "<>"
    return after_angle or text[i + 1:i + 2] == ">"


def _scan_segments(cmd: str, policy: "ScanPolicy | None" = None,
                   *, heredoc_regex=None) -> list[str]:
    """*cmd* split into segments under *policy*: :func:`_scan_segments_ops`
    without the operators."""
    return [seg for seg, _ in _scan_segments_ops(cmd, policy,
                                                 heredoc_regex=heredoc_regex)]


def _scan_segments_ops(cmd: str, policy: "ScanPolicy | None" = None,
                       *, heredoc_regex=None,
                       quotes: "set | None" = None) -> list[tuple[str, str]]:
    """The ONE segment walk: ``(segment, operator after it)`` under *policy*.

    The operator is the separator text that ended the segment (``;``, ``&&``,
    ``\n``, ``\r\n``, ...) or "" for the last one. When a whitespace-only
    segment is dropped, its operator joins the one before it, so ``a |& b``
    answers ``("a ", "|&")``. *quotes*, when given, collects every quote
    kind the walk opened at depth 0 (``'``, ``"``, ``$'``).

    Every segment splitter in the tree is this function with a different
    :class:`ScanPolicy`; the caller's own docstring says which choice it makes
    and why, so a behaviour change is one edit in one place.

    A backslash takes the next character literally unless the quote state says
    otherwise (see :meth:`ScanPolicy.splits_backslash`).

    A ``<<`` at quote depth 0 starts a here-document whose body, when the
    policy consumes it, belongs to THIS segment -- so nothing inside a body is
    ever read as a shell command. ``<<<`` is a here-string: no terminator, and
    it is stepped over whole.

    A ``#`` that begins a word starts a COMMENT, which bash ends at the next
    newline and nowhere else: inside it no quote opens, no backslash escapes
    and no here-document starts. Reading ``true # '`` as an open quote, or
    ``true # \\`` as an escaped newline, or ``true # <<EOF`` as a body,
    hid the command on the next line inside the comment's segment (the batch
    gate allowed ``cat f # $'`` newline ``sbatch <<EOF``). A separator inside
    a comment still ends the segment: bash would not run what follows, so
    the extra segment can only make a reader stricter.

    A policy that does not consume a here-document still knows where its
    body is: the body lines are data, so a quote or a backslash in them opens
    nothing (``$'a\\'b`` in a body swallowed the rest of the line and every
    command after the terminator).
    """
    policy = policy or AUTO_ALLOW
    text = cmd or ""
    segs: list[tuple[str, str]] = []
    buf: list[str] = []
    quote: str | None = None
    i, n = 0, len(text)
    word_start = True                  # the next character begins a word
    comment = False                    # inside a `#` comment, up to newline
    bodies: list[tuple[int, int]] = []  # body spans read as literal lines

    def _end(op: str) -> None:
        nonlocal buf
        raw = "".join(buf)
        stripped = raw.strip()
        # Emptiness is judged on the STRIPPED form always: neither reader
        # wants the whitespace-only piece between two separating operators.
        if stripped or not policy.drop_empty:
            segs.append((stripped if policy.strip else raw, op))
        elif segs:
            segs[-1] = (segs[-1][0], segs[-1][1] + op)
        buf = []

    while i < n:
        ch = text[i]
        literal = comment or (quote is None
                              and any(a <= i < b for a, b in bodies))
        if literal and (ch == "\n" or ch == "\r" and policy.crlf
                        and text[i:i + 2] == "\r\n"):
            comment = False            # bash ends a comment at the newline
        elif literal and ch not in policy.separators and (
                text[i:i + 2] not in policy.double_separators):
            buf.append(ch)             # data: no quote, escape or body here
            i += 1
            continue
        if ch == "\\" and policy.splits_backslash(quote or ""):
            # No `i + 1 < n` bound: the slice below clamps at the end of the
            # text, so at the last character it takes that one character and
            # the loop ends either way (the bound was a dead comparison).
            buf.append(text[i:i + 2])
            i += 2
            word_start = False
            continue
        if quote is not None:
            buf.append(ch)
            if ch == quote[-1]:        # `$'` closes at a plain `'`
                quote = None
            i += 1
            continue
        if ch == "$" and text[i:i + 2] == _ANSI_C:
            # ANSI-C quoting is its own quote kind: a backslash escapes in
            # it (`$'a\'b'` is one word), unlike in '...'.
            quote = _ANSI_C
            if quotes is not None:
                quotes.add(quote)
            buf.append(_ANSI_C)
            i += 2
            word_start = False
            continue
        if ch == "#" and word_start:
            comment = True
            buf.append(ch)
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
            if quotes is not None:
                quotes.add(quote)
            buf.append(ch)
            i += 1
            word_start = False
            continue
        if ch == "<" and text[i:i + 3] == "<<<":
            if policy.herestring == "step":
                i += 3                 # the operator is not segment text
            else:
                buf.append(text[i:i + 3])
                i += 3
            word_start = True
            continue
        if ch == "<" and text[i:i + 2] == "<<":
            consumed = _consume_heredoc(text, i, policy=policy,
                                        regex=heredoc_regex)
            if consumed is not None and policy.heredoc:
                whole, i = consumed
                buf.append(whole)
                continue
            span = _terminated_body(text, i, consumed, policy, heredoc_regex)
            if span is not None:
                bodies.append(span)
        if text[i:i + 2] in policy.double_separators:
            if policy.keep_double:
                buf.append(text[i:i + 2])
            _end(text[i:i + 2])
            i += 2
            continue
        if ch == "\r" and policy.crlf and text[i:i + 2] == "\r\n":
            _end("\r\n")
            i += 2
            continue
        if ch in policy.separators:
            if ch == "&" and not policy.lone_ampersand:
                # A redirect's `&` is one word's character, never a split.
                if policy.redirect_ampersand and _is_redirect_ampersand(text, i):
                    buf.append(ch)
                    i += 1
                    word_start = True
                    continue
            _end(ch)
            i += 1
            word_start = True
            continue
        buf.append(ch)
        i += 1
        word_start = ch in " \t\n()<>;&|"  # bash's metacharacters
    _end("")
    return segs


def _has_ansi_c_quote(cmd: str, policy: "ScanPolicy | None" = None) -> bool:
    """Does *cmd* open an ANSI-C ``$'...'`` word where the shell would read
    one (not inside ``"..."`` or ``'...'``, not after a backslash)?

    The same walk as every split, asked which quotes it opened: a reader
    that judges words by their LITERAL text cannot judge such a word, since
    bash decodes its escapes first (``sort $'\\x2do' out f`` is ``sort -o
    out f``).
    """
    seen: set = set()
    _scan_segments_ops(cmd, policy, quotes=seen)
    return _ANSI_C in seen


def _words_of(segment: str, *, comments: bool = False) -> list[str]:
    """One segment as shlex words; split on white space when shlex cannot
    read it.

    ``comments=False`` by default: inside a command line a ``#`` is a word
    character for the readers here -- a destructive-act reader must still see
    the words after it, and a path may contain one. A reader that wants the
    shell's comment rule asks for it explicitly.

    A segment shlex cannot read is never answered with nothing. shlex knows
    no ``$'...'``, so ``rm -rf x $'a\\'b'`` -- one word to bash and to the
    scanner -- raised, and a reader that dropped the segment never saw the
    ``rm`` (the irreversible-act check called it reversible). The white-space
    split is the fallback :func:`_command_words` already used: the program
    word is seen, so the reader fails closed.
    """
    try:
        return shlex.split(segment, comments=comments)
    except ValueError:
        return segment.split()


def _scan_word_segments(cmd: str, policy: "ScanPolicy | None" = None,
                        *, comments: bool = False) -> list[list[str]]:
    """The ONE word reader: each command of *cmd* as words, wrappers kept.

    The segment split is :func:`_scan_segments` (so quoting, here-documents
    and separators are decided once, by the policy the caller names), and each
    segment is then tokenised by :func:`_words_of`.

    A segment that shlex cannot read is NOT dropped (:func:`_words_of`):
    a half-read command still names its program, and a reader that saw
    nothing would judge the line by its other segments alone.
    """
    out: list[list[str]] = []
    for segment in _scan_segments(cmd, policy):
        words = _words_of(segment, comments=comments)
        if words:
            out.append(words)
    return out


def _scan_shlex_words(cmd: str) -> list[list[str]]:
    """``shared_checkout``'s own ``shlex`` splitter, MOVED here unchanged.

    Not a use of :func:`_scan_segments` and not unified with it: this is the
    splitter that module always had, relocated so the census counts it once,
    with one change: an empty ``''`` word is now a word (the old filter took
    ``set('') <= set(';&|')`` for a separator and dropped it). It differs
    from the walk on purpose, measured by the differential test: a
    newline is replaced by ``" ; "`` BEFORE tokenising (so also inside a
    quoted word), ``#`` starts a comment (``cd repo  # it's the main
    checkout`` is one command), and shlex knows no ``$'...'`` and no
    here-document. A line that does not tokenise answers ``[]``.
    """
    text = (cmd or "").replace("\n", " ; ")
    try:
        lex = shlex.shlex(text, posix=True, punctuation_chars=";&|")
        lex.whitespace_split = True
        toks = list(lex)
    except ValueError:
        return []
    segs: list[list[str]] = [[]]
    for tok in toks:
        if tok in _WORD_SEPARATORS or (tok and set(tok) <= set(";&|")):
            segs.append([])
        else:
            segs[-1].append(tok)
    return [seg for seg in segs if seg]


#: Tokens the whole-line ``shlex`` reader treats as segment separators.
_WORD_SEPARATORS = frozenset({";", "&&", "||", "|", "&", "\n"})


def _strip_redirections(words: list) -> tuple[list, object]:
    """*words* without the shell's redirection words, and what stdin is.

    ``stdin`` is the file a ``< file`` names, ``False`` for a here-document or
    here-string (a payload in the command text), else ``None`` -- the shape
    ``patch_targets`` and the payload reader both ask for. Without it ``git
    apply a.diff 2>&1`` read ``2>`` as a second patch file and was refused,
    and a redirection's target was read as a plain argument.

    A bare operator word takes the NEXT word as its target, as bash does:
    ``>& rm -rf x`` writes a file named ``rm`` and runs ``-rf x``. ``&>f``
    and ``&> f`` are redirections too (stdout and stderr to ``f``).
    """
    out: list = []
    stdin: object = None
    i = 0
    while i < len(words):
        m = _REDIRECTION.match(str(words[i]))
        if not m:
            out.append(words[i])
            i += 1
            continue
        fd = str(words[i])[:m.start(1)]
        op, operand = m.group(1), m.group(2)
        if not operand and i + 1 < len(words):
            operand = words[i + 1]
            i += 1
        if fd in ("", "0"):
            if op.startswith("<<"):
                stdin = False
            elif op in ("<", "<>"):
                stdin = operand
        i += 1
    return out, stdin


#: One shell redirection as one word: optional descriptor, the operator, and
#: the operand when the word carries it (``2>&1``, ``>file``).
_REDIRECTION = re.compile(r"^(?:\d*|&)(<<<|<<-?|>>|>&|>\||<&|<>|>|<)(.*)$")


#: Shapes that RUN inside an argument. A token holding one is never
#: blanked: ``grep "$(cat ~/.delfin/credentials.json)" f`` runs the cat.
_RUNS_INSIDE: tuple[str, ...] = ("$(", "${", "`", "<(", ">(")

_SED_ADDR = r"(?:\d+|\$|/(?:[^/\\\n]|\\.)*/)"
#: One sed statement that can only select, print or substitute: an
#: optional address or range, then p, d, n, q, Q or =, or one s-command with a
#: punctuation delimiter that neither part holds unescaped, and flags from
#: g p i I M and digits -- never w
#: (writes a file) and never e (runs the pattern space as a command).
#: Anything else -- w, W, r, R, e, a, i, c, braces, labels -- fails.
_SED_PURE_STMT = re.compile(
    r"\s*(?:" + _SED_ADDR + r"(?:\s*,\s*" + _SED_ADDR + r")?)?\s*"
    r"(?:[pdnqQ=]"
    r"|s(?P<d>[/|#,:@!])(?:(?!(?P=d))[^\\\n]|\\.)*(?P=d)"
    r"(?:(?!(?P=d))[^\\\n]|\\.)*(?P=d)"
    r"[gpiIM0-9]*)\s*")


def _sed_script_is_pure(script: str) -> bool:
    """Whether a sed script can only select, print and substitute.

    False for anything that can write a file or run a command, and for
    anything the statement pattern does not fully recognise.
    """
    if not script.strip() or any(r in script for r in _RUNS_INSIDE):
        return False
    return all(_SED_PURE_STMT.fullmatch(stmt)
               for stmt in script.split(";") if stmt.strip())
