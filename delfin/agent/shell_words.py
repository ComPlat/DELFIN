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
    ``;``, ``&``, ``&&``, ``|``, ``||``, ``|&``, a newline, or "" at the end."""
    out: list = []
    cur: list[str] = []
    quote = ""
    i = 0
    text = cmd or ""
    while i < len(text):
        ch = text[i]
        if quote:
            if ch == "\\" and quote == '"' and i + 1 < len(text):
                cur.append(ch + text[i + 1])
                i += 2
                continue
            if ch == quote:
                quote = ""
            cur.append(ch)
        elif ch in "'\"":
            quote = ch
            cur.append(ch)
        elif ch == "\\" and i + 1 < len(text):
            cur.append(ch + text[i + 1])
            i += 2
            continue
        elif ch == "&" and ((i > 0 and text[i - 1] in "<>")
                            or (i + 1 < len(text) and text[i + 1] == ">")):
            cur.append(ch)          # 2>&1, &>file: a redirection, not a split
        elif ch in ";&|\n":
            if not "".join(cur).strip() and out:
                out[-1][1] += ch        # `&&`, `||`, `|&`, `;\n`
            else:
                out.append(["".join(cur), ch])
            cur = []
        else:
            cur.append(ch)
        i += 1
    out.append(["".join(cur), ""])
    return [(seg, op) for seg, op in out if seg.strip()]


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



_GH_OPTS_WITH_VALUE = frozenset({"--hostname", "--repo", "-R"})



def _command_words(cmd: str) -> list:
    """Each simple command of *cmd*, and of every shell body it hands on,
    as words: leading assignments and wrappers dropped, the program as its
    base name. A part that does not parse is split on white space."""
    out = []
    for part in _GH_SEGMENT_SPLIT_RE.split(_with_shell_bodies(cmd or "")):
        try:
            words = shlex.split(part)
        except ValueError:
            words = part.split()
        while words and (words[0] in _COMMAND_WRAPPERS
                         or words[0].startswith("-")
                         or re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", words[0])
                         or re.match(r"^\d+(?:\.\d+)?[smhd]?$", words[0])):
            words = words[1:]
        if words:
            out.append([os.path.basename(words[0])] + words[1:])
    return out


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
    """Split a shell command into the segments chained by ``||``, ``&&``,
    ``;``, ``|`` or newline, ignoring operators inside single/double quotes.

    Used so the auto-allow check can require EVERY segment to be safe rather
    than trusting a compound by its first segment. Redirect ``&`` (``2>&1``,
    ``>&``) is preserved — only ``&&`` splits, not a lone ``&`` — so common
    redirects don't fragment a segment. Quoted operators (``grep 'a|b'``) are
    left intact. Empty/whitespace-only segments are dropped.
    """
    segs: list[str] = []
    buf: list[str] = []
    q: str | None = None
    i, n = 0, len(cmd)
    while i < n:
        c = cmd[i]
        # A backslash takes the next character literally, outside quotes
        # and inside double ones (not inside single quotes, where bash
        # keeps it as a plain backslash). Without this `"not\":\|x"`
        # closed its quote at the escaped `\"` and the `\|` after it split
        # a grep pattern into a pseudo-command (asked, 2026-09-25).
        if c == "\\" and q != "'" and i + 1 < n:
            buf.append(cmd[i:i + 2])
            i += 2
            continue
        if q is not None:
            buf.append(c)
            if c == q:
                q = None
            i += 1
            continue
        if c in ("'", '"'):
            q = c
            buf.append(c)
            i += 1
            continue
        if cmd[i:i + 3] == "<<<":
            # A here-STRING, not a here-document: no terminator line, and
            # the operator has to be stepped over whole or the `<<` that
            # follows is read as the start of a heredoc named "hi".
            buf.append(cmd[i:i + 3])
            i += 3
            continue
        if cmd[i:i + 2] == "<<":
            # A here-document body is DATA, not a chain of commands.
            #
            # Splitting on newlines turned `python3 - <<'EOF' … EOF` into
            # one pseudo-segment per line of the program: `import os`,
            # `x = 1`, `os.system("rm -rf /tmp/x")`. The auto-allow check
            # then refused it because those are not commands — right by
            # accident, and wrong the other way round as soon as the
            # lines happen to READ as commands. With a user grant of
            # `^\s*python3\b`, which is exactly what the refusal tells
            # the model to ask for, a body of `ls` / `cat` was allowed
            # through without one line of it being read as Python.
            #
            # Consumed here so the body stays with its command: the
            # segment is then a single opaque unit that the payload
            # analyser can be asked about, and nothing inside it is ever
            # mistaken for a shell command.
            consumed = _consume_heredoc(cmd, i)
            if consumed is not None:
                body, i = consumed
                buf.append(body)
                continue
        if cmd[i:i + 2] in ("||", "&&"):
            segs.append("".join(buf))
            buf = []
            i += 2
            continue
        if c in (";", "|", "\n"):
            segs.append("".join(buf))
            buf = []
            i += 1
            continue
        buf.append(c)
        i += 1
    segs.append("".join(buf))
    return [s.strip() for s in segs if s.strip()]



_HEREDOC_START_RE = re.compile(r"<<(-?)\s*(?:(['\"])([\w.-]+)\2|([\w.-]+))")



def _consume_heredoc(cmd: str, i: int, *, policy: "ScanPolicy | None" = None,
                     regex=None) -> tuple[str, int] | None:
    """From ``<<`` at *i*, return (the whole redirect + body, next index).

    None when it does not look like a here-document at all (``<<<`` is a
    here-STRING and needs no terminator, and a bare ``<<`` with nothing
    after it is a syntax error the shell would reject).

    An unterminated body runs to the end of the string: that is what the
    shell would read, and stopping early would hand the caller a segment
    the shell never sees.

    ``policy`` / ``regex`` choose the ``<<`` token's shape: this module's own
    readers keep ``[\\w.-]+`` (as they always did), while a gate passes its
    wider pattern through :func:`_consume_heredoc_with`.
    """
    if cmd[i:i + 3] == "<<<":
        return None
    if regex is not None:
        pattern = regex
    elif policy is None or policy.heredoc_start == "word":
        pattern = _HEREDOC_START_RE
    else:
        pattern = _HEREDOC_START_WIDE_RE
    m = pattern.match(cmd, i)
    if m is None:
        return None
    tag = m.group(3) or m.group(4)
    if not tag:
        return None
    strip_tabs = bool(m.group(1))
    rest = cmd[m.end():]
    # The body starts after the rest of the redirect's own line.
    nl = rest.find("\n")
    if nl == -1:
        return cmd[i:], len(cmd)
    body_start = m.end() + nl + 1
    for line_start, line in _lines_from(cmd, body_start):
        candidate = line.lstrip("\t") if strip_tabs else line
        if candidate.strip() == tag:
            # The newline AFTER the terminator is left behind on purpose:
            # it is the separator between this command and the next, and
            # swallowing it hid `echo done` in `cat <<'X' … X\necho done`
            # inside the heredoc's own segment.
            end = line_start + len(line)
            return cmd[i:end], end
    return cmd[i:], len(cmd)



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
            m = _HEREDOC_START_RE.match(cmd, i)
            token_end = m.end() if m is not None else i + 2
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
    ``heredoc_start``
        The ``<<`` token's shape. ``word`` is ``[\\w.-]+``; ``delimited`` is
        any run that is not shell punctuation, which also reads ``<<$TAG`` and
        ``<<${TAG}``. A gate that keeps its own pattern passes it in, because a
        NARROWER reader is the fail-open direction there.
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
    heredoc_start: str = "word"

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
                  drop_empty=False, heredoc_start="delimited")

#: ``shell_words._shell_segments``: a lone ``&`` separates, the ``&`` of a
#: redirect does not, no here-document is consumed (that reader never looked
#: for one, so a body stays ordinary text to it), and segments come back
#: VERBATIM -- it tests emptiness on the stripped form and keeps the bytes.
SHELL_ARGV = ScanPolicy(separators=";&|\n", heredoc=False, strip=False)

#: The read-only pipeline's reader: segments come back VERBATIM (that reader
#: tests emptiness on the stripped form and returns the text it read), a
#: ``;;`` case separator is one operator, a here-document is not consumed, and
#: ``&`` does NOT separate -- neither a lone one (``a & b`` stayed one segment)
#: nor the ``&`` of a ``|&`` pipe.
READONLY = ScanPolicy(separators="|;\n", heredoc=False,
                      double_separators=("&&", "||", ";;"), strip=False)


_HEREDOC_START_WIDE_RE = re.compile(
    r"<<(-?)\s*(?:(['\"])([^'\"\s]+)\2|([^\s;&|()<>]+))")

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
    prev = text[i - 1] if i else ""
    nxt = text[i + 1] if i + 1 < len(text) else ""
    return prev in "<>" or nxt == ">" or text[i:i + 2] == "&>"


def _scan_segments(cmd: str, policy: "ScanPolicy | None" = None,
                   *, heredoc_regex=None) -> list[str]:
    """The ONE segment walk: *cmd* split into segments under *policy*.

    Every segment splitter in the tree is this function with a different
    :class:`ScanPolicy`; the caller's own docstring says which choice it makes
    and why, so a behaviour change is one edit in one place.

    A backslash takes the next character literally unless the quote state says
    otherwise (see :meth:`ScanPolicy.splits_backslash`).

    A ``<<`` at quote depth 0 starts a here-document whose body, when the
    policy consumes it, belongs to THIS segment -- so nothing inside a body is
    ever read as a shell command. ``<<<`` is a here-string: no terminator, and
    it is stepped over whole.
    """
    policy = policy or AUTO_ALLOW
    text = cmd or ""
    segs: list[str] = []
    buf: list[str] = []
    quote: str | None = None
    i, n = 0, len(text)

    def _end() -> None:
        nonlocal buf
        raw = "".join(buf)
        stripped = raw.strip()
        # Emptiness is judged on the STRIPPED form always: neither reader
        # wants the whitespace-only piece between two separating operators.
        if stripped or not policy.drop_empty:
            segs.append(stripped if policy.strip else raw)
        buf = []

    while i < n:
        ch = text[i]
        if ch == "\\" and policy.splits_backslash(quote or ""):
            # No `i + 1 < n` bound: the slice below clamps at the end of the
            # text, so at the last character it takes that one character and
            # the loop ends either way (the bound was a dead comparison).
            buf.append(text[i:i + 2])
            i += 2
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
            buf.append(_ANSI_C)
            i += 2
            continue
        if ch in ("'", '"'):
            quote = ch
            buf.append(ch)
            i += 1
            continue
        if ch == "<" and text[i:i + 3] == "<<<":
            if policy.herestring == "step":
                i += 3                 # the operator is not segment text
            else:
                buf.append(text[i:i + 3])
                i += 3
            continue
        if policy.heredoc and ch == "<" and text[i:i + 2] == "<<":
            consumed = _consume_heredoc(text, i, policy=policy,
                                        regex=heredoc_regex)
            if consumed is not None:
                whole, i = consumed
                buf.append(whole)
                continue
        if text[i:i + 2] in policy.double_separators:
            if policy.keep_double:
                buf.append(text[i:i + 2])
            _end()
            i += 2
            continue
        if ch == "\r" and policy.crlf and text[i:i + 2] == "\r\n":
            _end()
            i += 2
            continue
        if ch in policy.separators:
            if ch == "&" and not policy.lone_ampersand:
                # A redirect's `&` is one word's character, never a split.
                if policy.redirect_ampersand and _is_redirect_ampersand(text, i):
                    buf.append(ch)
                    i += 1
                    continue
            _end()
            i += 1
            continue
        buf.append(ch)
        i += 1
    _end()
    return segs


def _words_of(segment: str, *, comments: bool = False) -> list[str] | None:
    """One segment as shlex words, or ``None`` when it does not tokenise.

    ``comments=False`` by default: inside a command line a ``#`` is a word
    character for the readers here -- a destructive-act reader must still see
    the words after it, and a path may contain one. A reader that wants the
    shell's comment rule asks for it explicitly.
    """
    try:
        return shlex.split(segment, comments=comments)
    except ValueError:
        return None


def _scan_word_segments(cmd: str, policy: "ScanPolicy | None" = None,
                        *, comments: bool = False) -> list[list[str]]:
    """The ONE word reader: each command of *cmd* as words, wrappers kept.

    The segment split is :func:`_scan_segments` (so quoting, here-documents
    and separators are decided once, by the policy the caller names), and each
    segment is then tokenised by :func:`_words_of`.

    A segment that does not tokenise is DROPPED, which is what every reader
    built on this did: a half-parsed line is not a command the caller can
    judge, and inventing a splitting for it would be the fail-open direction.
    """
    out: list[list[str]] = []
    for segment in _scan_segments(cmd, policy):
        words = _words_of(segment, comments=comments)
        if words:
            out.append(words)
    return out


def _scan_shlex_words(cmd: str, *, punctuation=";&|",
                      newline_as_separator: bool = True,
                      comments: bool = True) -> list[list[str]]:
    """The whole-line ``shlex`` reader, for the callers that made that choice.

    A different mechanism from :func:`_scan_word_segments`, kept because ONE
    caller's behaviour depends on it and a character walk cannot reproduce it:
    ``newline_as_separator`` substitutes ``" ; "`` for a newline BEFORE
    tokenising, so a newline inside a quoted word is substituted too -- that
    is what that caller measured, not an accident. ``comments=True`` is what
    makes ``cd repo  # it's the main checkout`` one command.

    A line that does not tokenise answers ``[]``: no command, never a guess.
    """
    text = cmd or ""
    if newline_as_separator:
        text = text.replace("\n", " ; ")
    try:
        lex = shlex.shlex(text, posix=True, punctuation_chars=punctuation)
        lex.whitespace_split = True
        if not comments:
            lex.commenters = ""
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


def _strip_redirections(words: list, *,
                        pattern: "re.Pattern | None" = None) -> tuple[list, object]:
    """*words* without the shell's redirection words, and what stdin is.

    ``stdin`` is the file a ``< file`` names, ``False`` for a here-document or
    here-string (a payload in the command text), else ``None`` -- the shape
    ``patch_targets`` and the payload reader both ask for. Without it ``git
    apply a.diff 2>&1`` read ``2>`` as a second patch file and was refused,
    and a redirection's target was read as a plain argument.

    ``pattern`` is the caller's own redirection shape. It is a parameter
    because two readers measured differently on ``&>file``: one reads it as a
    redirection and drops it, the other never did and keeps the word. Both
    share this walk; neither is silently given the other's answer.
    """
    out: list = []
    stdin: object = None
    i = 0
    while i < len(words):
        m = (pattern or _REDIRECTION).match(str(words[i]))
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

#: The same shape without the ``&`` descriptor prefix: a reader that keeps an
#: ``&>file`` word because it never read that spelling as a redirection. The
#: difference is the caller's, and it is the caller's parameter here.
_REDIRECTION_NO_AMP = re.compile(
    r"^(?:\d*)(<<<|<<-?|>>|>&|>\||<&|<>|>|<)(.*)$")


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
