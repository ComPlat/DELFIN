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


def _shell_segments(cmd: str) -> list[str]:
    """``cmd`` split at ``;``, ``&``, ``|`` and newlines OUTSIDE quotes.

    Splitting inside quotes cut `sh -c "a; b"` into pieces with a stray
    quote each, and the stray quote then became part of a "path"."""
    out: list[str] = []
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
            out.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
        i += 1
    out.append("".join(cur))
    return [seg for seg in out if seg.strip()]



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


#: The git options whose REACH the deny patterns also name (``--bare``,
#: ``--separate-git-dir``) -- a subcommand alone does not say whether one was
#: given, so they are carried beside it.
_GIT_REACH_OPTS = frozenset({
    "--bare", "--separate-git-dir", "--git-dir", "--work-tree", "--force",
    "--no-checkout", "--mirror", "--depth", "--recursive", "--recurse-submodules",
})

#: The words that carry the MEANING of a subcommand that takes one: which
#: verb of ``worktree`` (``add`` writes a tree, ``list`` reads), which of
#: ``submodule``. After these the deny patterns name a further word, so a
#: normalised call that dropped them answered "worktree" for ``worktree add``
#: and the row that refuses the write stopped matching.
_GIT_VERBS = frozenset({"add", "list", "prune", "remove", "move", "delete",
                        "expire", "update", "foreach", "sync", "absorbgitdirs",
                        "set-url", "get-url", "apply", "reset", "revert"})
#: Delete flags any git command may carry; ``push --delete``, ``branch -D``
#: and ``worktree remove -f`` are rules about the flag, not the verb.
_GIT_DELETE_FLAGS = frozenset({"--delete", "-D", "-d", "--force", "-f", "--all",
                               "-A", "-a"})


def _git_call(rest: list) -> tuple[str, str, list]:
    """``(program, subcommand, args)`` of one git argument list.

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
            return program, sub, args + list(rest[i + 1:])
        if "=" not in arg and arg in _GIT_GLOBAL_OPTS_WITH_VALUE:
            i += 2                  # the option AND its value: a destination,
                                    # not something the call does
            continue
        args.append(arg)            # --bare, --no-pager: the reach it carries
        i += 1
    return program, "", args


def _git_subcommands(cmd: str) -> list[str]:
    """Every git subcommand *cmd* runs, read from the parsed words.

    This is the one place a rule about git subcommands may ask its question:
    the words come from :func:`_command_words`, so ``git -C . clone``, ``git
    -c a=b clone``, ``git --no-pager clone``, ``git --bare init`` and a
    quoted program (``g''it clone``) are the same command here as they are to
    the shell, and text that merely MENTIONS a command (``grep -rn "git
    clone" docs/``, a commit message) names no program and is not one.
    """
    return [sub for sub, _ in _git_calls(cmd)]


#: Programs whose argument is DATA they match or print, never a command they
#: run. A git word inside one of these is a needle or a message, and refusing
#: it refuses the READ, not the act: ``grep -rn "git clone" docs/`` was
#: refused by the text rule on this branch (measured 2026-12-07). Not a
#: duplicate of ``api_client._pattern_blanked``: that one blanks grep's and
#: sed's pattern for the PATH scan, this one answers "would a shell RUN the
#: git word this pattern matched", which is a different question and is asked
#: only where a pattern is a git subcommand rule.
_DATA_READERS = frozenset({"grep", "egrep", "fgrep", "rg", "ag", "sed", "awk",
                           "echo", "printf", "cat"})


def _git_word_runs(cmd: str, pattern: str) -> bool:
    """Whether the git word *pattern* matches in *cmd* sits where a shell
    would RUN it.

    The literal half of a git-rule decision. The parsed half (:func:`_git_calls`)
    answers every spelling a shell actually splits; a git word can also reach
    a shell WITHOUT being one of those -- an interpreter payload
    (``python3 -c "os.system('git clone ...')"``), ``find -exec``, an alias
    body -- and there the answer today is "refused by the text". This keeps
    that refusal for a command position, and drops it when the word is an
    argument of a program that reads rather than runs (:data:`_DATA_READERS`).
    """
    for words in _command_words(cmd):
        if not words:
            continue
        program = str(words[0]).rsplit("/", 1)[-1]
        if program in _DATA_READERS:
            continue
        if re.search(pattern, " ".join(str(w) for w in words), re.IGNORECASE):
            return True
    return False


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


#: Git options whose value is FREE TEXT the person wrote -- a commit
#: message, an author, a date. The value is not part of what the call does,
#: and leaving it in put the words from a commit message in front of a rule
#: about git calls (measured 2026-12-07: a commit whose message cited the
#: refused command was itself refused). The flag stays; only its value goes.
_GIT_TEXT_OPTS = frozenset({"-m", "--message", "-F", "--file", "--author",
                            "--date", "--grep", "-S", "-G"})


def _git_call_text(cmd: str) -> list[str]:
    """Each git call *cmd* really runs, as one normalised line:
    ``git <flags> <subcommand> <flags and verbs>``.

    This is the text a deny pattern about a git subcommand is asked of. It is
    built from the PARSED words, so an option the pattern does not know
    (``-C``, ``-c``, ``--no-pager``) cannot hide the subcommand, an alias
    resolves to what it runs, and a quoted program is the same word the shell
    runs. The subcommand's own verb and flags are carried through, so
    ``worktree add`` and ``init --bare`` still say what they do, and the value
    of a message option is dropped -- prose in a commit message is not a call.
    Text that merely mentions a command yields no line.
    """
    out = []
    for sub, args in _git_calls(cmd):
        words: list[str] = []
        i = 0
        while i < len(args):
            a = str(args[i])
            if a in _GIT_TEXT_OPTS:
                i += 2              # the option AND the prose it carries
                continue
            words.append(a)
            i += 1
        # A TEXT for the deny patterns to match, never a command line this
        # module runs: built with a prefix so no reader (and no invariant
        # scanner) mistakes it for a git invocation.
        out.append("git " + " ".join([sub, *words]))
    return out


#: A deny pattern that is about a git SUBCOMMAND: it names ``git`` and the
#: word after it is the subcommand (``git\s+clone``, ``git\s+worktree\s+add``,
#: ``git\s+push\s+--force``). Such a rule is decided from the parsed call, not
#: from the prose -- "the text contains the words git clone" is true of
#: ``grep -rn "git clone" docs/`` and of a commit message, and false of the
#: command that runs it with ``-C`` or an alias. A pattern about git that is
#: NOT a subcommand rule (``--git-dir`` anywhere, a credential) is left to the
#: text check, which is what it was written for.
_GIT_RULE_RE = re.compile(r"\bgit(?:\\s\+|\s+)[A-Za-z][A-Za-z0-9_-]*")


def _is_git_rule(pattern: str) -> bool:
    """Whether *pattern* is a rule about one git subcommand.

    True for a pattern that names ``git`` and then the subcommand word, in
    either spelling the repository's tables use, and False for a pattern
    about a ``--flag`` or a path. Read by ``matches_bash_deny`` to send such
    a rule to the PARSED command instead of the prose.
    """
    return bool(_GIT_RULE_RE.search(str(pattern or "")))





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



def _consume_heredoc(cmd: str, i: int) -> tuple[str, int] | None:
    """From ``<<`` at *i*, return (the whole redirect + body, next index).

    None when it does not look like a here-document at all (``<<<`` is a
    here-STRING and needs no terminator, and a bare ``<<`` with nothing
    after it is a syntax error the shell would reject).

    An unterminated body runs to the end of the string: that is what the
    shell would read, and stopping early would hand the caller a segment
    the shell never sees.
    """
    if cmd[i:i + 3] == "<<<":
        return None
    m = _HEREDOC_START_RE.match(cmd, i)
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

