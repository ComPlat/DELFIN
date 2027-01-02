"""What a shell command reaches that its words do not spell out.

The read and write scanners in ``api_client`` (``_bash_outside_reads``,
``_bash_write_targets``) judge each path word of a command. A word is only
the path when the shell leaves it alone; the shell expands variables and
braces, opens files a redirection names in any position, follows a link
the same command just made, and runs programs (sed, awk, jq) that open
files named inside their own program text. Each of those let a command
reach outside the workspace roots while its words looked local.

This module answers, per word or per command, what the shell will really
touch, or that it cannot be known before the command runs. An unknown
place is reported as a path under :data:`UNRESOLVED_DIR`, which no root
contains: a write there is refused, a read is asked about where someone
can answer (:func:`unknown_read_refusal`) and refused where nobody can.

Pure text and file-system inspection over the standard library; the gate
functions it needs from ``api_client`` are imported at call time.
"""
from __future__ import annotations

import json
import os
import re
import shlex
from pathlib import Path

from delfin.common.paths import is_within, is_within_or_unknown

#: Where a path goes when the gate cannot know where it leads. No root
#: contains it, so a path reported under it is refused or asked.
UNRESOLVED_DIR = Path(
    "/<directory this command changed into could not be resolved>")

#: Most alternatives one word may expand to before it counts as unknown.
_MAX_WORDS = 256
#: Most directory entries a link-following reader is checked over.
_MAX_ENTRIES = 20000

_SCRATCH_VARS = ("TMPDIR", "TMP", "TEMP")


def unknown(word: str) -> str:
    """The marker path for a place the command reaches but does not name."""
    return str(UNRESOLVED_DIR / (word.strip("/") or "?"))


def is_unknown(path) -> bool:
    text = str(path)
    root = str(UNRESOLVED_DIR)
    return text == root or text.startswith(root + "/")


#: Words that may stand before a command without being it (`if cd x;`,
#: `then (cd y && …)`, `! cd z`).
_SHELL_LEAD_WORDS: frozenset[str] = frozenset({
    "if", "then", "elif", "else", "while", "until", "do", "!", "{", "time",
})

#: `$NAME` or `${NAME}`; every other `$` form is not resolved.
_SHELL_VAR_REF = re.compile(
    r"\$(?:\{([A-Za-z_][A-Za-z0-9_]*)\}|([A-Za-z_][A-Za-z0-9_]*))")

#: Every name: the command can set any variable (`source`, `eval`, `.`).
_ALL_NAMES = frozenset({"*"})


#: The name a `$(mktemp)` file stands for: one not known before it runs.
MADE_TEMP_NAME = "tmp.XXXXXXXXXX"

_MKTEMP = re.compile(
    r"(?:\$\(|`)\s*mktemp((?:\s+(?:-[dqu]+|--(?:directory|quiet|dry-run)))*)"
    r"(?:\s+(?:-t|--tmpdir)\s+[\w.+-]*X{3,}[\w.+-]*)?\s*(?:\)|`)")


def made_temp(value: str, env: dict) -> "str | None":
    """Where `$(mktemp)` / `$(mktemp -d)` / `$(mktemp -t nameXXX)` puts its
    file: under $TMPDIR (the session scratch here), a name not yet known.
    None for any other value, including a template that names a directory
    or one without -t, which mktemp makes in the current directory."""
    if not _MKTEMP.fullmatch(value or "") or not env.get("TMPDIR"):
        return None
    return os.path.join(env["TMPDIR"], MADE_TEMP_NAME)


def temp_assignment(segment: str) -> "tuple | None":
    """``(NAME, value)`` when *segment* is only `NAME=$(mktemp …)` (also
    after `export`) in a form :func:`made_temp` places; else None."""
    m = re.fullmatch(r"\s*(?:export\s+)?([A-Za-z_][A-Za-z0-9_]*)=(\S.*?)\s*",
                     segment or "", re.S)
    if m and made_temp(m.group(2), {"TMPDIR": "/"}):
        return m.group(1), m.group(2)
    return None


def _shell_names_set_opaquely(cmd: str) -> "frozenset | set":
    """Variable names whose value at a `cd` the gate cannot read off the
    command: set by anything other than a standalone `NAME=literal`
    (`for NAME in`, `read NAME`, `declare NAME=`, `printf -v NAME`,
    `NAME=$(…)`, `W=x prog` …), or written inside single quotes, where
    `$NAME` is not expanded at all. ``_ALL_NAMES`` when the command runs
    `source`, `.` or `eval`, which can set any of them.

    Errs one way only: a name listed here is unresolved, and an
    unresolved cd is asked about or refused. Never raises.
    """
    import shlex
    try:
        text = cmd or ""
        ok: dict = {}
        from .shell_words import _split_shell_segments
        for seg in _split_shell_segments(text):
            made = temp_assignment(seg)
            if made:
                ok[made[0]] = ok.get(made[0], 0) + 1
                continue
            try:
                words = shlex.split(seg)
            except ValueError:
                return _ALL_NAMES
            while words and words[0] in _SHELL_LEAD_WORDS:
                words = words[1:]
            if words:
                words[0] = words[0].lstrip("(")
            if words and Path(words[0]).name in ("source", ".", "eval"):
                return _ALL_NAMES
            if words and words[0] == "export":
                words = words[1:]
            if words and all(re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", w)
                             for w in words):
                for w in words:
                    name, value = w.split("=", 1)
                    if "$(" in value or "`" in value:
                        continue
                    ok[name] = ok.get(name, 0) + 1
        out: set = set()
        for m in _SHELL_VAR_REF.finditer(text):
            name = m.group(1) or m.group(2)
            if name in out:
                continue
            bare = [b for b in re.finditer(
                rf"(?<![\w${{-]){re.escape(name)}(?!\w)(?!=)", text)]
            assigned = len(re.findall(
                rf"(?<![\w$]){re.escape(name)}=", text))
            quoted = any(f"${name}" in q or f"${{{name}}}" in q
                         for q in re.findall(r"'[^']*'", text))
            if bare or quoted or assigned > ok.get(name, 0):
                out.add(name)
        return out
    except Exception:
        return _ALL_NAMES


# ------------------------------------------------------ line continuation

def joined_lines(cmd: str) -> str:
    """*cmd* with every backslash-newline the shell removes removed: outside
    quotes and inside double quotes, not inside single quotes or `$'...'`,
    a comment, or a here-document body. Every scanner reads the result,
    so `cat ..\\<newline>/x` is the `cat ../x` bash runs."""
    from .shell_words import _heredoc_body, _heredoc_delimiter
    if "\\\n" not in (cmd or ""):
        return cmd
    out, i, n, q = [], 0, len(cmd), ""
    pending: list = []                  # here-documents opened on this line
    while i < n:
        c = cmd[i]
        if q == "'":
            out.append(c)
            q = "" if c == "'" else q
        elif q == "$'":
            out.append(cmd[i:i + 2] if c == "\\" else c)
            i += 1 if c == "\\" else 0
            q = "" if c == "'" else q
        elif c == "\\" and cmd[i + 1:i + 2] == "\n":
            i += 1                      # joined: drop both
        elif c == "\\":
            out.append(cmd[i:i + 2])
            i += 1
        elif q == '"':
            out.append(c)
            q = "" if c == '"' else q
        elif c == "'" or c == '"':
            q = "$'" if c == "'" and out[-1:] == ["$"] else c
            out.append(c)
        elif c == "#" and (not out or out[-1] in " \t\n;&|()<>"):
            end = cmd.find("\n", i)
            end = n if end == -1 else end
            out.append(cmd[i:end])      # a comment: no continuation in it
            i = end - 1
        elif c == "<" and cmd[i:i + 2] == "<<" and cmd[i:i + 3] != "<<<":
            # The delimiter word as bash reads it (``<<\\EOF``, ``<<'E F'``):
            # a body this joiner missed had its lines joined, and a ``\\``
            # at a body line's end swallowed the delimiter line after it.
            start = _heredoc_delimiter(cmd, i)
            if start:
                tag, quoted, tabs, end = start
                pending.append((tag, quoted, tabs))
                out.append(cmd[i:end])
                i = end - 1
            else:
                out.append(c)
        elif c == "\n" and pending:
            out.append(c)               # the bodies follow, as they are
            pos = i + 1
            for tag, quoted, tabs in pending:
                pos = min(_heredoc_body(cmd, pos, tag, quoted, tabs)[1] + 1,
                          n)
            out.append(cmd[i + 1:pos])
            pending, i = [], pos - 1
        else:
            out.append(c)
        i += 1
    return "".join(out)


def eq_word_is_text(word: str, here, links=()) -> bool:
    """`NAME=value/...` (a make variable, a key=value) is text, not a path,
    unless it can open a file: it climbs with `..`, or its first part is
    a name that exists where it is used or a link the command makes."""
    first = word.split("/")[0]
    if ".." in word.split("/") or first in (links or ()):
        return False
    if here is None or is_unknown(here):
        return False                    # where it lands is not known
    if "$" in first or "`" in first:
        return True
    return not os.path.lexists(os.path.join(str(here), first))


def implicit_dirs(prog: str, args: list) -> list:
    """["."] when *prog* lists the directory it runs in because no operand
    names another one (`ls`, `du -a`, `tree`, `find -name x`)."""
    if prog in ("ls", "dir", "vdir", "tree", "du"):
        return [] if any(not a.startswith("-") for a in args) else ["."]
    if prog == "find":
        rest = list(args)
        while rest and rest[0] in ("-H", "-L", "-P"):
            rest = rest[1:]
        return ["."] if not rest or rest[0][:1] in ("-", "(", "!") else []
    return []


# ----------------------------------------------------------------- braces
#
# Words are lists of (character, quoted) pairs: a quoted or escaped `{`,
# `,` or `}` is text, as in bash. brace_table() reads the raw command so
# that quoting survives; a word seen only after shlex is expanded as if
# nothing were quoted, which can only add alternatives.

def _brace_match(s: list, i: int):
    """(index of the `}` closing the `{` at *i*, top-level comma cuts)."""
    depth, cuts, k = 0, [], i
    while k < len(s):
        c, q = s[k]
        if not q and c == "$" and k + 1 < len(s) and s[k + 1] == ("{", False):
            j, _ = _brace_match(s, k + 1)
            if j is None:
                return None, []
            k = j + 1
            continue
        if not q and c == "{":
            depth += 1
        elif not q and c == "}":
            depth -= 1
            if depth == 0:
                return k, cuts
        elif not q and c == "," and depth == 1:
            cuts.append(k)
        k += 1
    return None, []


_RANGE_RE = re.compile(
    r"(-?\d+|[A-Za-z])\.\.(-?\d+|[A-Za-z])(?:\.\.(-?\d+))?")


def _range(body: list):
    if any(q for _, q in body):
        return None
    text = "".join(c for c, _ in body)
    m = _RANGE_RE.fullmatch(text)
    if not m:
        return None
    a, b, step = m.group(1), m.group(2), abs(int(m.group(3) or 1)) or 1
    if a.lstrip("-").isdigit() and b.lstrip("-").isdigit():
        lo, hi = int(a), int(b)
        seq = range(lo, hi + 1, step) if lo <= hi else range(lo, hi - 1, -step)
        pad = any(len(x.lstrip("-")) > 1 and x.lstrip("-").startswith("0")
                  for x in (a, b))
        width = max(len(a), len(b)) if pad else 0
        vals = [str(x).zfill(width) if width else str(x)
                for x in seq[:_MAX_WORDS + 1]]     # never the whole range
    elif a.isalpha() and b.isalpha():
        lo, hi = ord(a), ord(b)
        seq = range(lo, hi + 1, step) if lo <= hi else range(lo, hi - 1, -step)
        vals = [chr(x) for x in seq[:_MAX_WORDS + 1]]
    else:
        return None
    return [[(c, False) for c in v] for v in vals]


def _expand(word: list) -> "list[str] | None":
    out: list = []

    def walk(s: list) -> bool:
        i = 0
        while i < len(s):
            c, q = s[i]
            if not q and c == "$" and i + 1 < len(s) and s[i + 1] == ("{", False):
                j, _ = _brace_match(s, i + 1)
                i = (j + 1) if j is not None else i + 2
                continue
            if not q and c == "{":
                j, cuts = _brace_match(s, i)
                if j is not None:
                    if cuts:
                        edges = [i] + cuts + [j]
                        alts = [s[edges[n] + 1:edges[n + 1]]
                                for n in range(len(edges) - 1)]
                    else:
                        alts = _range(s[i + 1:j])
                    if alts is not None:
                        return all(walk(s[:i] + alt + s[j + 1:]) for alt in alts)
            i += 1
        out.append("".join(ch for ch, _ in s))
        return len(out) <= _MAX_WORDS

    return out if walk(word) else None


def brace_expand(word: str) -> "list[str] | None":
    """Every word bash's brace expansion makes of *word*, read with no
    quoting, or None when there would be more than :data:`_MAX_WORDS`. A
    `{` that opens no expansion (unbalanced, no comma, no range, `${`)
    stays literal and the scan goes on -- `d{/{a,b}` expands its second."""
    return _expand([(c, False) for c in word])


def _raw_words(cmd: str):
    """Each shell word of *cmd* as (character, quoted) pairs."""
    word: list = []
    i, n, q = 0, len(cmd), ""
    while i < n:
        c = cmd[i]
        if q == "'":
            if c == "'":
                q = ""
            else:
                word.append((c, True))
        elif q == '"':
            if c == '"':
                q = ""
            elif c == "\\" and i + 1 < n and cmd[i + 1] in '"\\$`\n':
                word.append((cmd[i + 1], True))
                i += 1
            else:
                word.append((c, True))
        elif c == "\\" and i + 1 < n:
            word.append((cmd[i + 1], True))
            i += 1
        elif c in "'\"":
            q = c
            if c == "'" and word and word[-1] == ("$", False):
                word.pop()           # $'...': quoted all the same
        elif c in " \t\n;&|<>()":
            if word:
                yield word
            word = []
        else:
            word.append((c, False))
        i += 1
    if word:
        yield word


def brace_table(cmd: str) -> dict:
    """``{word as shlex reads it: [its brace expansions]}`` for every word
    of *cmd* with an unquoted `{`; None as the value when there are too
    many."""
    table: dict = {}
    for w in _raw_words(cmd or ""):
        if ("{", False) in w:
            table.setdefault("".join(c for c, _ in w), _expand(w))
    return table


# -------------------------------------------------------------- variables

def for_loop_values(cmd: str) -> dict:
    """``{NAME: [words]}`` for each `for NAME in WORDS; do` whose words are
    literal and whose NAME is bound nowhere else in *cmd*."""
    out: dict = {}
    for m in re.finditer(
            r"(?:^|[;&|(\s])for\s+([A-Za-z_]\w*)\s+in\s+([^;\n]*?)\s*[;\n]\s*do\b",
            cmd or ""):
        name, body = m.group(1), m.group(2)
        if "`" in body or "$" in body:
            continue
        try:
            words = shlex.split(body)
        except ValueError:
            continue
        bound = len(re.findall(rf"(?<![\w${{]){re.escape(name)}(?!\w)", cmd))
        if bound == 1 and name not in out:
            out[name] = words
    return out


def expand_vars(word: str, values) -> "tuple[list[str], bool] | None":
    """*word* with every `$NAME`/`${NAME}` replaced by each value
    ``values(NAME)`` lists, and whether a scratch variable was used. None
    when any part cannot be known: a substitution, another `$` form, a
    name ``values`` does not know, or too many combinations."""
    if "`" in word:
        return None
    if "$" not in word:
        return [word], False
    # `$1`, `$@`, `${x:-y}`, `$'...'`: unknown. A `$` before anything else
    # (`x$`, `^a$|b`) opens no expansion and is text, as in bash.
    if re.search(r"\$[0-9@*#?$!{'\"(-]", _SHELL_VAR_REF.sub("", word)):
        return None
    parts, last, scratch = [], 0, False
    for m in _SHELL_VAR_REF.finditer(word):
        name = m.group(1) or m.group(2)
        vals = values(name)
        if not vals:
            return None
        scratch = scratch or name in _SCRATCH_VARS
        parts.append([word[last:m.start()]])
        parts.append(list(vals))
        last = m.end()
    parts.append([word[last:]])
    out = [""]
    for opts in parts:
        out = [a + b for a in out for b in opts]
        if len(out) > _MAX_WORDS:
            return None
    return out, scratch


def word_places(word: str, walk, here, *, pwd=None, links=frozenset(),
                start=None, loops=None, follow: bool = True, braces=None,
                _depth: int = 0) -> list:
    """Each place *word* names once the shell has expanded it, as
    ``(text, via_scratch)``; a place that cannot be known is ``unknown``.

    *walk* is the command's ``_ShellDirWalk`` (its literal assignments,
    the names it sets opaquely, its environment); *here* the directory
    the word is used in, *pwd* the value of `$PWD` there (None: unknown).
    Known: `$HOME`, `$PWD`, `$TMPDIR`/`$TMP`/`$TEMP`, a literal
    assignment earlier in the command, the words of a literal `for`
    list. Any other `$` form, a substitution, `~-`, more than
    :data:`_MAX_WORDS` brace alternatives, `/dev/fd/N/..`, and -- when
    the command makes links -- a path through one of them or a `..`
    after a name, is unknown."""
    if any(t in word for t in ("$(", "`", "<(", ">(")):
        return [(unknown(word), False)]
    if re.match(r"^~[+-]?\d", word) or (
            "{}" in word and ("," in word or ".." in word)):
        return [(unknown(word), False)]     # the dir stack; `{}` bash reads its own way
    alts = [word]
    if "{" in word:
        more = braces[word] if braces and word in braces else brace_expand(word)
        if more is None:
            return [(unknown(word), False)]
        # Also every alternative with its leftover braces dropped: where
        # bash and this reading part ways, it is over which `{` is text.
        more += [m.replace("{", "").replace("}", "") for m in more]
        alts += [m for m in dict.fromkeys(more) if m != word]
    tainted = getattr(walk, "tainted", None)
    tainted = {"*"} if tainted is None else tainted
    env = getattr(walk, "env", {}) or {}
    assigned = getattr(walk, "vars", {}) or {}
    loops = loops or {}

    def values(name: str):
        if "*" in tainted:
            return None
        if name in loops:
            return loops[name]
        if name in tainted:
            return None
        if name in assigned:
            return None if assigned[name] is None else [assigned[name]]
        if name == "HOME":
            return [str(Path.home())]
        if name == "PWD":
            return None if pwd is None else [str(pwd)]
        if name in _SCRATCH_VARS and env.get(name):
            return [env[name]]
        return None

    out: list = []
    for alt in alts:
        if alt == "~-" or alt.startswith("~-/"):
            return [(unknown(word), False)]
        if alt == "~+" or alt.startswith("~+/"):
            if pwd is None:
                return [(unknown(word), False)]
            alt = str(pwd) + alt[2:]
        got = expand_vars(alt, values)
        if got is None:
            return [(unknown(word), False)]
        made = env.get("TMPDIR") and any(       # f=$(mktemp); ... "$f"
            assigned.get(m.group(1) or m.group(2)) == made_temp("$(mktemp)", env)
            for m in _SHELL_VAR_REF.finditer(alt))
        got = (got[0], got[1] or bool(made))
        for text in got[0]:
            if text.startswith("~") and os.path.expanduser(text) == text:
                text = "./" + text      # `~nouser/x`: bash keeps it, a relative name
            text = proc_word(text, here)
            if is_unknown(text):
                return [(text, False)]
            full = text if text.startswith(("/", "~")) or here is None \
                else str(Path(here) / text)
            if through_made_link(full, links, start):
                return [(unknown(word), False)]
            out.append((text, got[1]))
            # A link the command made, named last: it is where it points.
            for src in (links.get(Path(text.rstrip("/")).name, ())
                        if follow and isinstance(links, dict) and _depth < 2
                        else ()):
                out += word_places(src, walk, here, pwd=pwd, links=links,
                                   start=start, loops=loops, braces=braces,
                                   _depth=_depth + 1)
    return out


def inside(path: str, root) -> bool:
    """*path*, links followed, lies in *root* (links followed).

    The check itself lives in :func:`delfin.common.paths.is_within` (one
    mechanism, one place); this is its shell_reach face: an empty root or an
    unanswerable question is answered False -- not inside, so no exemption.
    One reading change, fail closed the same way: a symlink loop used to
    resolve through ``realpath`` to its own path and could read as inside;
    it now reads outside, like every other path this cannot verify.
    """
    from delfin.common.paths import is_within
    return is_within(os.path.expanduser(path), root)


# ----------------------------------------------------------------- links

_LINK_KEEPING_CP = re.compile(r"^-[A-Za-z]*[aPdrR]")


def _has_link(path: Path) -> bool:
    """*path* is a link or holds one; True too when it is too big to tell."""
    try:
        if path.is_symlink():
            return True
        if not path.is_dir():
            return False
        n = 0
        for _root, dirs, files in os.walk(path):
            for name in dirs + files:
                n += 1
                if n > _MAX_ENTRIES or os.path.islink(os.path.join(_root, name)):
                    return True
    except OSError:
        return True
    return False


def made_link_names(cmd: str, start: "Path | None") -> dict:
    """``{base name: [what it points at]}`` for the links *cmd* itself
    makes: `ln`, `cp -s`, and -- with *start* given -- a `cp`/`mv` that
    carries an existing link (or a tree holding one) to a new name,
    relative sources looked up in *start*. A `ln -s` target is given
    relative to where the command starts, like every other word."""
    from .shell_words import _split_shell_segments
    names: dict = {}
    for seg in _split_shell_segments(cmd or ""):
        try:
            argv = shlex.split(seg)
        except ValueError:
            argv = seg.split()
        while argv and (re.match(r"^[A-Za-z_]\w*=", argv[0])
                        or argv[0] in ("then", "do", "else", "{", "(", "!")):
            argv = argv[1:]
        if not argv:
            continue
        prog = Path(argv[0].lstrip("(")).name
        if prog not in ("ln", "cp", "mv"):
            continue
        opts = [a for a in argv[1:] if a.startswith("-")]
        pos = [a for a in argv[1:] if not a.startswith("-")]
        target_dir = None
        for k, a in enumerate(argv[1:-1], 1):
            if a in ("-t", "--target-directory"):
                target_dir = argv[k + 1]
                pos = [p for p in pos if p != target_dir]
        if not pos:
            continue
        srcs = pos if target_dir or len(pos) == 1 else pos[:-1]
        made = srcs if target_dir or len(pos) == 1 else [pos[-1]]
        symbolic = prog == "ln" or "--symbolic-link" in opts or any(
            re.match(r"^-[A-Za-z]*s", o) for o in opts if not o.startswith("--"))
        if not symbolic:
            if prog == "ln" or start is None:
                continue
            if not any(_has_link(Path(os.path.expanduser(s))
                                 if s.startswith(("/", "~")) else start / s)
                       for s in srcs):
                continue
        for m in made:
            name = Path(m.rstrip("/")).name
            if name in ("", ".", ".."):
                continue
            if prog == "ln" or symbolic:
                tgt = [os.path.join(os.path.dirname(m), s) if not s.startswith(
                    ("/", "~")) and not (target_dir or len(pos) == 1) else s
                    for s in srcs]
            else:
                tgt = list(srcs)
            names.setdefault(name, []).extend(tgt)
    return names


def through_made_link(path: str, links: set, start: "Path | None" = None) -> bool:
    """When the command makes links: *path* passes through one of them, or
    climbs `..` after a name (the name may be one of them). Only the part
    below *start* (where the command began) is judged: the workspace's own
    name is not a link the command made."""
    if not links:
        return False
    text = str(path)
    if start is not None and text.startswith(str(start).rstrip("/") + "/"):
        text = text[len(str(start).rstrip("/")) + 1:]
    parts = [p for p in text.split("/") if p not in ("", ".")]
    seen_name = False
    for k, part in enumerate(parts):
        if part == "..":
            if seen_name:
                return True
            continue
        if part in links and k < len(parts) - 1:
            return True
        seen_name = True
    return False


# ---------------------------------------------------- /proc/self, /dev/fd

_PROC_SELF = re.compile(r"^/proc/(?:self|thread-self)(?=/|$)")
_FD_DIR = re.compile(r"^/(?:proc/(?:self|thread-self)/fd/\d+|dev/fd/\d+|dev/std(?:in|out|err))/.")


def _squeeze(word: str) -> str:
    """`//` and `/./` collapsed, nothing else: `..` and links stay."""
    text = re.sub(r"/+", "/", word)
    while "/./" in text:
        text = text.replace("/./", "/")
    return text[:-2] if text.endswith("/.") and len(text) > 2 else text


def proc_word(word: str, here: "Path | None") -> str:
    """*word* with the links of the process's own /proc entry followed
    where the gate knows them: `/proc/self/cwd` is the directory the
    command is in, `/proc/self/root` is `/`. A descriptor used as a
    directory (`/dev/fd/3/..`) is unknown."""
    text = _squeeze(word)
    if _FD_DIR.match(text):
        return unknown(word)
    m = _PROC_SELF.match(text)
    if not m:
        return word
    rest = text[m.end():]
    task = re.match(r"^/task/\d+(?=/|$)", rest)
    if task:
        rest = rest[task.end():]
    for link, repl in (("/cwd", None), ("/root", "")):
        if rest == link or rest.startswith(link + "/"):
            if repl is None:
                if here is None or not Path(here).is_absolute():
                    return unknown(word)
                repl = str(here)
            return (repl + rest[len(link):]) or "/"
    return word


def proc_exempt(path: str) -> "bool | None":
    """For a /proc or /dev path: whether the read exemption holds, judged
    on the path as written (normpath would turn `/proc/self/cwd/../x`
    into `/proc/self/x`). None for any other path."""
    text = _squeeze(path)
    if not text.startswith(("/proc/", "/dev/")):
        return None
    if ".." in text.split("/") or _FD_DIR.match(text) or re.match(
            r"/proc/(?:self|thread-self)/(?:environ|root|cwd|mem|task)(?:/|$)",
            text):
        return False    # a process's environment and files; fd/3/.. its dir
    return None


# -------------------------------------------------------------- programs

def _short_opts(args: list, valued: str):
    """(option letter, value-or-None, index) for each short option, the
    cluster read the way getopt reads it; a valued letter takes the rest
    of its word or the next word. Long options and operands are skipped."""
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            return
        if a.startswith("-") and not a.startswith("--") and len(a) > 1:
            for k, ch in enumerate(a[1:], 1):
                if ch in valued:
                    if k + 1 < len(a):
                        yield ch, a[k + 1:], i
                    elif i + 1 < len(args):
                        yield ch, args[i + 1], i
                        i += 1
                    break
                yield ch, None, i
        i += 1


def _long_values(args: list, names: tuple) -> list:
    """Values of long options in *names*, also as unique prefixes (`--fi`)."""
    out = []
    for i, a in enumerate(args):
        if not a.startswith("--") or a == "--":
            continue
        opt, eq, val = a.partition("=")
        if len(opt) < 3 or not any(n.startswith(opt) for n in names):
            continue
        if eq:
            out.append(val)
        elif i + 1 < len(args):
            out.append(args[i + 1])
    return out


#: Programs that touch no named file -- except through these options,
#: whose value is a file of names or dates the program reads and echoes
#: back line by line in its errors: (short valued letters, short file
#: letters, long file options).
_LIST_FILE_OPTS: dict = {
    "date": ("dfrs", "f", ("--file",)),
    "file": ("fFmeP", "fm", ("--files-from", "--magic-file")),
    "wc": ("", "", ("--files0-from",)),
    "du": ("", "", ("--files0-from",)),
    "sort": ("", "", ("--files0-from",)),
}
_DIGESTS = frozenset({"md5sum", "sha1sum", "sha224sum", "sha256sum",
                      "sha384sum", "sha512sum", "b2sum", "cksum"})


def list_file_values(prog: str, args: list) -> list:
    """Files a no-file program reads through its options anyway."""
    if prog in _DIGESTS:
        if "--check" in args or any(o == "c" for o, _, _ in _short_opts(args, "")):
            return [a for a in args if not a.startswith("-")]
        return []
    spec = _LIST_FILE_OPTS.get(prog)
    if spec is None:
        return []
    valued, files, longs = spec
    out = [v for o, v, _ in _short_opts(args, valued) if o in files and v]
    return out + _long_values(args, longs)


def _script_words(args: list, valued: str, supplies: str,
                  inline: str, longs: dict, at: "list | None" = None):
    """(inline scripts, script files, operands) of a sed/awk/jq line.

    *valued*: short letters that take a value; of those, *supplies* give
    the program (so no operand is the program), *inline* give it as text.
    *longs*: ``{--option: "text" | "file" | "value"}``. *at* collects
    the positions of the inline scripts."""
    at = [] if at is None else at
    scripts, files, operands, op_at = [], [], [], []
    supplied = False
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            operands += args[i + 1:]
            op_at += range(i + 1, len(args))
            break
        if a.startswith("--") and len(a) > 2:
            opt, eq, val = a.partition("=")
            kind = longs.get(opt)
            if kind and not eq and i + 1 < len(args):
                val, i = args[i + 1], i + 1
            if kind == "text":
                at.append(i)
                scripts.append(val)
                supplied = True
            elif kind == "file":
                files.append(val)
                supplied = True
            i += 1
            continue
        if a.startswith("-") and len(a) > 1:
            for k, ch in enumerate(a[1:], 1):
                if ch in valued:
                    val = a[k + 1:]
                    if not val and i + 1 < len(args):
                        val, i = args[i + 1], i + 1
                    if ch in supplies:
                        supplied = True
                        if ch in inline:
                            at.append(i)
                        (scripts if ch in inline else files).append(val)
                    break
            i += 1
            continue
        operands.append(a)
        op_at.append(i)
        i += 1
    if not supplied and operands:
        scripts.append(operands.pop(0))
        at.append(op_at[0])
    return scripts, files, operands


def _read_script_file(name: str, here, within) -> "str | None":
    """The program in file *name*: its text, "" when there is no such file
    (the program cannot run), None when it cannot be read here -- too big,
    unreadable, or outside *within* (the gate reads no file the command
    has not yet been allowed to)."""
    p = Path(os.path.expanduser(name))
    if not p.is_absolute():
        if here is None:
            return None
        p = Path(here) / p
    try:
        if not p.exists():
            return ""
        if within is None or not inside(str(p), within) or (
                p.stat().st_size > 256_000):
            return None
        return p.read_text(errors="replace")
    except OSError:
        return None


_SED_SIMPLE = set("=dDgGhHlnNpPqQxzF")


def _sed_skip_regex(s: str, i: int, delim: str) -> int:
    """Index after the closing *delim* of a sed regex starting at *i*."""
    while i < len(s):
        c = s[i]
        if c == "\\":
            i += 2
            continue
        if c == "\n":
            return -1
        if c == delim:
            return i + 1
        i += 1
    return -1


def sed_script_files(script: str):
    """(files read, files written, opaque) of one sed script. Opaque: the
    script runs a command (`e`, `s///e`) or does not parse."""
    reads, writes = [], []
    s, i, n = script, 0, len(script)

    def to_eol(k: int) -> tuple:
        end = s.find("\n", k)
        end = n if end < 0 else end
        return s[k:end], end

    while i < n:
        c = s[i]
        if c in " \t\n;}{!":
            i += 1
            continue
        if c == "#":
            i = to_eol(i)[1]
            continue
        # address(es)
        for _ in range(2):
            m = re.match(r"\d+(?:~\d+)?|\$|[+~]\d+", s[i:])
            if m:
                i += m.end()
            elif i < n and (s[i] == "/" or (s[i] == "\\" and i + 1 < n)):
                d = s[i] if s[i] == "/" else s[i + 1]
                i = _sed_skip_regex(s, i + (1 if s[i] == "/" else 2), d)
                if i < 0:
                    return reads, writes, True
                while i < n and s[i] in "IM":
                    i += 1
            else:
                break
            while i < n and s[i] in " \t":
                i += 1
            if i < n and s[i] == ",":
                i += 1
                while i < n and s[i] in " \t":
                    i += 1
                continue
            break
        while i < n and s[i] in " \t!":
            i += 1
        if i >= n:
            break
        c = s[i]
        i += 1
        if c in "{};\n":
            continue
        if c in _SED_SIMPLE:
            while i < n and s[i].isdigit():
                i += 1
            continue
        if c in "aic":
            text, i = to_eol(i)
            while text.endswith("\\") and i < n:
                text, i = to_eol(i + 1)
            continue
        if c in ":btTv":
            m = re.match(r"[^;\n]*", s[i:])
            i += m.end()
            continue
        if c in "rRwW":
            name, i = to_eol(i)
            name = name.strip()
            if not name:
                return reads, writes, True
            (reads if c in "rR" else writes).append(name)
            continue
        if c == "e":
            return reads, writes, True
        if c in "sy":
            if i >= n or s[i] in "\n\\":
                return reads, writes, True
            d = s[i]
            i = _sed_skip_regex(s, i + 1, d)
            if i < 0:
                return reads, writes, True
            i = _sed_skip_regex(s, i, d)
            if i < 0:
                return reads, writes, True
            if c == "y":
                continue
            while i < n and (s[i] in "gpiImM" or s[i].isdigit()):
                i += 1
            if i < n and s[i] == "e":
                return reads, writes, True
            if i < n and s[i] == "w":
                name, i = to_eol(i + 1)
                if not name.strip():
                    return reads, writes, True
                writes.append(name.strip())
            continue
        return reads, writes, True
    return reads, writes, False


_AWK_STRING = re.compile(r'"(?:[^"\\\n]|\\.)*"')


def _awk_code(program: str) -> str:
    """*program* with its strings and comments blanked to `S`/spaces."""
    text = re.sub(r"#[^\n]*", " ", _AWK_STRING.sub('"S"', program))
    return text


_STDIN_RUNNERS = re.compile(
    r"^\s*(?:\S*/)?(?:sh|bash|zsh|dash|ksh|csh|tcsh|fish|xargs|parallel|"
    r"python[0-9.]*|perl|ruby|node|php|lua|tclsh|awk|gawk|mawk|sed|env|"
    r"eval|exec|source|nohup|timeout|nice)(?:\s|$)")


def _runs_its_input(cmd: str) -> bool:
    """*cmd* reads commands, or the arguments of one, from its input."""
    return bool(_STDIN_RUNNERS.match(cmd))


def awk_program_reach(program: str):
    """(files read, files written, commands run, reads unknown, writes
    unknown) of one awk program.

    A file or command named by ONE string literal is returned:
    `getline < "f"`, `print > "f"`, `system("c")`, `"c" | getline`,
    `print | "c"`. Named by anything else, or by an ARGV/ARGC assignment
    or `@include`, the read is unknown; by anything else, or a coprocess
    `|&`, an indirect `@f()` call or `@load`, the write is unknown."""
    reads, writes, cmds = [], [], []
    r_unk = w_unk = False
    code = _awk_code(program)
    strings = _AWK_STRING.findall(program)

    def literal(text: str, at: int):
        """The string literal *text* is (blanked code from *at*), or None."""
        if re.fullmatch(r'\(?\s*"S"\s*\)?', text.strip()):
            idx = code[:at + text.index('"S"')].count('"S"')
            try:
                return json.loads(strings[idx])
            except (IndexError, ValueError):
                return None
        return None

    def stmt_end(k: int) -> int:
        while k < len(code) and code[k] not in ";\n}":
            k += 1
        return k

    if (re.search(r"\bARGV\s*\[[^\]]*\]\s*=(?!=)", code)
            or re.search(r"\bARGC\s*(?:\+\+|--|[-+*/%^]?=(?!=))", code)
            or re.search(r"(?:\+\+|--)\s*ARGC\b", code)
            or "@include" in code):
        r_unk = True
    if "|&" in code or re.search(r"@(?!include\b|namespace\b)\w", code):
        w_unk = True
    for m in re.finditer(r"\bgetline\b[^;\n}<|]*<", code):
        end = stmt_end(m.end())
        f = literal(re.split(r"[)>]\s*[<>=!]|\)\s*$", code[m.end():end])[0], m.end())
        r_unk = r_unk or f is None
        reads += [f] if f is not None else []
    for m in re.finditer(r"\bsystem\s*\(", code):
        depth, k = 1, m.end()
        while k < len(code) and depth:
            depth += {"(": 1, ")": -1}.get(code[k], 0)
            k += 1
        c = literal(code[m.end():k - 1], m.end())
        w_unk = w_unk or c is None
        cmds += [c] if c is not None else []
    for m in re.finditer(r"(?<!\|)\|\s*getline\b", code):
        head = code[:m.start()].rstrip()
        lead = head[:-3].rstrip()[-1:] if head.endswith('"S"') else "x"
        c = literal('"S"', len(head) - 3) if lead in "({;=,\n!&" else None
        w_unk = w_unk or c is None
        cmds += [c] if c is not None else []
    for m in re.finditer(r"\bprintf?\b", code):
        depth, k = 0, m.end()
        while k < len(code) and code[k] not in ";\n}":
            ch = code[k]
            depth += {"(": 1, "[": 1, ")": -1, "]": -1}.get(ch, 0)
            if ch in "|>" and depth <= 0 and code[k + 1:k + 2] != "|":
                k += 2 if code[k + 1:k + 2] == ">" else 1
                end = stmt_end(k)
                target = literal(code[k:end], k)
                if target is None or (ch == "|" and _runs_its_input(target)):
                    w_unk = True             # the printed text is the program
                else:
                    (cmds if ch == "|" else writes).append(target)
                break
            k += 1
    return reads, writes, cmds, r_unk, w_unk


_JQ_VALUED = {"--arg": 2, "--argjson": 2, "--slurpfile": 1, "--rawfile": 1,
              "--indent": 1, "-L": 1, "--library-path": 1}


def program_text(prog: str, args: list) -> set:
    """Positions in *args* of a sed, awk or jq line that hold program text,
    not paths: scripts given by -e/--expression (sed), the awk program,
    a jq filter and its `--arg` names and values. A sed script given as
    the first operand is left to the caller, which may have blanked it
    (_pattern_blanked) -- counting operands here would then name a file."""
    at: list = []
    if prog in ("sed", "gsed"):
        args = _sed_longs(args)         # same length: positions still hold
        _script_words(args, "efl", "ef", "e", {
            "--expression": "text", "--file": "file"}, at)
        return set(at) if any(
            re.match(r"-[A-Za-z]*[ef]|--(expression|file)(=|$)", a)
            for a in args[:args.index("--") if "--" in args else None]
        ) else set()
    if prog in ("awk", "gawk", "mawk", "nawk"):
        _script_words(args, "fFvEeil", "fEe", "e", {
            "--source": "text", "--file": "file", "--exec": "file"}, at)
        return set(at)
    if prog not in ("jq", "gojq", "yq") or any(
            a.startswith("-") and "=" in a for a in args):
        return set()                    # `--rawfile=x f`: not jq's own syntax
    out, i, filt = set(), 0, any(a in ("-f", "--from-file") for a in args)
    while i < len(args):
        a = args[i]
        if a in _JQ_VALUED:
            n = _JQ_VALUED[a]
            if a in ("--arg", "--argjson", "--slurpfile", "--rawfile"):
                out.add(i + 1)              # the name
            if a in ("--arg", "--argjson"):
                out.add(i + 2)              # the value
            i += 1 + (2 if a in ("--arg", "--argjson", "--slurpfile",
                                 "--rawfile") else n)
            continue
        if a == "--":
            break
        if not a.startswith("-") and not filt:
            out.add(i)
            filt = True
        i += 1
    return out


def _long_option(word: str, option: str, least: int = 1) -> bool:
    """Whether *word* spells the long *option* or an abbreviation of it
    that getopt accepts (``--in`` for ``--in-place``), with or without
    ``=VALUE``; *least* letters keep an ambiguous prefix out."""
    name = word.partition("=")[0][2:]
    return (word.startswith("--") and len(name) >= least
            and option.startswith(name))


def _sed_longs(args: list) -> list:
    """*args* with every abbreviation of ``--expression``/``--file``
    written out, so the parsers that know only the full names see them."""
    out = []
    for a in args:
        _, eq, val = a.partition("=")
        for full, least in (("expression", 1), ("file", 2)):
            if a != "--" and _long_option(a, full, least):
                a = f"--{full}{eq}{val}"
                break
        out.append(a)
    return out


def _perl_switch_end(word: str, k: int) -> int:
    """Where the perl switch at ``word[k]`` ends: -l and -0 take only the
    digits after them (``-l``, ``-0777``, ``-0x1F``)."""
    pattern = r"x[0-9A-Fa-f]*|[0-7]*" if word[k] == "0" else r"[0-7]*"
    return k + 1 + re.match(pattern, word[k + 1:]).end()


def in_place_edit(prog: str, args: list) -> bool:
    """Whether a sed or perl line rewrites its files in place: an ``i``
    anywhere in a short-option cluster (``-i``, ``-i.bak``, ``-Ei``,
    ``-ni``, ``-pi``), sed's ``--in-place`` and its abbreviations, BSD
    sed's ``-I``. The letters after a switch that takes the rest of the
    word as its value are that value (``-es/i/x/``), not switches."""
    sed = prog in ("sed", "gsed")
    for a in args:
        if a == "--":
            break
        if sed and _long_option(a, "in-place", 2):
            return True
        if a.startswith("--") or not a.startswith("-"):
            continue
        word, k = a[1:], 0
        while k < len(word):
            ch = word[k]
            if ch == "i" or (sed and ch == "I"):
                return True
            if ch in ("efl" if sed else "eEMmICxdD"):
                break
            k = k + 1 if sed or ch not in "l0" else _perl_switch_end(word, k)
    return False


def _perl_operands(args: list) -> list:
    """The operands of a perl line that are files: not switches, not the
    program of an -e/-E (attached or the next word), and not the first
    operand when no -e/-E gave the program (that one is the script)."""
    ops, i, supplied = [], 0, False
    while i < len(args):
        a = args[i]
        if a == "--":
            ops += args[i + 1:]
            break
        if a.startswith("-") and len(a) > 1:
            word, k = a[1:], 0
            while k < len(word):
                ch = word[k]
                if ch in "eE":
                    supplied = True
                    if k + 1 == len(word):
                        i += 1              # the program is the next word
                    break
                if ch in "iMmICxdD":
                    break                   # the rest of the word is a value
                k = _perl_switch_end(word, k) if ch in "l0" else k + 1
            i += 1
            continue
        ops.append(a)
        i += 1
    return ops if supplied else ops[1:]


def in_place_files(prog: str, args: list) -> list:
    """The files `sed -i` / `perl -i` rewrite: the operands that are not
    options, not program text, and not the first operand when no
    -e/-f/--expression/--file gave the program (that one is the script)."""
    if prog in ("sed", "gsed"):
        return _script_words(_sed_longs(args), "efl", "ef", "e", {
            "--expression": "text", "--file": "file"})[2]
    return _perl_operands(args)


def program_reach(prog: str, args: list, here: "Path | None", within=None):
    """(reads, writes, commands run, reads unknown, writes unknown) that
    sed, awk or jq take from their PROGRAM text and program options, for
    one command. A command is a shell line the caller judges like `sh -c`."""
    reads: list = []
    writes: list = []
    cmds: list = []
    r_unk = w_unk = False
    if prog in ("sed", "gsed"):
        scripts, files, _ = _script_words(
            _sed_longs(args), "efl", "ef", "e",
            {"--expression": "text", "--file": "file"})
    elif prog in ("awk", "gawk", "mawk", "nawk"):
        scripts, files, operands = _script_words(
            args, "fFvEeil", "fEe", "e",
            {"--source": "text", "--file": "file", "--exec": "file",
             "--include": "value", "--load": "value"})
        opts = list(_short_opts(args, "fFvEeil"))
        includes = [v for o, v, _ in opts if o == "i"] + _long_values(
            args, ("--include",))
        if [v for o, v, _ in opts if o == "l"] or _long_values(args, ("--load",)):
            w_unk = True             # a compiled extension runs as code
        for v in includes:
            if v == "inplace":
                writes += [a for a in operands if not re.match(r"^\w+=", a)]
            else:
                files.append(v)
        for a in args:               # -oFILE, -pFILE, -dFILE write FILE
            if a == "--" or not a.startswith("-") or a.startswith("--"):
                continue
            for k, ch in enumerate(a[1:], 1):
                if ch in "fFvEeil":
                    break
                if ch in "odp":
                    if a[k + 1:]:
                        writes.append(a[k + 1:])
                    break
    elif prog in ("jq", "gojq"):
        words = [a for a in args if not a.startswith("-")]
        if any(re.search(r'\b(?:import|include)\s*"', w) for w in words) or any(
                a.startswith(("-L", "--library-path")) for a in args):
            r_unk = True
        return reads, writes, cmds, r_unk, w_unk
    else:
        return reads, writes, cmds, r_unk, w_unk
    for f in files:
        body = _read_script_file(f, here, within)
        if body is None:
            r_unk = w_unk = True     # a program nobody can read may do anything
        else:
            scripts.append(body)
    for s in scripts:
        if prog in ("sed", "gsed"):
            r, w, opaque = sed_script_files(s)
            reads += r
            writes += w
            w_unk = w_unk or opaque
        else:
            r, w, c, ru, wu = awk_program_reach(s)
            reads, writes, cmds = reads + r, writes + w, cmds + c
            r_unk, w_unk = r_unk or ru, w_unk or wu
    return reads, writes, cmds, r_unk, w_unk


# ------------------------------------------------- recursive link readers

def _cluster_has(args: list, letters: str, longs: tuple = ()) -> bool:
    for a in args:
        if a == "--":
            return False
        if a.startswith("--"):
            if a.split("=", 1)[0] in longs:
                return True
        elif a.startswith("-") and any(ch in a[1:] for ch in letters):
            return True
    return False


def link_following_roots(prog: str, args: list,
                         here: "Path | None" = None) -> "list[str] | None":
    """The directories a reader walks while FOLLOWING links, or None when
    it follows none: `grep -R`, `rg -L`, `find -L`/`-follow`, `du -L`,
    `tree -l`, `ls -RL`, `cp -rL`."""
    operands = [a for a in args if not a.startswith("-")]
    if prog in ("grep", "egrep", "fgrep"):
        if not _cluster_has(args, "R", ("--dereference-recursive",)):
            return None
    elif prog == "rg":
        if not _cluster_has(args, "L", ("--follow",)):
            return None
    elif prog == "find":
        if not ({"-L", "-follow"} & set(args)):
            return None
        operands = []
        for a in args:
            if a in ("-L", "-H", "-P"):
                continue
            if a.startswith(("-", "(", "!")):
                break
            operands.append(a)
    elif prog == "du":
        if not _cluster_has(args, "L", ("--dereference",)):
            return None
    elif prog == "tree":
        if "-l" not in args:
            return None
    elif prog == "ls":
        if not (_cluster_has(args, "R", ("--recursive",))
                and _cluster_has(args, "L", ("--dereference",))):
            return None
    elif prog == "cp":
        if not (_cluster_has(args, "rRa", ("--recursive", "--archive"))
                and _cluster_has(args, "L", ("--dereference",))):
            return None
        operands = operands[:-1]
    else:
        return None
    if prog in ("grep", "egrep", "fgrep", "rg") and not any(
            os.path.exists(os.path.join(str(here or "."), os.path.expanduser(o)))
            for o in operands):
        operands = operands + ["."]        # the pattern alone: the cwd is read
    return operands or ["."]


def links_under(directory: Path) -> "list[str] | None":
    """Every link a walk that follows links meets below *directory*, or
    None when there are more than :data:`_MAX_ENTRIES` entries to look at."""
    try:
        start = Path(directory)
        if not start.is_dir():
            return []
    except OSError:
        return []
    found: list = []
    seen: set = set()
    stack = [str(start)]
    n = 0
    while stack:
        d = stack.pop()
        try:
            real = os.path.realpath(d)
            if real in seen:
                continue
            seen.add(real)
            entries = list(os.scandir(d))
        except OSError:
            continue
        for e in entries:
            n += 1
            if n > _MAX_ENTRIES:
                return None
            try:
                if e.is_symlink():
                    found.append(e.path)
                    if e.is_dir():
                        stack.append(e.path)
                elif e.is_dir(follow_symlinks=False):
                    stack.append(e.path)
            except OSError:
                continue
    return found


# ----------------------------------------------------------- redirections

def input_redirections(segment: str) -> tuple:
    """(*segment* with its input redirections blanked, their files).

    `<F`, `0<F`, `3<F`, `<>F` and `3<&F`, attached to a word or not
    (`cat<F`): the shell opens F whatever the word around it. A here-doc
    (`<<`), a here-string (`<<<`), process substitution (`<(`) and a
    descriptor copy (`<&3`, `<&-`) open no file. Text in `[[ ]]` and
    `(( ))` is a comparison."""
    text = segment
    hide = list(text)
    for m in re.finditer(r"\[\[.*?\]\]|\(\(.*?\)\)", text, re.S):
        for k in range(m.start(), m.end()):
            hide[k] = " "
    scan = "".join(hide)
    out = list(text)
    files: list = []
    i, q, n = 0, "", len(scan)
    while i < n:
        c = scan[i]
        if q:
            if c == "\\" and q == '"':
                i += 2
                continue
            if c == q:
                q = ""
            i += 1
            continue
        if c == "\\":
            i += 2
            continue
        if c in "'\"":
            q = c
            i += 1
            continue
        if c != "<":
            i += 1
            continue
        if scan[i + 1:i + 2] == "<":
            i += 3 if scan[i + 2:i + 3] == "<" else 2
            continue
        if scan[i + 1:i + 2] == "(":
            i += 1
            continue
        start = i
        k = i - 1
        while k >= 0 and scan[k].isdigit():
            k -= 1
        if k < i - 1 and (k < 0 or scan[k] in " \t(;&|{"):
            start = k + 1
        j = i + 1
        if scan[j:j + 1] == ">":
            j += 1
        dup = scan[j:j + 1] == "&"
        if dup:
            j += 1
        while j < n and scan[j] in " \t":
            j += 1
        w, wq = j, ""
        while w < n:
            ch = scan[w]
            if wq:
                if ch == wq:
                    wq = ""
            elif ch in "'\"":
                wq = ch
            elif ch == "\\":
                w += 1
            elif ch in " \t\n;&|<>()":
                break
            w += 1
        raw = text[j:w]
        try:
            word = " ".join(shlex.split(raw)) if raw else ""
        except ValueError:
            word = raw
        if word and not (dup and re.fullmatch(r"\d+-?|-", word)):
            files.append(word)
        for k in range(start, w):
            out[k] = " "
        i = w
    return "".join(out), files


# ------------------------------------------------------------ the dialog

def unknown_read_refusal(perms, cmd: str, path) -> "str | None":
    """Ask about a read whose place cannot be known before the command
    runs, or refuse it where nobody can answer. A yes lets this command
    run and opens nothing for the session. Returns the refusal JSON."""
    from . import api_client as _ac
    word = str(path)[len(str(UNRESOLVED_DIR)) + 1:] or "?"
    why = (f"this command reads '{word}', and where that leads cannot be "
           "known before it runs (a variable, a substitution, a directory "
           "the command changes into, a link it makes itself, or a file "
           "named inside a sed/awk/jq program).")
    if getattr(perms, "scope_locked", False) or perms.confirm_callback is None:
        _ac._record_security_event(
            "shell_read_unresolved", "bash", cmd[:80], blocked=True)
        return json.dumps({"error": (
            f"blocked: {why} Name the file literally, relative to the "
            "workspace, or ask the user.")})
    preview = ("[UNRESOLVED SHELL READ]\n" + why[0].upper() + why[1:]
               + f"\n\n  {_ac._scrub._redact_tool_result(cmd)[:400]}\n\n"
               "Approving lets this one command run; it opens no directory.")
    try:
        ok = _ac._ask_confirm(perms, "read_file", {"path": word}, preview)
    except Exception as exc:
        return json.dumps({"error": f"confirm_callback raised: {exc}"})
    if ok:
        return None
    if _ac._DocToolExecutor._confirm_timed_out(perms):
        return json.dumps({"error": (
            f"read of '{word}' TIMED OUT -- the user is away, this is NOT a "
            "denial. Continue with work inside your workspace.")})
    return json.dumps({"error": (
        f"blocked: the user declined this command: {why} Do not reach it "
        "another way; ask the user what to use instead.")})


def ephemeral_sink(path, workspace) -> bool:
    """True for a pseudo-device or scratch space OUTSIDE the workspace.

    Judged on the path as the kernel resolves it: `/dev/../home/x` and
    `/tmp/link/x` are where they lead, not where they start. A device is
    one of the named sinks; `/dev/sda` is not one."""
    from . import api_client as _ac
    _SAFE_DEVICES = _ac._SAFE_DEVICES
    scratch = ({r.rstrip("/") for r in _ac._BASH_SCRATCH_PREFIXES if r != "/dev/"}
               | set(_ac._BASH_SCRATCH_EXACT) | {"/dev/shm"})
    try:
        text = str(path)
        if ".." not in text.split("/") and (
                _squeeze(text) in _SAFE_DEVICES
                or re.fullmatch(r"/dev/fd/\d+", _squeeze(text))):
            return True
        roots = {os.path.realpath(r) for r in scratch}
        if not any(is_within(text, r) for r in roots):
            return False
        # A workspace in scratch revokes the sink; one whose place cannot be
        # told may lie there, so it revokes it too.
        return workspace is None or not any(
            is_within_or_unknown(str(workspace), r) for r in roots)
    except Exception:  # best-effort: no sink, so the write is gated
        return False
