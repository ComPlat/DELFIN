"""What one shell word names once bash has expanded it.

The read and write scanners of :mod:`api_client` turn a command into the
paths it touches. Bash expands a word before any program sees it: braces
first (``~/.{ssh,x}/id`` is two paths), then the tilde, then the glob. A
scanner that judges the written word judges a path nobody opens: ``cat
~/.{netrc,x}`` read ``~/.netrc`` past every check that looked for
``.netrc``. This module expands the word first, so every path the shell
will open is judged on its own. (:mod:`shell_words` splits a command line
into words; this module is the next step, and the one that looks at the
filesystem.)

* :func:`brace_expand` -- the words a brace expression stands for.
* :func:`visible` -- ``$'..'``, ``$".."`` and ``${X:-path}`` spelled as
  the text bash makes of them.
* :func:`read_words` -- the paths a read of one word reaches: ``~+``,
  braces expanded, a glob replaced by its matches or the directory it
  reads.
* :func:`attached_option_path` -- ``-f/etc/x`` names ``/etc/x``.
* :func:`listed_file_reads` -- an option whose value is a file the
  program prints back (``date -f``, ``file -f``, ``wc --files0-from``).
* :func:`is_option_value` -- a delimiter (``cut -d/``, ``awk -F/``) is
  text, not a path.
"""

from __future__ import annotations

import glob as _glob
import os
import re
from typing import Optional

#: The most words one brace expression may stand for. A larger expansion
#: cannot be listed; its caller judges :data:`UNLISTABLE` instead.
BRACE_LIMIT = 256
#: Judged in place of an expansion too large to list: the filesystem root,
#: which every gate refuses unasked.
UNLISTABLE = "/"
#: The most matches a glob is judged by one by one; past it, the directory
#: the glob reads is judged instead.
GLOB_LIMIT = 200

_SEQ = re.compile(r"^(-?\d+|[A-Za-z])\.\.(-?\d+|[A-Za-z])(?:\.\.(-?\d+))?$")


class _TooMany(Exception):
    pass


def _padded(text: str) -> bool:
    digits = text.lstrip("-")
    return len(digits) > 1 and digits.startswith("0")


def _sequence(body: str) -> Optional[list[str]]:
    """``1..3`` / ``a..c`` / ``01..10..2`` as bash lists it, or None."""
    m = _SEQ.match(body)
    if not m:
        return None
    a, b = m.group(1), m.group(2)
    step = abs(int(m.group(3) or 1)) or 1
    if a.isalpha() != b.isalpha():
        return None
    lo, hi = (ord(a), ord(b)) if a.isalpha() else (int(a), int(b))
    if abs(hi - lo) // step + 1 > BRACE_LIMIT:
        raise _TooMany
    rng = range(lo, hi + 1, step) if lo <= hi else range(lo, hi - 1, -step)
    if a.isalpha():
        return [chr(c) for c in rng]
    width = max(len(a), len(b)) if (_padded(a) or _padded(b)) else 0
    return [str(n).zfill(width) if width else str(n) for n in rng]


def _close(word: str, i: int) -> tuple[int, list[int]]:
    """The index of the ``}`` matching the ``{`` at *i* (-1: none) and the
    top-level commas between them."""
    j, depth, commas = i + 1, 1, []
    while j < len(word):
        ch = word[j]
        if ch == "\\":
            j += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if not depth:
                return j, commas
        elif ch == "," and depth == 1:
            commas.append(j)
        j += 1
    return -1, commas


def _expand(word: str) -> list[str]:
    i = 0
    while i < len(word):
        if word[i] == "\\":
            i += 2
            continue
        if word[i] != "{" or (i and word[i - 1] == "$"):
            i += 1
            continue
        close, commas = _close(word, i)
        if close < 0:
            return [word]                  # unbalanced: bash leaves it
        if commas:
            bounds = [i] + commas + [close]
            parts = [word[bounds[k] + 1:bounds[k + 1]]
                     for k in range(len(bounds) - 1)]
        else:
            parts = _sequence(word[i + 1:close])
            if parts is None:              # `{x}`, `{}`: literal
                i += 1
                continue
        out: list[str] = []
        for part in parts:
            out.extend(_expand(word[:i] + part + word[close + 1:]))
            if len(out) > BRACE_LIMIT:
                raise _TooMany
        return out
    return [word]


def brace_expand(word: str) -> Optional[list[str]]:
    """The words *word* stands for after bash's brace expansion, in bash's
    order; ``[word]`` when it holds none. None when the expansion has more
    than :data:`BRACE_LIMIT` words. ``${...}`` is a parameter, not a brace
    expression. A brace a quote made literal is expanded too: the scanners
    see words after their quotes are gone, and one path too many is judged
    rather than one too few. Never raises."""
    if "{" not in word:
        return [word]
    try:
        return _expand(word)
    except (_TooMany, RecursionError):
        return None


def glob_root(word: str) -> str:
    """The directory a glob reads: everything before its first wildcard
    component. `/data/run*/x.out` reads /data."""
    keep = []
    for part in word.split("/"):
        if any(c in part for c in "*?["):
            break
        keep.append(part)
    root = "/".join(keep)
    return root or ("/" if word.startswith("/") else ".")


_ANSI_C = re.compile(r"\$'((?:[^'\\]|\\.)*)'")
_LOCALE = re.compile(r'\$"')
_DEFAULT = re.compile(r"\$\{[A-Za-z_][A-Za-z0-9_]*:?[-=?+]([^{}$`]*)\}")


def _ansi_c(m: "re.Match") -> str:
    try:
        text = m.group(1).encode("latin-1", "backslashreplace").decode(
            "unicode_escape")
    except Exception:
        return "/"                 # undecodable: judged as the root
    return "'" + text.replace("'", "'\\''") + "'"


def visible(segment: str) -> str:
    """*segment* with the words bash rewrites spelled as what they name:
    ``$'\\x2fetc'`` as ``'/etc'``, ``$"x"`` as ``"x"``, and
    ``${X:-/p}`` (also ``-``, ``=``, ``?``, ``+``) as its word ``/p``, the
    path the command reads when X is unset. Without this the scanners
    skipped every such word as a variable."""
    if "$" not in segment:
        return segment
    segment = _ANSI_C.sub(_ansi_c, segment)
    segment = _LOCALE.sub('"', segment)
    return _DEFAULT.sub(lambda m: m.group(1), segment)


def read_words(word: str, here: Optional[str] = None) -> list[str]:
    """The paths a program reads when the shell hands it *word*.

    Braces are expanded (:func:`brace_expand`; too many: :data:`UNLISTABLE`).
    A glob becomes its matches -- each judged as the file it is, a link
    where it points -- when there are 1 to :data:`GLOB_LIMIT` of them;
    otherwise the directory it reads (:func:`glob_root`), as before. A
    relative glob is matched against *here*; with no *here* it stays the
    relative directory it reads. Matches come back absolute."""
    if word.startswith(("~+", "~-")):      # $PWD, $OLDPWD
        word = (str(here) + word[2:]) if word[1] == "+" and here else UNLISTABLE
    words = brace_expand(word)
    if words is None:
        return [UNLISTABLE]
    out: list[str] = []
    for w in words:
        if not any(c in w for c in "*?["):
            out.append(w)
            continue
        pattern = os.path.expanduser(w)
        if not os.path.isabs(pattern):
            if here is None:
                out.append(glob_root(w))
                continue
            pattern = os.path.join(str(here), pattern)
        try:
            found = _glob.glob(pattern)
        except Exception:
            found = []
        out.extend(found if 0 < len(found) <= GLOB_LIMIT else [glob_root(w)])
    return out


def attached_option_path(token: str) -> str:
    """The path value written onto a short option, or ``""``.

    Input: one shell token. Output: the path-shaped remainder of a token
    that begins with ``-``, written with no separator (``-f/etc/x`` ->
    ``/etc/x``, ``-f./pats.txt`` -> ``./pats.txt``, ``-I~/inc`` ->
    ``~/inc``), else ``""``. Semantics: a short option takes its value
    attached or as the next word, and both spellings reach the same file;
    the scanners saw only the spaced one. Only a remainder that OPENS a
    path (``/``, ``./``, ``../``, ``~/``) counts, so a flag cluster
    (``-rn``), a count (``-A3``) and a separator (``-t:``) yield nothing.
    ``--opt=value`` is not this shape and is read by the callers
    themselves. A regex pattern that happens to look like a path
    (``grep -e/usr/bin``) is reported as one: extra friction, never a
    silent miss. Never raises.
    """
    if not token.startswith("-") or token in ("-", "--") or "=" in token:
        return ""
    body = token.lstrip("-")
    for i in range(len(body)):
        rest = body[i:]
        if rest.startswith(("/", "./", "../", "~/")):
            return rest
    return ""


#: Options whose value is a file the program opens and prints back (in an
#: error message or as data), though the program reads no file operand.
_LISTED_FILE = {
    "date": ("f", ("file",)),
    "file": ("fm", ("files-from", "magic-file")),
    "wc": ("", ("files0-from",)),
    "du": ("", ("files0-from",)),
    "sort": ("", ("files0-from",)),
}


def listed_file_reads(prog: str, args: list[str]) -> list[str]:
    """The files *prog*'s options name for it to read (:data:`_LISTED_FILE`),
    a long option matched by any prefix of it, as getopt matches one."""
    shorts, longs = _LISTED_FILE.get(prog, ("", ()))
    out: list[str] = []
    for i, a in enumerate(args):
        nxt = args[i + 1] if i + 1 < len(args) else ""
        if a.startswith("--") and len(a) > 2:
            name, eq, value = a[2:].partition("=")
            if any(full.startswith(name) for full in longs):
                out.append(value if eq else nxt)
        elif a[:1] == "-" and a[1:2] and a[1] in shorts:
            out.append(a[2:] or nxt)
    return [v for v in out if v]


#: Short options whose value is a delimiter or a separator, never a file.
_DELIMITER_OPTS = {"cut": "d", "paste": "d", "join": "t", "sort": "t",
                   "column": "so", "awk": "F", "gawk": "F", "mawk": "F",
                   "nawk": "F"}


def is_option_value(prog: str, args: list[str], i: int) -> bool:
    """Whether ``args[i]`` is a delimiter option with its value attached
    (``cut -d/``) or the value after a spaced one (``cut -d /``): text,
    not a path."""
    letters = _DELIMITER_OPTS.get(prog, "")
    a = args[i]
    if not letters:
        return False
    if len(a) > 2 and a[0] == "-" and a[1] in letters:
        return True
    return i > 0 and args[i - 1] in ["-" + c for c in letters]
