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
* :func:`is_option_value` -- a one-character delimiter attached to its
  option (``cut -d/``, ``awk -F/``) is text, not a path.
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


def read_words(word: str, here: Optional[str] = None,
               quoted: Optional[dict] = None) -> list[str]:
    """The paths a program reads when the shell hands it *word*.

    Braces are expanded (:func:`brace_expand`; too many: :data:`UNLISTABLE`).
    Quoted and escaped braces stay text (*quoted*). A glob becomes its
    matches -- each judged as the file it is, a link where it points --
    when there are 1 to :data:`GLOB_LIMIT` of them; with none, the
    directory it reads (:func:`glob_root`), as before; with more,
    :data:`UNLISTABLE`. A word in *quoted* (:func:`quoted_words`) is never
    matched: the shell does not glob a quoted pattern, so it is judged as
    the directory it names (:func:`glob_root`), as before. A
    relative glob is matched against *here*; with no *here* it stays the
    relative directory it reads. Matches come back absolute."""
    quoted = quoted or {}
    if word.startswith(("~+", "~-")):      # $PWD, $OLDPWD
        word = (str(here) + word[2:]) if word[1] == "+" and here else UNLISTABLE
    # A quoted word expands as its raw token did (quoted_words): a quoted
    # or escaped brace stays in the word bash hands over.
    words = quoted[word] if word in quoted else brace_expand(word)
    words = [UNLISTABLE] if words is None else words
    if (word, "twin") in quoted:        # quoted once, bare once: both
        twin = quoted[(word, "twin")]
        words = words + ([UNLISTABLE] if twin is None else twin)
    out: list[str] = []
    for w in words:
        if not any(c in w for c in "*?["):
            out.append(w)
            continue
        pattern = os.path.expanduser(w)
        if word in quoted:
            out.append(glob_root(w))
            continue
        if not os.path.isabs(pattern):
            if here is None:
                out.append(glob_root(w))
                continue
            pattern = os.path.join(str(here), pattern)
        try:
            found = _glob.glob(pattern)
        except Exception:
            found = []
        if len(found) > GLOB_LIMIT:
            out.append(UNLISTABLE)      # too many to judge one by one
        else:
            out.extend(found or [glob_root(w)])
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
    """Whether ``args[i]`` is a delimiter option with a one-character value
    attached (``cut -d/``, ``awk -F,``, ``sort -t:``): text, not a path.
    Only that exact form, and only where it is still an option (before any
    ``--``; for awk, before the program). A spaced value (``cut -d /``) is
    judged as a path, as every gate always has: the word after ``-d`` may
    be the value of another option or an operand."""
    letters = _DELIMITER_OPTS.get(prog, "")
    a = args[i]
    if not letters or len(a) != 3 or a[0] != "-" or a[1] not in letters:
        return False
    before = args[:i]
    if "--" in before:
        return False
    return not (prog in ("awk", "gawk", "mawk", "nawk")
                and any(w[:1] != "-" for w in before))


_TOKEN = re.compile(r"""(?:[^\s'"\\]|\\.|'[^']*'|"(?:[^"\\]|\\.)*")+""")
#: Brace syntax written inside quotes or after a backslash: literal text,
#: carried through :func:`brace_expand` as these stand-ins.
_LITERAL = {"{": "\ue000", "}": "\ue001", ",": "\ue002", ".": "\ue003"}
_BACK = {v: k for k, v in _LITERAL.items()}


def expand_word(token: str) -> Optional[list[str]]:
    """The words bash makes of one raw shell *token* by brace expansion and
    quote removal: a brace, comma or dot that is quoted or escaped stays
    text (``{a,'b,c'}`` -> ``a``, ``b,c``). None when the token is not one
    word or expands past :data:`BRACE_LIMIT`."""
    import shlex
    if not set(token) & set("'\"\\"):
        return brace_expand(token)      # nothing quoted: a word as it is
    out, quote, i = [], "", 0
    while i < len(token):
        c = token[i]
        if not quote and c == "\\" and i + 1 < len(token):
            nxt = token[i + 1]
            out.append(_LITERAL.get(nxt, c + nxt))
            i += 2
            continue
        if quote == '"' and c == "\\" and i + 1 < len(token):
            out.append(c + token[i + 1])
            i += 2
            continue
        if c in "'\"" and quote in ("", c):
            quote = "" if quote else c
            out.append(c)
        else:
            out.append(_LITERAL.get(c, c) if quote else c)
        i += 1
    try:
        words = shlex.split("".join(out))
    except ValueError:
        return None
    if len(words) != 1:
        return None
    expanded = brace_expand(words[0])
    if expanded is None:
        return None
    return ["".join(_BACK.get(ch, ch) for ch in w) for w in expanded]


def quoted_words(segment: str) -> dict:
    """The words of *segment* written with a quote or a backslash, each as
    the shell hands it over, mapped to what bash expands its raw token to
    (:func:`expand_word`; None: unknown). Their glob characters may be
    literal (``find -path './.git/*'``), so they are never matched. A word
    the segment also holds unquoted is left out: that twin expands and
    globs (``cat 'a/{x,y}' a/{x,y}``), so both readings are judged."""
    import shlex
    out: dict = {}
    bare: set = set()
    for token in _TOKEN.findall(segment):
        try:
            words = shlex.split(token)
        except ValueError:
            continue
        if not set(token) & set("'\"\\"):
            bare.update(words)
            continue
        exp = expand_word(token)
        for w in words:
            old = out.get(w, [])
            out[w] = None if exp is None or old is None else old + exp
    for w in bare & set(out):
        quoted_exp = out.pop(w)
        out[(w, "twin")] = quoted_exp
    return out


#: find tests whose operand is a pattern, not a file.
_FIND_PATTERNS = frozenset({
    "-name", "-iname", "-path", "-ipath", "-wholename", "-iwholename",
    "-regex", "-iregex", "-lname", "-ilname"})


def is_pattern_operand(prog: str, args: list[str], i: int) -> bool:
    """Whether ``args[i]`` is the pattern of a find test (``-name``,
    ``-path``, ``-regex`` ...; also after ``-not``/``!``): matched against
    names, never opened."""
    return prog == "find" and i > 0 and args[i - 1] in _FIND_PATTERNS


def link_before_dotdot(path) -> bool:
    """Whether a ``..`` in *path* (absolute) follows a symbolic link: there
    bash's logical ``cd`` and the file system part ways, and which one a
    later relative name lands in cannot be read off the text."""
    parts = str(path).split("/")
    for i, c in enumerate(parts):
        if c == ".." and i > 1:
            head = "/".join(parts[:i]) or "/"
            if os.path.realpath(head) != os.path.normpath(head):
                return True
    return False
