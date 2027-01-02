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

* :func:`brace_expand` -- the words a brace expression stands for
  (:mod:`shell_reach`'s expansion, re-exported: one for every scanner).
* :func:`visible` -- ``$'..'`` and ``$".."`` spelled as the text bash
  makes of them; :func:`default_words` -- the default of ``${X:-path}``.
* :func:`read_words` -- the paths a read of one word reaches: ``~+``,
  braces expanded, a glob replaced by its matches or the directory it
  reads.
* :func:`attached_option_path` -- ``-f/etc/x`` names ``/etc/x``.
* :func:`is_option_value` -- a one-character delimiter attached to its
  option (``cut -d/``, ``awk -F/``) is text, not a path.
* :func:`deny_views` -- one command as the program receives it (quotes
  removed, ``$'..'`` decoded, adjacent strings joined, a git alias given on
  the line resolved), for the deny tier.
* :func:`past_the_bound` -- a command the deny tier reads past its nesting
  bound that still hands a string to a shell or ``eval``: refused.
"""

from __future__ import annotations

import glob as _glob
import itertools
import os
import re
import shlex
from collections.abc import Callable, Iterator
from typing import Optional

from .shell_reach import _MAX_WORDS as BRACE_LIMIT  # noqa: F401
from .shell_reach import _expand as _expand_pairs, _raw_words, brace_expand

#: Judged in place of an expansion too large to list: the filesystem root,
#: which every gate refuses unasked.
UNLISTABLE = "/"
#: The most matches a glob is judged by one by one; past it, the directory
#: the glob reads is judged instead.
GLOB_LIMIT = 200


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
_DEFAULT = re.compile(r"\$\{[A-Za-z_][A-Za-z0-9_]*:?[-=?]([^{}$`]*)\}")


def _ansi_c(m: "re.Match") -> str:
    try:
        text = m.group(1).encode("latin-1", "backslashreplace").decode(
            "unicode_escape")
    except Exception:
        return "/"                 # undecodable: judged as the root
    return "'" + text.replace("'", "'\\''") + "'"


def visible(segment: str) -> str:
    """*segment* with the words bash rewrites spelled as what they name:
    ``$'\\x2fetc'`` as ``'/etc'``, ``$"x"`` as ``"x"``. Without this the
    scanners judged such a word as a variable, not as the path it is."""
    if "$" not in segment:
        return segment
    segment = _ANSI_C.sub(_ansi_c, segment)
    return _LOCALE.sub('"', segment)


def default_words(segment: str) -> list[str]:
    """The default words of ``${X:-/p}`` (also ``-``, ``=``, ``?``) in
    *segment*: the path the command reads when X is unset. The word itself
    stays as written, so where X is set (or cannot be known) it is judged
    as the variable it is; both readings are judged."""
    if "${" not in segment:
        return []
    return [m.group(1) for m in _DEFAULT.finditer(segment) if m.group(1)]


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


def expand_word(token: str) -> Optional[list[str]]:
    """The words bash makes of one raw shell *token* by brace expansion and
    quote removal: a brace, comma or dot that is quoted or escaped stays
    text (``{a,'b,c'}`` -> ``a``, ``b,c``). None when the token is not one
    word or expands past :data:`BRACE_LIMIT`. The expansion is
    :mod:`shell_reach`'s, the one every scanner uses."""
    words = list(_raw_words(token or ""))
    if len(words) != 1:
        return None
    return _expand_pairs(words[0])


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


#: What the deny tier reads for a git alias whose value is not read here;
#: ``shell_deny`` refuses it. A NUL cannot stand in a command a shell runs,
#: so no real command is this text.
UNRESOLVED_GIT_ALIAS = "\x00git alias not resolved\x00"

_QUOTING = frozenset("'\"\\")
#: A word the shell hands over that reads, joined back into a line, as
#: that word and nothing more: no white space, no operator, no quote.
_PLAIN = re.compile(r"[^\s;&|()<>`'\"\\]+")
#: A line that may name a git alias: the fast path reads nothing else.
_ALIAS_HINT = re.compile(r"alias|GIT_CONFIG", re.IGNORECASE)


#: An option with its value attached, the name kept where the value is not
#: plain: ``--work-tree="a b"`` is ``--work-tree=_``, so a pattern that
#: reads git's options still finds the verb after it.
_ATTACHED_OPTION = re.compile(r"--?[A-Za-z0-9][\w-]*=")


def _shown(word: str) -> str:
    """*word* as the deny tier reads it: itself when plain, ``''`` when
    empty, else ``_`` (one argument), an attached option's name kept."""
    if _PLAIN.fullmatch(word):
        return word
    if not word:
        return "''"
    m = _ATTACHED_OPTION.match(word)
    return m.group(0) + "_" if m else "_"


def _passed(head: str) -> tuple[list[str], list[str], list[bool]]:
    """The words of one command as the shell passes them (*values*), each
    as the deny tier reads it (*shown*), and whether it was written with a
    quote or a backslash. A word that is not plain after quote removal is
    ``_`` in *shown* (:func:`_shown`), because it is one argument (a
    message, a pattern), never a command or an operator. A token shlex
    cannot read stays as written."""
    values: list[str] = []
    shown: list[str] = []
    quoted: list[bool] = []
    for tok in _TOKEN.findall(visible(head)):
        words = [tok]
        if set(tok) & _QUOTING:
            try:
                words = shlex.split(tok)
            except ValueError:
                words = [tok]
            if not words:
                words = [""]
            shown.extend(_shown(w) for w in words)
        else:
            shown.append(tok)
        values.extend(words)
        quoted.extend([tok != words[0] or len(words) > 1] * len(words))
    return values, shown, quoted


def _opens(program: str) -> bool:
    """Whether *program* runs its argument as a command line: a shell (the
    deny tier's own ``_SHELL_HEAD_RE``) or ``eval``."""
    from .api_client import _SHELL_HEAD_RE
    return program == "eval" or bool(_SHELL_HEAD_RE.fullmatch(program))


def _git_alias_views(rest: list[str], seg: str,
                     inner: Optional[Callable]) -> Iterator[str]:
    """What a git call (*rest*: its words after ``git``) runs once an alias
    defined on its own line is expanded: the git call it turns into, the
    command line a ``!`` alias runs (read through *inner*, the deny tier's
    own views, when given), and :data:`UNRESOLVED_GIT_ALIAS` for an alias
    not read (from the environment, ``--config-env``, a value that does not
    split or that the shell expands when it runs). An alias written into
    the configuration (``git config alias.x <value>``) is read as what a
    later call runs: ``git <value>``, or the command line after a ``!``.
    The expansion is ``reversibility._without_alias``, the one every git
    rule reads; the environment is read as the shell passes it
    (``GIT_CONFIG_KEY_0=$'alias.s'``)."""
    from .reversibility import _ENV_ALIAS_RE, _global_config, _without_alias
    if _ENV_ALIAS_RE.search(" ".join(_passed(seg)[0])):
        yield UNRESOLVED_GIT_ALIAS
        return
    at = _global_config(rest)[1]
    if at >= len(rest) or rest[at].startswith("-"):
        return
    bodies: list = []
    sub, args = _without_alias(rest[:at], rest[at], rest[at + 1:], bodies)
    if (sub, args) != (rest[at], rest[at + 1:]):
        yield " ".join(["git"] + _passed(shlex.join([sub] + args))[1])
    for body in bodies:
        if body is None:
            yield UNRESOLVED_GIT_ALIAS
        elif inner is not None:
            yield from inner(body)
        else:
            yield body
    if sub == "config":
        from .api_client import _GIT_CONFIG_READ_WORDS
        # A read is an option before the key or the subcommand word; a word
        # after the value is a value-pattern (``alias.s stash list`` writes).
        lead = list(itertools.takewhile(lambda a: a.startswith("-"), args))
        if _GIT_CONFIG_READ_WORDS & set(lead + args[:1]):
            return
        # git takes the word right after the key as its value, a leading
        # option included (``-c x.y=z stash``). The value is read as the
        # same alias given on the line (``git -c alias.<x>=<value> <x>``),
        # so it is expanded as every other alias is. A value that is itself
        # a key is a file name before the key (``--file alias.cfg alias.s``).
        for key, value in zip(args, args[1:]):
            name = key[len("alias."):]
            if (key.lower().startswith("alias.") and name
                    and not value.lower().startswith("alias.")):
                yield from _git_alias_views(
                    ["-c", f"alias.{name}={value}", name], "", inner)


def deny_views(head: str, seg: str = "", *,
               peel: Optional[Callable[[str], str]] = None,
               inner: Optional[Callable[[str], Iterator[str]]] = None
               ) -> Iterator[str]:
    """One command (*head*, from its first real word; *seg*, the whole
    segment it stands in) as the program it runs receives it, for the deny
    patterns. ``r''m -rf x``, ``"r"m``, ``$'\\x72m'`` and ``\\rm`` are all
    ``rm`` once the shell has removed the quotes and joined the strings, and
    ``git st''ash`` is ``git stash``; a pattern read on the written text saw
    none of them. Yields nothing when nothing is rewritten.

    * the words as passed (:func:`_passed`), joined with single spaces;
    * that line from its first real word again (*peel*, the deny tier's
      ``_command_head``): ``e''nv git stash`` runs ``git stash``;
    * for a git call, what a ``-c alias.<x>=...`` on the same line makes it
      (:func:`_git_alias_views`); an alias form not read is refused there;
    * for a shell or ``eval`` written with a quote, the views *inner* (the
      deny tier's own, one level deeper) gives the line as passed.

    Additional views only: the written text is still read by the caller, so
    this can refuse more and never less. A quoted word that holds a space
    or an operator is one argument and is blanked (``echo 'r''m -rf is bad'``
    is a sentence, not a delete). Cost: one token pass and one ``shlex``
    call per quoted word, only for a command with a quote, a backslash or
    an alias; anything raised is read as an alias not resolved (refused).
    """
    if not (set(head) & _QUOTING or _ALIAS_HINT.search(seg or head)):
        return
    try:
        values, shown, quoted = _passed(head)
        text = " ".join(shown)
        views = [text] if text != head else []
        start = peel(text) if peel is not None else text
        if start and start != text and text.endswith(start):
            views.append(start)
        drop = len(shown) - len(start.split()) if text.endswith(start) else 0
        git = (values[drop:] if 0 <= drop < len(values)
               and os.path.basename(values[drop]) == "git" else [])
        found = list(_git_alias_views(git[1:], seg or head, inner)) if git else []
        # A shell or eval written with a quote (``"bash" -c '...'``) is not
        # one the caller opens: the line as passed is read again, where
        # its body is found.
        if (inner is not None and not git and 0 <= drop < len(values)
                and quoted[drop] and _opens(os.path.basename(values[drop]))):
            found.extend(inner(shlex.join(values[drop:])))
    except Exception:
        yield UNRESOLVED_GIT_ALIAS
        return
    yield from views
    yield from found


#: What the deny tier reads for a command past its nesting bound that still
#: hands a string to a shell or ``eval`` (:func:`past_the_bound`);
#: ``shell_deny`` refuses it. A NUL cannot stand in a command a shell runs.
NESTED_PAST_BOUND = "\x00shell nesting past the bound\x00"


def past_the_bound(head: str) -> Iterator[str]:
    """:data:`NESTED_PAST_BOUND` when *head*, one command the deny tier
    reads past its nesting bound (``api_client._deny_views``, four shells
    deep), would run a further command line: a ``sh -c`` or ``eval`` body
    (the tier's own ``_shell_c_bodies`` and ``_eval_body``), or any word that
    is a shell or ``eval`` once the shell has removed its quotes
    (``"bash" -c``, ``| sh``). Nothing for any other command.

    Past the bound the tier opens no body, so a body stayed written with
    the quotes of every layer around it, and a pattern that anchors on a
    command start (the stash, the shutdown, the keyring read) saw none of
    it: ``git stash`` under five layers of ``bash -c`` ran while four were
    refused (measured 2027-01-02 on main 8385e6de4, all four tiers). Such a
    command is refused instead of read. No honest command nests five
    shells; ``bash -c`` four deep is still opened and read. A reading that
    raises is refused as well."""
    try:
        from .api_client import _eval_body, _shell_c_bodies
        if (_shell_c_bodies(head) or _eval_body(head)
                or any(_opens(os.path.basename(v)) for v in _passed(head)[0])):
            yield NESTED_PAST_BOUND
    except Exception:
        yield NESTED_PAST_BOUND
