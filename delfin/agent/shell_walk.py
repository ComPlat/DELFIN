"""Where a shell command runs, followed command by command.

The read scanner, the write scanner and the script scan of api_client each
drive one :class:`_ShellDirWalk` over a command: `cd`, `pushd`, `popd`,
subshells and `-C` options, so the three agree on where a relative name
lands. A `cd` the shell may not take -- its target is no enterable
directory, it has two operands, it runs in a pipeline or the background --
leaves the walk at :data:`~delfin.agent.shell_reach.UNRESOLVED_DIR`, and
every relative name after it is judged as unknown.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

from . import shell_reach as _reach
from .calc_policy import _without_redirections
from .shell_reach import (UNRESOLVED_DIR, _ALL_NAMES, _SHELL_LEAD_WORDS,
                          _SHELL_VAR_REF, _shell_names_set_opaquely, is_unknown)

# `cd X && cat file` reads X/file by a relative name. The directory
# changed into is the thing to ask about. A bare `cd` goes home.
_BASH_DIR_CHANGERS: frozenset[str] = frozenset({"cd", "pushd", "popd"})

#: Programs whose own option moves the directory for that one command.
_CHDIR_OPTIONS: dict[str, tuple[str, ...]] = {
    "git": ("-C",),
    "make": ("-C", "--directory"),
    "gmake": ("-C", "--directory"),
    "env": ("-C", "--chdir"),
}


def _home_expanded(word: str) -> str:
    home = str(Path.home())
    for spelling in ("${HOME}", "$HOME"):
        if word.startswith(spelling):
            return home + word[len(spelling):]
    return word


def _past_builtin(words: list, i: int = 0) -> int:
    """The index of the command word after `builtin` / `command [-p] [--]`
    at *i*: `builtin cd X` and `command cd X` change directory too."""
    j = i
    while j < len(words) and (words[j] in ("builtin", "command") or (
            j > i and words[j] in ("-p", "--"))):
        j += 1
    return j


def _segments(cmd: str) -> "list | None":
    """``(segment, its words after lead words and assignments, operator
    after it)`` per simple command of *cmd*; None when it cannot be read."""
    from .shell_words import _shell_segments_ops, _strip_heredoc_bodies
    try:
        segs = _shell_segments_ops(_strip_heredoc_bodies(cmd or ""))
    except Exception:  # best-effort: None, which every caller reads as apart
        return None
    out = []
    for seg, op in segs:
        w = seg.replace("(", " ").replace("{", " ").split()
        while w and (w[0] in _SHELL_LEAD_WORDS
                     or re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", w[0])):
            w = w[1:]
        out.append((seg, w[_past_builtin(w):], op))
    return out


def cd_chained(cmd: str) -> bool:
    """From its first `cd`/`pushd`/`popd` on, *cmd* is one `&&` list
    (pipes inside it allowed): a cd that fails there ends the command, so
    nothing runs in the directory the shell stayed in."""
    segs = _segments(cmd) or []
    first = next((k for k, (_, w, _) in enumerate(segs)
                  if w and Path(w[0]).name in _BASH_DIR_CHANGERS), None)
    return first is not None and all(       # the last operator ends nothing
        op in ("&&", "|", "|&", "") for _, _, op in segs[first:-1])


def cd_runs_apart(cmd: str) -> bool:
    """A `cd`/`pushd`/`popd` in *cmd* leaves the next command where it was,
    or where nobody can say: one in a pipeline (`cd x | y`, `y | cd x`),
    in a list sent to the background (`cd x && y &`), or before `||` (what
    follows runs only where the cd failed) unless that only ends the
    shell (`cd x || exit 1`)."""
    segs = _segments(cmd)
    if segs is None:
        return True
    words = [w for _, w, _ in segs]
    in_list, before = False, ""
    for k, (seg, _, op) in enumerate(segs):
        is_cd = bool(words[k]) and Path(words[k][0]).name in _BASH_DIR_CHANGERS
        in_list = in_list or is_cd
        nxt = words[k + 1][:1] if k + 1 < len(words) else []
        if is_cd and (before.startswith("|") and before != "||"
                      or op in ("|", "|&")
                      or op == "||" and nxt not in (["exit"], ["return"])):
            return True
        if op.startswith("&") and op != "&&" and in_list:
            return True             # `cd x &`, `cd x && y &`
        if op in ("", ";", "\n", "&") or op.endswith((";", "\n")):
            in_list = False
        before = op
    return False


def cd_landing(path: Path, dest: str, base, physical: bool,
               made: set) -> Path:
    """Where a `cd` to *dest* (*path*: the walk's join of it) really goes:
    the logical directory bash takes when it exists (`lnk/..` is the
    directory holding lnk, not the link target's parent), else the
    physical one (`-P` always), a glob's single match, or a directory an
    earlier `mkdir` in the command makes. UNRESOLVED_DIR when it is none
    of these -- the cd fails and the shell stays where it was -- or when
    *path* is relative and there is no *base* to place it."""
    if is_unknown(path):
        return path
    full = path if path.is_absolute() else (
        Path(base) / path if base is not None else None)
    if full is None:
        return UNRESOLVED_DIR
    if any(ch in dest for ch in "*?["):
        import glob as _glob
        hits = [h for h in _glob.glob(str(full)) if os.path.isdir(h)]
        if len(hits) != 1:
            return UNRESOLVED_DIR
        full = Path(hits[0])
    logical = Path(os.path.normpath(str(full)))

    def _enterable(p) -> bool:
        return os.path.isdir(p) and os.access(p, os.X_OK)

    if _reach.MADE_TEMP_NAME in full.parts:
        return UNRESOLVED_DIR       # `cd "$(mktemp -d)"/..`: a name nobody knows
    if not physical and _enterable(logical):
        return logical if _logical_is_above(full) else UNRESOLVED_DIR
    if _enterable(full):
        return Path(os.path.realpath(str(full)))
    if str(logical) in made:
        return logical
    return UNRESOLVED_DIR


def _logical_is_above(path: Path) -> bool:
    """Whether, at every ``..`` of *path*, bash's logical reading lands at
    or above the physical one (where a link before the ``..`` leads).
    Then judging the logical directory judges the wider place; a link
    that leads elsewhere (`hl/..` with hl -> ~) leaves two unrelated
    readings, and which one runs (`set -P`, $SHELLOPTS, $BASH_ENV) is
    not read off the text: the cd is unresolved."""
    parts = str(path).split("/")
    for i, c in enumerate(parts):
        if c != ".." or i < 2:
            continue
        head = "/".join(parts[:i]) or "/"
        logical = os.path.dirname(os.path.normpath(head))
        physical = os.path.dirname(os.path.realpath(head))
        if not (physical == logical or physical.startswith(
                logical.rstrip("/") + "/")):
            return False
    return True


def made_dirs(args: list, here, base) -> set:
    """The directories `mkdir args` makes that do not exist now (with -p,
    each missing parent too), as normalised absolute paths."""
    out: set = set()
    parents = any(a.startswith("-") and "p" in a and not a.startswith("--")
                  or a == "--parents" for a in args)
    where = here if here is not None and Path(here).is_absolute() else (
        Path(base) / here if base is not None and here is not None
        else base)
    for a in args:
        if a.startswith("-") or any(ch in a for ch in "$`*?[{~"):
            continue
        p = Path(a) if a.startswith("/") else (
            Path(where) / a if where is not None else None)
        if p is None:
            continue
        p = Path(os.path.normpath(str(p)))
        chain = [p] + (list(p.parents) if parents else [])
        for d in chain:
            if os.path.lexists(d):
                break
            if not parents and not os.path.isdir(d.parent):
                break
            out.add(str(d))
    return out


class _ShellDirWalk:
    """The directory a shell command is in, followed command by command.

    Input: ``start`` -- where the command begins, or None for "the
    caller's base" (a relative name then stays relative, which is what the
    write scanner hands on to a gate that resolves against its own cwd).
    ``base`` places a relative ``start`` on disk, so that a cd can be
    checked to land (default: ``start``). ``oldpwd`` is where a `cd -`
    goes before any cd in this command: unresolved by default, because
    that is the shell's $OLDPWD.

    Per simple command, ``enter(segment, argv)`` returns ``(argv, moved)``:
    the words with subshell parentheses removed, and True when the
    command was `cd`/`pushd`/`popd` and has been followed. ``here`` is the
    directory the command runs in; ``command_dir(argv)`` adds a `-C` of
    git/make/env for that one command. ``leave()`` after the command
    closes the subshells it ended, so ``(cd x) && y`` runs y where the
    command began. ``visited`` lists every directory reached.

    Followed: `cd X`, `cd` (home), `cd ~/X`, `cd $HOME/X`, `cd -`,
    `pushd X`, `pushd` (swap), `popd`, `( … )`, `$( … )` (a cd inside a
    substitution does not move the outer shell), and `if`/`then`/`!`/`{`
    before a cd. `$NAME`/`${NAME}` in a target resolves from ``env`` (the
    environment the command will run with) and from standalone literal
    assignments earlier in the command (`W=sub; cd $W`), unless the
    command may set NAME some other way (_shell_names_set_opaquely).
    A target lands where bash lands (cd_landing): the logical directory
    (`lnk/..` is the directory holding lnk), `-P` the physical one, a
    glob's single match, a directory an earlier `mkdir` makes.
    Unresolved: any other `$` form, an unset or opaquely set name, a
    backquote, `cd -` with no earlier cd, `popd` on an empty stack,
    `pushd +N`, `popd -n`/`+N`, a target that is no enterable directory
    (the cd fails and the shell stays put), two operands, and every cd of
    a command that runs one apart (cd_runs_apart: `cd x | y`, `cd x &`,
    `cd x || y`). CDPATH is not read (a relative cd is taken as relative
    to the current directory).

    One instance per pass over a command; the read scanner, the write
    scanner and the script content scan each drive their own, so the three
    agree on where a relative name lands. Rejected: three hand-kept
    copies of this state machine, which is how `(cd /x && echo > f)` came
    to be followed by none of them and `popd` by one.
    """

    def __init__(self, start: "Path | None", oldpwd: "Path | None" = None,
                 env: "dict | None" = None, cmd: str = "",
                 base: "Path | None" = None):
        self.here = start
        # Where a relative ``start`` lies, to see whether a cd can land;
        # cds that leave the next command elsewhere; dirs a mkdir makes.
        self.base = start if base is None else base
        self.apart = cd_runs_apart(cmd)
        self.chained = cd_chained(cmd)
        self.made: set = set()
        self.previous = UNRESOLVED_DIR if oldpwd is None else oldpwd
        self.stack: list = []
        self.frames: list = []       # ("sub", saved state) | ("cmd"|"plain", None)
        self.pending: "tuple | None" = None
        self.visited: list = [start]
        # Variables a cd target may name: the environment the command runs
        # with (_scrubbed_bash_env) and the literal assignments seen so far
        # (None = assigned something unknowable). Names the command may set
        # any other way are never resolved (_shell_names_set_opaquely).
        self.env = dict(env or {})
        self.vars: dict = {}
        self.tainted = _shell_names_set_opaquely(cmd) if env is not None else None
        # `set -P` / `set -o physical` (or an inherited $SHELLOPTS saying
        # so): every cd takes the physical directory.
        self.physical = bool(re.search(
            r"\bset\b[^;&|\n]*\s(?:-[A-Za-z]*P|-o\s+physical)\b", cmd or "")
            ) or "physical" in str(self.env.get("SHELLOPTS") or "")
        # CDPATH redirects a relative cd without ever being written `$CDPATH`.
        self.cdpath_opaque = "CDPATH" in (cmd or "") and (
            env is None or bool({"CDPATH", "*"} & set(
                _shell_names_set_opaquely((cmd or "") + " ${CDPATH}"))))

    @property
    def unresolved(self) -> bool:
        return self.here == UNRESOLVED_DIR

    def _state(self) -> tuple:
        return (self.here, self.previous, list(self.stack), dict(self.vars))

    def _expand(self, text: str) -> "str | None":
        """*text* with `$NAME` / `${NAME}` replaced, or None when any part
        cannot be known: a substitution, another `$` form, a name the
        command sets other than by a literal assignment, an unset name."""
        if "`" in text or "$(" in text:
            return None
        if "$" not in text:
            return text
        if self.tainted is None:
            return None
        if "$" in _SHELL_VAR_REF.sub("", text):
            return None              # ${X:-y}, $1, $?, ...
        unknown = False

        def _value(m: "re.Match") -> str:
            nonlocal unknown
            name = m.group(1) or m.group(2)
            if self.tainted is _ALL_NAMES or name in self.tainted:
                unknown = True
                return ""
            value = (self.vars[name] if name in self.vars
                     else self.env.get(name))
            if value is None:
                unknown = True
                return ""
            return value

        out = _SHELL_VAR_REF.sub(_value, text)
        return None if unknown else out

    def _assign(self, words: list) -> None:
        """Record `NAME=literal` (also after `export`) as the shell will."""
        if words and words[0] == "export":
            words = words[1:]
        for w in words:
            m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)=(.*)$", w, re.S)
            if m:
                self.vars[m.group(1)] = self._expand(m.group(2))

    def _target(self, dest: str, physical: bool = False) -> "Path | None":
        """Where `cd dest` lands (cd_landing), CDPATH searched first as bash
        does: unresolved when it would fail, which leaves the shell where
        it was."""
        joined = self._joined(dest)
        if joined is None or (not joined.is_absolute() and self.base is None):
            return joined           # no base to judge against: as written
        # CDPATH as the shell has it here: set in the command, or inherited
        # (the scrubbed child environment carries none).
        relative = not dest.startswith(("/", ".", "~", "$", "`"))
        if self.cdpath_opaque and relative:
            return UNRESOLVED_DIR       # `read CDPATH`, `source x`: unknowable
        cdpath = (self.vars.get("CDPATH") if "CDPATH" in self.vars
                  else self.env.get("CDPATH"))
        cdpath = cdpath or ""
        for entry in (cdpath.split(":") if cdpath and not dest.startswith(
                ("/", ".", "~", "$", "`")) else ()):
            hit = cd_landing(Path(entry) / dest if entry else joined, dest,
                             self.base, physical, self.made)
            if hit != UNRESOLVED_DIR:
                return hit
        landed = cd_landing(joined, dest, self.base, physical, self.made)
        if landed == UNRESOLVED_DIR and self.chained and not any(
                ch in dest for ch in "*?[") and not is_unknown(joined) and (
                _reach.MADE_TEMP_NAME not in joined.parts):
            return joined       # `cd /x && …`: if /x is missing nothing runs
        return landed

    def _joined(self, dest: str) -> "Path | None":
        dest = _home_expanded(dest)
        if "$" in dest:
            dest = self._expand(dest)
            if dest is None:
                return UNRESOLVED_DIR
        if "`" in dest:
            return UNRESOLVED_DIR
        dest = os.path.expanduser(dest)
        if dest.startswith("/"):
            return Path(dest)
        if self.here == UNRESOLVED_DIR:
            return UNRESOLVED_DIR
        return Path(dest) if self.here is None else self.here / dest

    def _go(self, target: "Path | None") -> None:
        self.previous, self.here = self.here, target
        self.visited.append(target)

    def _follow(self, words: list) -> None:
        name = Path(words[0]).name
        words = _without_redirections(words)
        args = [a for a in words[1:] if a == "-" or not a.startswith("-")]
        opts = [a for a in words[1:] if a.startswith("-") and a not in ("-", "--")]
        if self.apart or len(args) > 1 or (name != "cd" and opts):
            # In a pipeline, the background or before `||`; `cd a b`;
            # `popd -n`, `pushd -n x`, `popd +1`: not followed.
            self._go(UNRESOLVED_DIR)
            return
        if name == "popd":
            self._go(UNRESOLVED_DIR if args or not self.stack
                     else self.stack.pop())
            return
        if name == "pushd":
            if not args:
                if self.stack:
                    top = self.stack.pop()
                    self.stack.append(self.here)
                    self._go(top)
                return
            if args[0][:1] in "+" or (args[0][:1] == "-" and args[0] != "-"):
                self._go(UNRESOLVED_DIR)
                return
            self.stack.append(self.here)
        if args and args[0] == "-":
            self._go(self.previous)
            return
        self._go(self._target(args[0], physical=self.physical or any(
                     "P" in o for o in opts if not o.startswith("--")))
                 if args else Path(os.path.expanduser("~")))

    def enter(self, segment: str, argv: list) -> tuple:
        made = _reach.temp_assignment(segment)
        if made and self.tainted is not None and not self.frames:
            self.vars[made[0]] = _reach.made_temp(made[1], self.env)
            return list(argv), False            # f=$(mktemp)
        words = list(argv)
        depth: list = []             # open substitutions before each word
        # A here-document body is the program's input, not shell: its
        # parentheses are code. Only the command line before it counts.
        if re.search(r"<<(?!<)", segment):
            segment = segment.split("\n", 1)[0]
        if "(" in segment or ")" in segment:
            try:
                import shlex as _shlex
                lx = _shlex.shlex(segment, posix=True, punctuation_chars="()")
                lx.whitespace_split = True
                toks = list(lx)
            except ValueError:
                toks = None
            if toks is not None:
                # The re-split words replace the caller's only when a
                # subshell or substitution opens or closes here; a `(` in
                # code (`print(x)`, a here-document line) leaves them as
                # they were.
                structural = False
                words = []
                for tok in toks:
                    if tok and set(tok) <= {"(", ")"}:
                        for ch in tok:
                            if ch == "(":
                                if words and words[-1].endswith("$"):
                                    words[-1] = words[-1][:-1]
                                    if not words[-1]:
                                        words.pop()
                                        depth.pop()
                                    self.frames.append(("cmd", None))
                                    structural = True
                                elif all(w in _SHELL_LEAD_WORDS for w in words):
                                    self.frames.append(("sub", self._state()))
                                    structural = True
                                else:
                                    self.frames.append(("plain", None))
                            elif self.frames:
                                kind, saved = self.frames.pop()
                                if kind == "sub":
                                    self.pending = saved
                                structural = structural or kind != "plain"
                        continue
                    words.append(tok)
                    depth.append(sum(1 for k, _ in self.frames if k == "cmd"))
                if not structural:
                    words = list(argv)
                    depth = []
        if not depth:
            inside = sum(1 for k, _ in self.frames if k == "cmd")
            depth = [inside] * len(words)
        lead = 0
        while lead < len(words) and words[lead] in _SHELL_LEAD_WORDS:
            lead += 1
        i = lead
        while i < len(words) and re.match(
                r"^[A-Za-z_][A-Za-z0-9_]*=", words[i]):
            i += 1
        if i < len(words) and Path(words[i]).name == "mkdir":
            self.made |= made_dirs(words[i + 1:], self.here, self.base)
        j = _past_builtin(words, i)
        if (j < len(words) and depth[j] == 0
                and Path(words[j]).name in _BASH_DIR_CHANGERS):
            # `cd $(echo x)`: the target is a command's output, not "echo".
            self._follow(words[j:] if not any(depth[j + 1:]) else
                         [words[j], "$(…)"])
            return words, True
        # `W=sub` or `export W=sub` on its own sets a shell variable; one
        # in front of a program (`W=sub prog`) sets it for that program only.
        rest = words[lead:]
        if rest and rest[0] == "export":
            rest = rest[1:]
        if (rest and not any(depth[lead:]) and all(
                re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", w) for w in rest)):
            self._assign(words[lead:])
        return words, False

    def leave(self) -> None:
        if self.pending is not None:
            self.here, self.previous, self.stack, self.vars = self.pending
            self.pending = None

    def command_dir(self, argv: list) -> "Path | None":
        """Where this one command runs: ``here``, moved by its own `-C`."""
        words = [w for w in argv
                 if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", w)]
        if not words:
            return self.here
        opts = _CHDIR_OPTIONS.get(Path(words[0]).name)
        if not opts:
            return self.here
        prog = Path(words[0]).name
        where = self.here
        rest = words[1:]
        k = 0
        while k < len(rest):
            w = rest[k]
            dest = None
            for opt in opts:
                if w == opt and k + 1 < len(rest):
                    dest = rest[k + 1]
                    k += 1
                elif w.startswith(opt + "=") and opt.startswith("--"):
                    dest = w[len(opt) + 1:]
                elif opt == "-C" and w.startswith("-C") and len(w) > 2:
                    dest = w[2:]
            k += 1
            if dest is None:
                if w in ("-c", "-u", "-f", "--file", "-I", "-o", "-W", "-S"):
                    k += 1          # the option's own value
                elif not w.startswith("-") and prog != "make" and prog != "gmake":
                    break           # git's subcommand, env's program
                continue
            saved = self.here
            self.here = where
            where = self._target(dest)
            self.here = saved
        if where != self.here:
            self.visited.append(where)
        return where
