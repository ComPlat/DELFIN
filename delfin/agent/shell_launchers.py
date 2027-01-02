"""The launcher table: programs that run another command given in their words.

Input: a launcher's words (a list) or a command text and a position in it.
Output: where the command it runs starts, and the shell texts it hands on
(``script -c '...'``, ``flock f -c '...'``, ``env -S '...'``), or that it
runs no command of its own (``command -v x``, ``taskset -p 1``).

A launcher that no reader knew hid the command behind it from every rule that
reads a command from its first word: ``flock /tmp/x git stash``, ``chroot /
reboot``, ``stdbuf -o L git stash`` reached no deny pattern anchored on the
start of a command. Each launcher is described once here, by how many option
values and operands stand before the command, and every reader steps over it
with :func:`walk`: the word readers of ``shell_words`` (``_command_words``,
``patch_targets``) on a word list, the deny tier on the command text through
:func:`launched_command_at`.

An entry describes the GNU/util-linux spelling. Where a program also takes an
option whose value is optional, only the attached spelling carries a value
(``--mount=/x``, ``-t5``), as getopt reads it; such options are flags here.
A long option may be abbreviated to any unique prefix of the names listed
for that launcher, as getopt_long accepts it.

A leaf: stdlib only, so the tokenizer and the gates can import it alone.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from itertools import islice
from typing import Iterable, Iterator, Mapping, Optional

__all__ = ["Launcher", "LAUNCHERS", "walk", "launched_command_at",
           "launcher_name"]


@dataclass(frozen=True)
class Launcher:
    """How a launcher's words lead to the command it runs.

    ``takes``: options that take SEPARATE values, with how many (bwrap's
    ``--bind SRC DEST`` takes two). ``leading``: operands before the
    command (timeout's DURATION, flock's lock file, chroot's NEWROOT).
    ``body``: options whose value is a shell text the launcher runs.
    ``stops``: options after which it runs no command of its own (it acts on
    a pid or only prints). ``runs_operand``: False when its operands are
    files and the command comes only through ``body`` (script, su).
    ``joins``: the rest of its words is ONE shell text (watch, eval): a
    command word that holds blanks or operators is handed on as a text.
    ``assigns``: ``NAME=value`` operands come before the command (env).
    ``body_rest``: a ``body`` value is split into the command's first words
    and the remaining operands follow it (``env -S``)."""

    takes: Mapping[str, int] = field(default_factory=dict)
    leading: int = 0
    body: frozenset = frozenset()
    stops: frozenset = frozenset()
    runs_operand: bool = True
    joins: bool = False
    assigns: bool = False
    body_rest: bool = False


def _one(*opts: str) -> dict:
    return {o: 1 for o in opts}


_SUDO = _one("-u", "--user", "-g", "--group", "-h", "--host", "-p",
             "--prompt", "-C", "--close-from", "-r", "--role", "-t", "--type",
             "-U", "--other-user", "-T", "--command-timeout", "-D", "--chdir",
             "-R", "--chroot")

_BWRAP = {**_one("--args", "--userns", "--userns2", "--pidns", "--uid",
                 "--gid", "--hostname", "--chdir", "--unsetenv",
                 "--lock-file", "--sync-fd", "--remount-ro", "--exec-label",
                 "--file-label", "--proc", "--dev", "--tmpfs", "--mqueue",
                 "--dir", "--seccomp", "--add-seccomp-fd", "--block-fd",
                 "--userns-block-fd", "--info-fd", "--json-status-fd",
                 "--cap-add", "--cap-drop", "--perms", "--size", "--argv0",
                 "--overlay-src", "--tmp-overlay", "--ro-overlay"),
          **{o: 2 for o in ("--setenv", "--bind", "--bind-try", "--dev-bind",
                            "--dev-bind-try", "--ro-bind", "--ro-bind-try",
                            "--file", "--bind-data", "--ro-bind-data",
                            "--symlink", "--chmod", "--bind-fd",
                            "--ro-bind-fd")},
          "--overlay": 3}

#: Every launcher a reader steps over. The first eleven are the wrappers the
#: word readers knew before this table (``_COMMAND_WRAPPERS``); the rest are
#: the launchers the #1740 review found hiding a command, and their kin.
LAUNCHERS: dict[str, Launcher] = {
    # -- the shell's own and coreutils' ----------------------------------
    "command": Launcher(stops=frozenset({"-v", "-V"})),
    "builtin": Launcher(),
    "exec": Launcher(takes=_one("-a")),
    "eval": Launcher(joins=True),
    "time": Launcher(takes=_one("-f", "--format", "-o", "--output")),
    "nohup": Launcher(),
    "env": Launcher(takes=_one("-u", "--unset", "-C", "--chdir"),
                    body=frozenset({"-S", "--split-string"}),
                    assigns=True, body_rest=True),
    "nice": Launcher(takes=_one("-n", "--adjustment")),
    "timeout": Launcher(takes=_one("-s", "--signal", "-k", "--kill-after"),
                        leading=1),
    "stdbuf": Launcher(takes=_one("-i", "-o", "-e", "--input", "--output",
                                  "--error")),
    "chroot": Launcher(takes=_one("--userspec", "--groups"), leading=1),
    # GNU xargs' -i, -e and -l take their value attached or not at all
    # (``-i{}``): a separate word after them is the command.
    "xargs": Launcher(takes=_one("-a", "--arg-file", "-d", "--delimiter",
                                 "-E", "-I", "-L", "-n", "--max-args", "-P",
                                 "--max-procs", "-s", "--max-chars",
                                 "--process-slot-var")),
    "sudo": Launcher(takes=_SUDO),
    "doas": Launcher(takes=_one("-u", "-C")),
    # -- util-linux ------------------------------------------------------
    "flock": Launcher(takes=_one("-w", "--wait", "--timeout", "-E",
                                 "--conflict-exit-code"),
                      body=frozenset({"-c", "--command"}), leading=1),
    "setsid": Launcher(),
    "ionice": Launcher(takes=_one("-c", "--class", "-n", "--classdata",
                                  "-p", "--pid", "-P", "--pgid", "-u",
                                  "--uid"),
                       stops=frozenset({"-p", "--pid", "-P", "--pgid", "-u",
                                        "--uid"})),
    "taskset": Launcher(leading=1, stops=frozenset({"-p", "--pid"})),
    "chrt": Launcher(takes=_one("-T", "--sched-runtime", "-P",
                                "--sched-period", "-D", "--sched-deadline"),
                     leading=1, stops=frozenset({"-p", "--pid", "-m",
                                                 "--max"})),
    "nsenter": Launcher(takes=_one("-t", "--target", "-S", "--setuid", "-G",
                                   "--setgid")),
    "unshare": Launcher(takes=_one("-S", "--setuid", "-G", "--setgid", "-R",
                                   "--root", "-w", "--wd", "--propagation",
                                   "--setgroups", "--map-user", "--map-group",
                                   "--map-users", "--map-groups",
                                   "--monotonic", "--boottime")),
    "prlimit": Launcher(takes=_one("-o", "--output", "-p", "--pid"),
                        stops=frozenset({"-p", "--pid"})),
    "setpriv": Launcher(takes=_one("--reuid", "--regid", "--ruid", "--rgid",
                                   "--euid", "--egid", "--groups",
                                   "--inh-caps", "--ambient-caps",
                                   "--bounding-set", "--securebits",
                                   "--pdeathsig", "--selinux-label",
                                   "--apparmor-profile", "--landlock-access",
                                   "--landlock-rule", "--seccomp-filter")),
    "runuser": Launcher(takes=_one("-u", "--user", "-g", "--group", "-G",
                                   "--supp-group", "-s", "--shell", "-w",
                                   "--whitelist-environment"),
                        body=frozenset({"-c", "--command",
                                        "--session-command"})),
    "su": Launcher(takes=_one("-g", "--group", "-G", "--supp-group", "-s",
                              "--shell", "-w", "--whitelist-environment"),
                   body=frozenset({"-c", "--command", "--session-command"}),
                   runs_operand=False),
    "script": Launcher(takes=_one("-E", "--echo", "-I", "--log-in", "-O",
                                  "--log-out", "-B", "--log-io", "-T",
                                  "--log-timing", "-m", "--logging-format",
                                  "-o", "--output-limit"),
                       body=frozenset({"-c", "--command"}),
                       runs_operand=False),
    "setarch": Launcher(leading=1),
    "linux32": Launcher(),
    "linux64": Launcher(),
    # -- procps, tracers, sandboxes --------------------------------------
    "watch": Launcher(takes=_one("-n", "--interval", "-q", "--equexit"),
                      joins=True),
    "strace": Launcher(takes=_one("-e", "-o", "-p", "-s", "-u", "-E", "-a",
                                  "-b", "-I", "-O", "-S", "-P", "-X", "-U",
                                  "--summary-columns", "--inject", "--fault",
                                  "--raw", "--read", "--write", "--abbrev",
                                  "--verbose", "--kvm", "--const-print-style",
                                  "--output", "--attach", "--string-limit",
                                  "--user", "--env", "--columns",
                                  "--detach-on", "--interruptible",
                                  "--summary-sort-by", "--trace-path",
                                  "--trace", "--signal", "--status")),
    "ltrace": Launcher(takes=_one("-e", "-o", "-p", "-s", "-u", "-a", "-n",
                                  "-A", "-D", "-F", "-l", "-x", "-w",
                                  "--output", "--indent", "--align",
                                  "--library", "--config")),
    "firejail": Launcher(),
    "bwrap": Launcher(takes=_BWRAP),
    "proot": Launcher(takes=_one("-r", "--rootfs", "-b", "--bind", "-m",
                                 "-i", "--change-id",
                                 "--mount", "-w", "--pwd", "--cwd", "-q",
                                 "--qemu", "-k", "--kernel-release", "-v",
                                 "--verbose")),
    "fakeroot": Launcher(takes=_one("-l", "--lib", "--faked", "-s", "-i",
                                    "-b")),
    "cgexec": Launcher(takes=_one("-g")),
    "numactl": Launcher(takes=_one("-i", "--interleave", "-N",
                                   "--cpunodebind", "-m", "--membind", "-C",
                                   "--physcpubind", "-p", "--preferred",
                                   "-P", "--preferred-many", "-w",
                                   "--weighted-interleave"),
                        stops=frozenset({"-s", "--show", "-H",
                                         "--hardware"})),
    "systemd-run": Launcher(takes=_one(
        "-u", "--unit", "-p", "--property", "-E", "--setenv", "-M",
        "--machine", "-H", "--host", "--description", "--slice", "--uid",
        "--gid", "--nice", "--working-directory", "--on-active", "--on-boot",
        "--on-startup", "--on-unit-active", "--on-unit-inactive",
        "--on-calendar", "--timer-property", "--path-property",
        "--socket-property", "--service-type", "-C", "--capsule",
        "--background", "--expand-environment")),
    "dbus-run-session": Launcher(takes=_one("--config-file",
                                            "--dbus-daemon")),
    "xvfb-run": Launcher(takes=_one("-n", "--server-num", "-s",
                                    "--server-args", "-f", "--auth-file",
                                    "-e", "--error-file", "-p",
                                    "--xauth-protocol", "-w", "--wait")),
    "faketime": Launcher(takes=_one("--date-prog"), leading=1),
    "busybox": Launcher(),
    "unbuffer": Launcher(),
    "catchsegv": Launcher(),
    "valgrind": Launcher(),
    "eatmydata": Launcher(),
    "nocache": Launcher(),
    "chronic": Launcher(),
    "ifne": Launcher(),
    "lckdo": Launcher(takes=_one("-w"), leading=1),
    "setlock": Launcher(leading=1),
    "chpst": Launcher(takes=_one("-u", "-U", "-b", "-e", "-/", "-C", "-n",
                                 "-l", "-L", "-m", "-d", "-o", "-p", "-f",
                                 "-c", "-r", "-t")),
    "daemonize": Launcher(takes=_one("-a", "-c", "-e", "-E", "-o", "-p",
                                     "-l", "-u")),
    "torsocks": Launcher(takes=_one("-u", "--user", "-p", "--pass", "-a",
                                    "--address", "-P", "--port")),
    "proxychains": Launcher(takes=_one("-f")),
    "proxychains4": Launcher(takes=_one("-f")),
    # sg hands "-c TEXT" and any words after it to /bin/sh -c as one text.
    "sg": Launcher(body=frozenset({"-c"}), leading=1, body_rest=True),
}

_ASSIGN = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")
_REDIRECT = re.compile(r"^(?:\d*|&)(?:<<<|<<-?|>>|>&|>\||<&|<>|>|<)(.*)$")

#: Per launcher, every long option name it lists, for getopt_long's unique
#: prefix (``--tim 5`` is ``--timeout 5``).
_LONG: dict[str, tuple] = {
    name: tuple(sorted({o for o in (*spec.takes, *spec.body, *spec.stops)
                        if o.startswith("--")}))
    for name, spec in LAUNCHERS.items()}


def _long_name(launcher: str, name: str) -> str:
    """*name* as the long option getopt_long reads it: itself, or the one
    listed option it is a unique prefix of."""
    spec = LAUNCHERS[launcher]
    if name in spec.takes or name in spec.body or name in spec.stops:
        return name
    hits = [o for o in _LONG[launcher] if o.startswith(name)]
    return hits[0] if len(hits) == 1 else name


def _option(launcher: str, word: str):
    """``(kind, values, attached)`` for one option word of *launcher*:
    kind is ``stop``, ``body``, ``value`` or ``flag``; *values* the number of
    separate words it takes; *attached* the value written into the word, or
    None."""
    spec = LAUNCHERS[launcher]
    if word.startswith("--"):
        name, eq, val = word.partition("=")
        name = _long_name(launcher, name)
        attached = val if eq else None
        if name in spec.stops:
            return "stop", 0, attached
        if name in spec.body:
            return "body", 1, attached
        if name in spec.takes:
            return "value", spec.takes[name], attached
        return "flag", 0, None
    for i, ch in enumerate(word[1:], 2):
        opt = "-" + ch
        rest = word[i:] or None
        if opt in spec.stops:
            return "stop", 0, rest
        if opt in spec.body:
            return "body", 1, rest
        if opt in spec.takes:
            return "value", spec.takes[opt], rest
    return "flag", 0, None


#: How many words after it a ``body_rest`` text reads (``env -S 'x' a b``),
#: so the text a launcher hands on is bounded; words past it are not read
#: into it.
_JOIN_WORDS = 64


def _joined(first: str, it: Iterator) -> str:
    """*first* and at most :data:`_JOIN_WORDS` following words of *it*, as
    the one text the launcher hands on."""
    return " ".join([first, *(w for _, w in islice(it, _JOIN_WORDS))])


def walk(launcher: str, items: Iterable) -> tuple:
    """Step over *launcher*'s own words in *items* (``(key, word)`` pairs
    after the launcher word, in order, the word unquoted).

    Returns ``(key, bodies, stopped)``: the key of the word that is the
    command the launcher runs (None when it runs none: it stopped at an
    option that acts on a pid or only prints, it has no operand command, or
    the words ran out), the shell texts it hands on, and whether an option
    said it runs no command."""
    spec = LAUNCHERS[launcher]
    bodies: list = []
    positional = pending = 0
    body_next = done = False
    it: Iterator = iter(items)
    for key, word in it:
        if body_next:
            body_next = False
            if spec.body_rest:
                return None, [_joined(word, it)], False
            bodies.append(word)
            continue
        if pending:
            pending -= 1
            continue
        if not done:
            if word == "--":
                done = True
                continue
            if spec.assigns and _ASSIGN.match(word):
                continue
            redirect = _REDIRECT.match(word)
            if redirect:
                pending = 0 if redirect.group(1) else 1
                continue
            if len(word) > 1 and word[0] == "-":
                kind, values, attached = _option(launcher, word)
                if kind == "stop":
                    return None, bodies, True
                if kind == "body":
                    if attached is None:
                        body_next = True
                    elif spec.body_rest:
                        return None, [_joined(attached, it)], False
                    else:
                        bodies.append(attached)
                elif kind == "value":
                    pending = values - (attached is not None)
                continue
        if not spec.runs_operand:
            continue
        if positional < spec.leading:
            positional += 1
            continue
        if spec.joins and any(c in word for c in " \t\n;&|"):
            # ``watch 'git stash'``: the quoted word is a text the shell
            # reads; unquoted words are read from the command word on.
            bodies.append(word)
        return key, bodies, False
    return None, bodies, False


#: The first word at a position: where the launcher's name can stand.
_WORD_START = re.compile(r"""[^\s;&|()<>`]""")


def _redirect_amp(text: str, i: int, start: int) -> bool:
    """Is the ``&`` at *i* part of a redirection word (``2>&1``, ``>&2``,
    ``<&0``, ``&>file``), not the list operator? The shell reads it so."""
    if text[i] != "&":
        return False
    if i > start and text[i - 1] in "<>":
        return True
    return i == start and text.startswith("&>", i)


def _words_from(text: str, pos: int) -> Iterator:
    """``(start, word)`` for each shell word of *text* from *pos*, unquoted
    (``'..'``, ``".."``, backslash escapes), read lazily so a caller that
    stops early reads no further. Ends at an unquoted operator or newline."""
    n = len(text)
    i = pos
    while i < n:
        while i < n and text[i] in " \t":
            i += 1
        if i >= n or (text[i] in ";&|()\n`"
                      and not text.startswith("&>", i)):
            return
        start, out = i, []
        while i < n and (text[i] not in " \t\n;&|()`"
                         or _redirect_amp(text, i, start)):
            c = text[i]
            if c == "'":
                j = text.find("'", i + 1)
                j = n if j == -1 else j
                out.append(text[i + 1:j])
                i = j + 1
            elif c == '"':
                i += 1
                while i < n and text[i] != '"':
                    if text[i] == "\\" and i + 1 < n and text[i + 1] in '"\\$`\n':
                        i += 1
                    out.append(text[i])
                    i += 1
                i += 1
            elif c == "\\" and i + 1 < n:
                out.append(text[i + 1])
                i += 2
            else:
                out.append(c)
                i += 1
        yield start, "".join(out)


def launcher_name(word: str) -> Optional[str]:
    """The launcher *word* (unquoted) names, by its base name, or None."""
    name = os.path.basename(word or "")
    return name if name in LAUNCHERS else None


def launched_command_at(text: str, pos: int = 0) -> Optional[tuple]:
    """None when the word at *pos* of *text* names no launcher; else
    ``(start, bodies)``: the offset in *text* of the command it runs (None
    when it runs none) and the shell texts it hands on. The program may be
    path-qualified, quoted or escaped (``/usr/bin/flock``, ``"flock"``)."""
    while pos < len(text) and text[pos] in " \t":
        pos += 1
    if pos >= len(text) or not _WORD_START.match(text, pos):
        return None
    words = _words_from(text, pos)
    first = next(words, None)
    if first is None or launcher_name(first[1]) is None:
        return None
    start, bodies, _stopped = walk(launcher_name(first[1]), words)
    return start, bodies
