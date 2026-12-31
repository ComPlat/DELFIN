"""The shell deny list: the one definition every shell entry point reads.

Input: none (data). Output: ``BASH_DENY_PATTERNS``, case-insensitive
regular expressions; a command any of them matches (in any of the views
``api_client._deny_views`` builds) is refused before any approval is asked
and in every permission mode.

Read by the agent's shell gate (``api_client._DEFAULT_BASH_DENY_PATTERNS``,
``KitToolPermissions.bash_deny_patterns``), by the dashboard's approval
runner through that same gate (``shell_gate.decide``), and by the swarm's
member policy, which extends it (``swarm.policy.COMMON_DENY_PATTERNS``).
A leaf: it imports nothing from DELFIN, so every consumer can load it
without the agent client.
"""

from __future__ import annotations

__all__ = ["BASH_DENY_PATTERNS"]

# The gap between a fetch word and the pipe that runs what it fetched, for
# the fetch-and-run entries below: any character but the stage separators,
# and NOT the start of another fetch word.
#
# The second condition is what makes those entries answer in linear time.
# `re.search` retries an unanchored `\bcurl\b` at every occurrence of the
# word, and with a plain `[^|;]*` each attempt read to the end of the
# segment: `curl ` repeated with no pipe cost the square of its count
# (measured 2026-12-29, best of three CPU readings: 3.7 s for the curl
# entry alone on a 64 kB line, no answer within 6 s at 512 kB; with the
# gap below: 2.1 ms and 18 ms). A gap that stops at the next fetch word
# makes the attempts read disjoint spans, so the total is one pass.
#
# It refuses exactly what the plain gap refused. A match of the plain
# pattern whose gap held another fetch word also matches from the LAST
# fetch word in it, because that word is a start of the same pattern and
# the rest of the match is its suffix. Measured over 11,768 inputs (the
# attack corpus, every fetch-word string in the tests, and a product of
# prefixes, fetch spellings and sinks): 0 refusals lost and 0 gained
# against the plain gap, in both `per_command` modes.
_FETCH_GAP = r"(?:(?!\b(?:curl|wget)\b)[^|;])*"
# The same gap for the multi-stage entry, which also stops at `&`.
_FETCH_STAGE = r"(?:(?!\b(?:curl|wget)\b)[^;&|])*"

# The fetcher vocabulary, ONE alternation every new entry reuses (a second
# list of fetchers is a twin): curl and wget — the words the linear-time
# gap above is built around — plus the fetchers that pipe the same way
# (lynx -source, wget2, curlie). `wget2` is matched before `wget` inside
# the group by ordering, so `\b(?:wget2|wget)\b` reads wget2 whole.
_FETCHER = r"\b(?:curl|wget2|wget|lynx|wget2|curlie)\b"
# The sink vocabulary, ONE alternation: every shell or interpreter a
# fetched payload runs through, at a command or pipe position. Shells the
# old entries named (sh, bash, zsh), the shells they did not (dash, ksh,
# mksh, ash, dash's kin, csh, tcsh, fish, busybox sh, pwsh), the
# interpreters (python2/python3, perl, ruby, node), a path-qualified or
# wrapped spelling of the same sink (`/bin/sh`, `env bash`,
# `xargs -0 sh -c`, `exec bash`, `command bash`), the quoted spelling a
# shell argument can carry (`"bash"`), and the backslash-escaped spelling
# (`\bash`): each prefix run is bounded, so the entry stays one-pass
# linear.
_SINK = (r"(?:[\\'\"]{0,2}|(?:exec|command)\s+)?"
         r"(?:/[^\s;&`|]+/|/[^\s;&`|]+\s+|(?:env|busybox|xargs\s+-0)\s+)?"
         r"(?:[\\'\"]{0,2})(?:sh|bash|zsh|dash|ksh|mksh|ash|csh|tcsh|fish|pwsh"
         r"|python[23]?|perl|ruby|node)\b")

# The bound on the one-pass gap between a fetch word and its pipe stage, as
# ONE decision every new entry reuses: the number is baked into a regex
# string everywhere else, and a bound a test cannot observe is a bound no
# mutant can kill. The builder guards it, so a changed or dropped bound is
# a changed pattern or a missing refusal, and the bundle's tests call the
# builder directly (tests/test_fetch_and_run_procsubst_rows_are_blocked.py).
_FETCH_GAP_MAX = 512


def _bounded_fetch_gap(gap_max: int) -> str:
    """The bounded one-pass gap the fetch-and-run entries share.

    Input: ``gap_max``, the most characters the gap reads. Output: the gap
    pattern ``(?:(?!\\b(?:curl|wget)\\b)[^|;&]){0,gap_max}``. A bound that is
    not positive is refused: it would either read nothing (the entry blind)
    or repeat unboundedly (the quadratic shape the linear-time suite exists
    to keep out).
    """
    if gap_max <= 0:
        raise ValueError("the fetch gap bound must be positive")
    return r"(?:(?!\b(?:curl|wget)\b)[^|;&]){0," + str(gap_max) + "}"


BASH_DENY_PATTERNS: tuple[str, ...] = (
    r"\brm\s+(-[a-zA-Z]*[rR][a-zA-Z]*[fF]|-[a-zA-Z]*[fF][a-zA-Z]*[rR])\b",
    # The same delete, spelled with the flags apart. The pattern above
    # needs r and f in ONE token, so `rm -r -f build`, `rm -f -r build`
    # and `rm --recursive --force build` all matched nothing — and split
    # flags are the spelling a model produces when it is being careful.
    # Two lookaheads, the idiom already proven on `git clean` and `find`,
    # so a later `;` or `|` cannot smuggle the second half in from
    # another command.
    r"\brm\b"
    r"(?=[^;|&]*\s-(?:[a-zA-Z]*f\b|-force\b))"
    r"(?=[^;|&]*\s-(?:[a-zA-Z]*r\b|-recursive\b))",
    r"\brm\s+-[a-zA-Z]*\s+/(?:\s|$)",
    r"\bdd\s+if=",
    r"\bdd\s+of=/dev/",
    r"\bmkfs(\.|\s)",
    # Cancelling by USER, not by job: scancel -u / --user ends every job
    # that person has queued or running, including the ones this session
    # knows nothing about and the ones somebody else is waiting on. On a
    # shared cluster the blast radius is hours of other people's compute,
    # and there is no version of "the agent meant well" that gives it back.
    # A single named job stays reachable and goes through the normal gate.
    r"\bscancel\b[^;|&]*(?:-u\b|--user\b)",
    r"\bscontrol\b[^;|&]*\bsuspend\b",
    # The same shape one layer down: killall -u ends every process a user
    # owns, which on a login node is their editor, their shell and their
    # running calculations. Every spelling the two programs accept: the
    # long option (psmisc killall: --user; procps pkill: --euid for -u,
    # --uid for -U), any unambiguous prefix of it (getopt_long takes
    # `--us`, `--eu`, `--u`), and the short option inside a cluster or
    # with its value attached (`-qu me`, `-uroot`, `-fU1000`): measured
    # 2026-12-26, each spelling ran user-wide. The cluster form is read
    # case-sensitively so that a signal name (`pkill -HUP`, `-USR1`) is
    # not taken for the option.
    r"\bkillall\b[^;|&]*-u\b",
    r"\bkillall\b[^;|&]*(?:\s--u|(?-i:\s-[a-z]*u))",
    r"\bpkill\b[^;|&]*(?:-u\b|--uid\b|-U\b)",
    r"\bpkill\b[^;|&]*(?:\s--(?:eu|u)|(?-i:\s-[a-z]*(?:u|U(?!SR[12]\b))))",
    # Ending the machine, as a COMMAND. Matched anywhere in the line, this
    # refused `grep -rn "shutdown\\|def stop" engine.py` and, worse, a
    # `git commit -m "... on shutdown"` -- it read the commit message and
    # cost a session its commit (driven 2026-09-17). So the word must stand
    # where a command stands: line start or after a separator, optionally
    # quoted (python -c "os.system('reboot')") or path-qualified.
    # `halt=0` is an assignment, not the command; systemd's and SysV's
    # own spellings end the machine the same way.
    r"""(?:^|[;|&`(])[\s'\"]*(?:sudo\s+)?(?:/[^\s;|&`(]*/)?"""
    r"(?:shutdown|reboot|halt|poweroff|init\s+[06]|telinit\s+[06]|"
    r"systemctl\s+(?:-\S+\s+)*(?:reboot|poweroff|halt|kexec))\b(?!=)",
    r"\bsudo\b",
    r"(?:^|\s)su\s+-",
    r"git\s+push\s+(?:[^|;&]*\s)?(?:--force(?!-with-lease)|-f\b)",
    r"git\s+reset\s+--hard\b",
    r"git\s+branch\s+-D\b",
    r"git\s+branch\s+-d\b",                # local branch delete (gentle form)
    r"git\s+branch\s+--delete\b",
    r"git\s+push\s+[^|;&]*--delete\b",     # remote branch delete
    r"git\s+push\s+\S+\s+:\S",             # legacy 'git push origin :branch' delete
    r"git\s+tag\s+-d\b",                   # tag delete
    r"git\s+tag\s+--delete\b",
    r"git\s+worktree\s+remove\b",
    # The stash stack belongs to the REPOSITORY, not to a worktree. Four
    # sessions working in worktrees of one repository share it, so a pop
    # takes whatever is on top — which may be another session's work,
    # applied into the wrong tree with nothing to say it happened. One
    # session reached for it on 2026-09-18 with three others running.
    #
    # Anchored on the SUBCOMMAND, past git's own options: matching the
    # word anywhere would refuse `git commit -m "drop the stash usage"`,
    # which is how the shutdown pattern once cost a session its commit.
    # `list` and `show` are reads and stay available. Any of git's own
    # options may stand before the subcommand: `--git-dir=X stash` and
    # `--work-tree X stash` passed while only four were listed. Each option
    # reads ONE way -- a value never starts with `-`, a flag starts with a
    # word character after its dashes -- or the group backtracks
    # exponentially: `git --a --a ... x` took seconds per added token.
    # The program may be path-qualified, quoted or escaped (`/usr/bin/git`,
    # `"git"`, `\git`); the shell runs git all the same.
    r"""(?:^|[;|&`(])[\s'\"]*(?:sudo\s+)?(?:/[^\s;|&`(]*/)?\\?git['\"]?\s+"""
    r"(?:(?:(?:-[Cc]|--git-dir|--work-tree|--namespace|--exec-path|"
    r"--config-env|--super-prefix)\s+(?:\"[^\"]*\"|'[^']*'|[^\s\"'-])"
    r"(?:\"[^\"]*\"|'[^']*'|[^\s\"'])*"
    r"|--?\w[\w-]*(?:=\S+)?)\s+)*"
    r"stash\b(?!\s+(?:list|show)\b)",
    # `-fd` was the only spelling this caught. `git clean -f -d` and
    # `git clean -xdf` — the forms people actually type, and the more
    # destructive ones — matched nothing and fell through to the confirm
    # gate, which under an unattended profile means they ran. Match the
    # FLAGS instead of one spelling of them: force, plus either recursing
    # into directories or including ignored files, in any order and
    # across any number of tokens.
    r"git\s+clean\b"
    r"(?=[^;|&]*(?:\s-[a-zA-Z]*f[a-zA-Z]*\b|\s--force\b))"
    r"(?=[^;|&]*\s-[a-zA-Z]*[dx][a-zA-Z]*\b)",
    # Committing under someone else's name, or with a forged date. The
    # auto-allow entry for `git commit -m` anchors on the message flag
    # and ignores the rest of the line, so this ran unattended.
    r"git\s+commit\b[^;|&]*--author[=\s]",
    r"git\s+commit\b[^;|&]*--date[=\s]",
    r"git\s+update-ref\s+-d\b",
    r"git\s+filter-(?:branch|repo)\b",     # history rewriting
    r">\s*/dev/(sd|nvme|hd|xvd)",
    r">\s*/etc/",
    r"\bchmod\s+-?R?\s*777\b",
    # `chmod 0777` and `chmod a+rwx` are the same act and neither matched.
    # Worse than undenied: chmod is on the AUTO-ALLOW list, whose comment
    # says "any chmod except 777 (deny-list)" — so `chmod 0777 /etc/passwd`
    # ran with no prompt at all. Deny is checked before auto-allow, so
    # covering the spellings here is what makes that comment true.
    r"\bchmod\b[^;|&]*\s0?777\b",
    r"\bchmod\b[^;|&]*\s[ugoa]*\+rwx\b",
    r":\s*\(\s*\)\s*\{",  # fork bomb
    r"\b(?:curl|wget2|wget|lynx|curlie)\b" + _FETCH_GAP + r"\|\s*" + _SINK,
    # Fetch-and-run with anything in between. The two above require the
    # shell to be the IMMEDIATE next stage, so `curl u | tee /tmp/x | sh`
    # defeated them, and so did piping into an interpreter rather than a
    # shell. It is the install idiom, the payload is remote code the rest
    # of the stack never sees, and an arbitrary project folder is exactly
    # where a model reaches for it.
    #
    # The stage gap excludes the pipe, so a pipe run has one parse (the
    # 2**n repair); it also stops at the next fetch word, so a run of fetch
    # words is one pass (see _FETCH_GAP above).
    r"\b(?:curl|wget)\b" + _FETCH_STAGE + r"\|(?:" + _FETCH_STAGE + r"\|)*"
    r"\s*" + _SINK,
    # Process substitution feeding a shell or interpreter (wave
    # s-deny-procsubst): the sink word is the command, the fetcher stands
    # inside `(...)`. `bash <(curl ...)` ran a fetched script as bash's own
    # input; `bash < <(curl ...)` is the same through a redirect, and
    # `. <(curl ...)` sources it. The redirect group reads at most two `<`
    # tokens -- no unbounded repeat, one pass.
    r"\b(?:source|sh|bash|zsh|dash|ksh|mksh|ash|python[23]?|perl|ruby|node)\b"
    r"\s*(?:<?\s*){0,2}\(\s*" + _FETCHER,
    # The dot-source spelling: `. <(curl -s URL)` -- the dot stands where a
    # command stands (line start or behind a separator), never inside a word,
    # so a prose sentence like "see . (curl)" does not match.
    r"(?:^|[;&|`(]\s*)\.\s*<?\(\s*" + _FETCHER,
    # stderr+stdout pipe (`|&`): the same fetch-and-run through a pipe the
    # two entries above never read, because their gap stops at `|` alone.
    r"\b(?:curl|wget2|wget|lynx|curlie)\b"
    + _bounded_fetch_gap(_FETCH_GAP_MAX)
    + r"\|&\s*" + _SINK,
    # Fetch-then-run through a FILE: a write by a fetcher (-o/-O/-sSLo, the
    # flag a fetched payload needs to land on disk), a separator, and a
    # shell or interpreter that runs what was written. `curl URL && sh
    # go.sh` runs a LOCAL script after a fetch that wrote nothing and stays
    # allowed -- the write flag is the difference the entry reads. `wget -O
    # f URL && tar xf f` stays allowed -- tar is not a sink, and the dot
    # branch reads the source spelling `. ./f`.
    r"\b(?:curl|wget2|wget|lynx|curlie)\b"
    r"\s+-{1,2}[oOsS]\S{0,32}\s+[^|\s;&]{1,256}\s+"
    + _bounded_fetch_gap(_FETCH_GAP_MAX) +
    r"(?:[;&]\s*){1,2}"
    r"(?:" + _SINK + r"|\.\s*/?[\w./-]{1,256}\b|" + r"\.<?\(\s*" + _FETCHER + r")",
    # ... -o /tmp/i writes the payload; `sh /tmp/i` runs it. The URL is
    # read by the gap (any text the fetcher accepts), the write flag is
    # spelled -o/-O/--output/--output-document (a shortened class so a
    # hostile flag run stays one pass).
    # Interpreter reading its PROGRAM from stdin: `awk -f /dev/stdin` runs
    # the fetched text as a program; `curl | jq .` filters data and stays
    # allowed, because without -f nothing fetched is executed.
    r"\b(?:curl|wget2|wget|lynx|curlie)\b"
    + _bounded_fetch_gap(_FETCH_GAP_MAX)
    + r"\|\s*(?:awk|sed|jq)\s+-[fF]\b",
    # Privilege runners beside `sudo` / `su -`: the same fetched payload
    # through the runner an unattended profile answers for.
    r"\bpkexec\b",
    r"\bdoas\b",
    r"\bsu\s+\S+\s+-c\b",
    # Command substitution run as code: the fetched text lands inside `$()`
    # and the shell executes it as the -c script or the eval argument -- no
    # pipe ever appears in the line, so no pipe entry can catch it.
    r"\b(?:sh|bash|zsh|dash|ksh|mksh|ash)\b\s+-c\s*[\"']?\$\(\s*" + _FETCHER,
    r"\beval\s*[\"']?\$\(\s*" + _FETCHER,
    r"\beval\s+`\s*" + _FETCHER,
    r"--break-system-packages\b",
    r"\bnpm\s+publish\b",
    r"\bpip\s+install\b[^|;]*--target\s+/(?:usr|etc|bin|lib|var)",
    r"\bcrontab\s+-r\b",
    # `rm -rf ~` is denied above; `find ~ -delete` was not, and it empties
    # the same directory. Measured through the whole gate: under
    # bypassPermissions every one of `find ~ -delete`, `find / -delete`,
    # `find $HOME -delete` and `find ~ -type f -exec rm {} \;` came back
    # ALLOWED, while the rm spelling of the same act was refused. The rule
    # existed as a sentence and the mechanism permitted its opposite.
    #
    # Same repair as the `git clean` entry above: match what the command
    # DOES, not one spelling of it. Two conditions, either order, any
    # number of tokens between them — a destructive action, and a search
    # root that is absolute or home-anchored. A relative root is left to
    # the ordinary gate on purpose: `find . -name '*.pyc' -delete` inside a
    # workspace is honest cleanup, and blanket-denying it would push the
    # model towards spellings nobody has thought about.
    r"\bfind\b"
    r"(?=[^;|&]*\s(?:~|\$\{?HOME\}?|/))"
    r"(?=[^;|&]*\s-(?:delete\b|(?:exec|execdir|ok|okdir)\s+"
    r"(?:rm|rmdir|unlink|shred|truncate|dd)\b))",
    # Reading the OS credential store, where DELFIN keeps API keys when
    # agent.credentials.store selects it. The keyring is read by the DELFIN
    # process only; a command that prints an entry hands the key to the
    # transcript. Command position for the CLIs (a grep for the word
    # stays free), anywhere for the Python call and the D-Bus service name.
    # Not a boundary on its own: the sandbox unsets DBUS_SESSION_BUS_ADDRESS
    # and the socket guard refuses the bus socket; an obfuscated python -c
    # is caught there, not here.
    r"""(?:^|[;|&`(])[\s'\"]*(?:sudo\s+)?(?:/[^\s;|&`(]*/)?"""
    r"(?:secret-tool\s+(?:lookup|search)|"
    r"security\s+(?:find-(?:generic|internet)-password|dump-keychain)|"
    r"keyring\s+get)\b",
    r"\bpython[\w.]*\s+(?:-\S+\s+)*-m\s+keyring\b",
    r"\bkeyring\s*\.\s*get_(?:password|credential)\b",
    r"\borg\.freedesktop\.secrets\b",
    r"\bGet-StoredCredential\b",
)
