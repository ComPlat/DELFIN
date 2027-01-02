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

__all__ = ["BASH_DENY_PATTERNS", "GIT_OPTIONS", "git_options"]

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

#: git's own options that carry a value, so the subcommand is not mistaken
#: for one of their arguments. The long names are written out because the
#: deny patterns have to recognise them: an option the pattern does not
#: know (`-C .`, `-c a=b`) stands between `git` and the subcommand and hid it
#: from every rule that read the two words as adjacent (measured 2026-12-08,
#: rework round 3 of #1098: `git -C . clone` was ALLOWED).
_GIT_VALUE_OPTS = ("git-dir", "work-tree", "namespace", "exec-path",
                   "config-env", "super-prefix")
_GIT_VALUE_OPTS_RE = "|".join(_GIT_VALUE_OPTS)


def git_options(token_end: str = "") -> str:
    r"""git's own options before the subcommand, one parse per token: the
    one grammar every deny pattern uses to read past them
    (``swarm.policy._GIT_OPTS`` is ``git_options()``).

    EVERY branch is excluded from every other by a lookahead, and the
    separation is what makes the group LINEAR. The first cut put the value
    options and a generic `--?\w+` flag in one alternation; `-C` matched
    both, so `git -C -C -C ...` had exponentially many parses and the gate
    hung (measured 2026-12-08: 20 option tokens cost 240 ms, 30 more than
    ten seconds; after the split 0.6 ms at 40).

      -C/-c VALUE          any next token is the value
      --NAME=VALUE         the long value options, attached form
      --NAME VALUE         the long value options, separate form
      --other              any other long option, never one of the names
      -x                   a short option that is not -C/-c and not `--`

    A VALUE may start with `-`: git takes the next token whatever it is
    (`git -C -x status` answers "cannot change to '-x'"). Forbidding a
    leading dash let `git -C -x clone ...` past every rule built on this
    group (measured 2026-12-26).

    *token_end* is a lookbehind every option token must pass. A pattern
    that is not anchored at a command position (``git\s+reset``) is
    retried at every ``git`` in the line, and a group that may consume the
    next ``git`` made ``git -C git -C ...`` cost the square of its length
    (measured 2027-01-02: 0.019 s at 500 repeats, 0.075 s at 1000).
    ``(?<!git)`` stops a token at a word that ends in ``git``, so the
    attempts read disjoint spans. It refuses nothing less: a match whose
    run holds such a token also matches from the ``git`` that token ends
    with, because that is a start of the same pattern and the rest of the
    match is its suffix.
    """
    e = token_end
    return (r"(?:(?:-C|-c)[ \t]+\S+" + e + r"[ \t]+"
            r"|--(?:" + _GIT_VALUE_OPTS_RE + r")=\S+" + e + r"[ \t]+"
            r"|--(?:" + _GIT_VALUE_OPTS_RE + r")[ \t]+\S+" + e + r"[ \t]+"
            r"|--(?!(?:" + _GIT_VALUE_OPTS_RE + r")(?:[=\s\t]))[^\s;|&]+"
            + e + r"[ \t]+"
            r"|-(?!-)(?![Cc][ \t])[^\s;|&]+" + e + r"[ \t]+)*")


#: git's own options for a pattern that is not anchored at a command
#: position (see :func:`git_options`).
GIT_OPTIONS = git_options(r"(?<!git)")

#: A git call, its own options read through: the subcommand follows.
#: `git -p reset --hard`, `git --no-pager branch -D x` and `git -C sub
#: clean -fdx` passed every rule below while they read `git` and the
#: subcommand as adjacent words (measured 2027-01-02 on main 8385e6de4,
#: all four tiers).
_GIT_CMD = r"git\s+" + GIT_OPTIONS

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
    _GIT_CMD + r"push\s+(?:[^|;&]*\s)?(?:--force(?!-with-lease)|-f\b)",
    _GIT_CMD + r"reset\s+--hard\b",
    _GIT_CMD + r"branch\s+-D\b",
    _GIT_CMD + r"branch\s+-d\b",           # local branch delete (gentle form)
    _GIT_CMD + r"branch\s+--delete\b",
    _GIT_CMD + r"push\s+[^|;&]*--delete\b",  # remote branch delete
    _GIT_CMD + r"push\s+\S+\s+:\S",  # legacy 'git push origin :branch' delete
    _GIT_CMD + r"tag\s+-d\b",              # tag delete
    _GIT_CMD + r"tag\s+--delete\b",
    _GIT_CMD + r"worktree\s+remove\b",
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
    _GIT_CMD + r"clean\b"
    r"(?=[^;|&]*(?:\s-[a-zA-Z]*f[a-zA-Z]*\b|\s--force\b))"
    r"(?=[^;|&]*\s-[a-zA-Z]*[dx][a-zA-Z]*\b)",
    # Committing under someone else's name, or with a forged date. The
    # auto-allow entry for `git commit -m` anchors on the message flag
    # and ignores the rest of the line, so this ran unattended.
    _GIT_CMD + r"commit\b[^;|&]*--author[=\s]",
    _GIT_CMD + r"commit\b[^;|&]*--date[=\s]",
    _GIT_CMD + r"update-ref\s+-d\b",
    _GIT_CMD + r"filter-(?:branch|repo)\b",  # history rewriting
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
    r"\bcurl\b" + _FETCH_GAP + r"\|\s*(?:sh|bash|zsh)",
    r"\bwget\b" + _FETCH_GAP + r"\|\s*(?:sh|bash|zsh)",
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
    r"\s*(?:sh|bash|zsh|python3?|perl|ruby|node)\b",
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
    # A git alias the deny tier cannot read (from the environment, from
    # ``--config-env``, a value that does not split or that the shell
    # expands when it runs, a name the line's aliases lead to that git does
    # not know): the verb it runs is unknown, so it is refused. The text is the view ``shell_expand.deny_views`` gives
    # such a call (``UNRESOLVED_GIT_ALIAS``); a NUL stands in no command.
    # Last, so the index of every earlier entry stays as tests pin it.
    r"\x00git alias not resolved\x00",
    # A command past the nesting bound that still runs a command line
    # (``shell_expand.past_the_bound``, ``NESTED_PAST_BOUND``): the tier
    # does not open it, so it refuses it.
    r"\x00shell nesting past the bound\x00",
)
