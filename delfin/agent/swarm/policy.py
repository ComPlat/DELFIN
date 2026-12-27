"""swarm role policy: role deny patterns as DATA (package SWP).

The role policies are data here, so a swarm's members get the same
enforced practice the operators' own waves run under (see
docs/SWARM_PRACTICE.md). A role policy is a list of deny RE patterns; a
member's effective policy is COMMON + role extras + NO_PUSH, composed at
runtime.

Nothing here hard-codes a home path, user name or host: the "other
people's homes" and the member's own ``~/.delfin`` reads are derived from
``Path.home()`` (or the caller-supplied home) at call time.

These are REPO-tier deny patterns (the member's own
``<worktree>/.delfin/settings.json`` is that worktree's repo settings
file, and ``kit_settings._merge`` makes deny_patterns tighten-only, so a
member cannot loosen its own policy).
"""

from __future__ import annotations

import re
from pathlib import Path

from ..shell_deny import BASH_DENY_PATTERNS


class PolicyError(ValueError):
    """A role policy cannot be built, with the reason in prose."""


#: git's own options that carry a value, so the subcommand is not mistaken
#: for one of their arguments. The long names are written out because the
#: deny patterns below have to recognise them: an option the pattern does not
#: know (`-C .`, `-c a=b`) stands between `git` and the subcommand and hid it
#: from every rule that read the two words as adjacent (measured 2026-12-08,
#: rework round 3 of #1098: `git -C . clone` was ALLOWED).
_GIT_VALUE_OPTS = ("git-dir", "work-tree", "namespace", "exec-path",
                   "config-env", "super-prefix")
_GIT_VALUE_OPTS_RE = "|".join(_GIT_VALUE_OPTS)

#: A command position: the start of the text, after a separator, or after a
#: word that runs the next one. A git word that only MENTIONS a command
#: (`grep -rn "git clone" docs/`, a commit message) stands at none of these,
#: and was refused by the unanchored rules this replaces (measured
#: 2026-12-08: `grep -rn "git clone" docs/` was refused although it runs no
#: git call at all).
#:
#: The verbs that run the next word include the shells and a privilege
#: escalator: a call prefixed by one of them stands at a command position
#: whether or not the token after it was counted below.
_AT_A_CALL = (r"(?:^|[;|&`(]\s*"
              r"|\b(?:xargs|exec|eval|command|env|nohup|time|nice|setsid"
              r"|stdbuf|then|do|else)\s+)")

#: The program word, optionally quoted or path-qualified.
#:
#: A program word the SHELL runs need not be bare: `"git" clone`, `'git'
#: clone` and `\git clone` all run git, and the first cut read only the
#: trailing quote of a quoted word -- so a leading quote or a backslash put
#: the word out of reach of every rule below (measured 2026-12-08: five such
#: spellings ALLOWED while `git clone` was refused). The opening quote or
#: escape is matched here, and `_AT_A_CALL` gained the quoted forms for the
#: same reason: a quote opens a command position just as a parenthesis does.
_GIT = r"(?:/[^\s;|&`(]*/)?[\"'\\]?git['\"]?"

#: git's own options before the subcommand, one parse per token.
#:
#: EVERY branch here is excluded from every other by a lookahead, and the
#: separation is what makes the group LINEAR. The first cut put the value
#: options and a generic `--?\w+` flag in one alternation; `-C` matched both,
#: so `git -C -C -C ...` had exponentially many parses and the gate hung:
#: measured 2026-12-08 with `scratch/probe_backtracking.py`, 20 option tokens
#: cost 240 ms and 30 cost more than ten seconds, on a pattern the gate runs
#: over every view of EVERY command. The product documents the same hazard
#: for the stash rule (``api_client._DEFAULT_BASH_DENY_PATTERNS``: "a value
#: never starts with `-`, a flag starts with a word character after its
#: dashes -- or the group backtracks exponentially"). Measured after the
#: split: 0.6 ms at 40 repeated tokens.
#:
#:   -C/-c VALUE          any next token is the value
#:   --NAME=VALUE         the long value options, attached form
#:   --NAME VALUE         the long value options, separate form
#:   --other              any other long option, never one of the names
#:   -x                   a short option that is not -C/-c and not `--`
#:
#: A VALUE may start with `-`: git takes the next token whatever it is
#: (`git -C -x status` answers "cannot change to '-x'", and `git --namespace
#: -x init d` made a repository). Forbidding a leading dash let `git -C -x
#: clone ...` and `git --git-dir -x update-ref ...` past every rule built on
#: this group (measured 2026-12-26). The value position stays the only
#: reading of the token after a value option -- the short and long flag
#: branches exclude the value options by lookahead -- so each token still
#: has one parse and the group stays linear.
_GIT_OPTS = (r"(?:(?:-C|-c)[ \t]+\S+[ \t]+"
             r"|--(?:" + _GIT_VALUE_OPTS_RE + r")=\S+[ \t]+"
             r"|--(?:" + _GIT_VALUE_OPTS_RE + r")[ \t]+\S+[ \t]+"
             r"|--(?!(?:" + _GIT_VALUE_OPTS_RE + r")(?:[=\s\t]))[^\s;|&]+[ \t]+"
             r"|-(?!-)(?![Cc][ \t])[^\s;|&]+[ \t]+)*")

#: A git call at a command position, git's own options read through: the
#: subcommand follows directly.
_GIT_CALL = _AT_A_CALL + _GIT + r"[ \t]+" + _GIT_OPTS

#: A program that RUNS the string handed to it (an interpreter or a shell)
#: at a command position; what follows is its payload text.
_RUNS_A_STRING = (_AT_A_CALL + r"(?:[^\s;|&]*/)?(?:python[0-9.]*|perl|ruby"
                  r"|node|php|sh|bash|zsh|dash|lua|tclsh)\b")

#: The subcommand's own flags, before the verb that decides what it does
#: (`git worktree -f add`).
_GIT_FLAGS = r"(?:--?[^\s;|&]+[ \t]+)*"

#: The shapes that make a SECOND REPOSITORY in a member's worktree. A member
#: works in the one worktree it was started in: another tree beside it is
#: what w166 left behind, files the stage cannot tell from work.
#:
#: These replace four UNANCHORED patterns (`git\s+clone\b` and its siblings),
#: which decided from the prose and were wrong in both directions (measured
#: 2026-12-08, rework round 3 of #1098):
#:
#:   allowed, although they make a tree --
#:     git -C . clone, git -c a=b clone, git --no-pager clone,
#:     git --bare init, git -C . worktree add, git -c alias.c=clone c
#:   refused, although they run nothing --
#:     grep -rn "git clone" docs/, git commit -m "... git clone ..."
#:
#: The stage-side hold (`stages.nested_repo_roots`, `stages.uncommitted`) is
#: the boundary; this list is the first line, so it has to be right about
#: both directions. What a pattern CANNOT see is an interpreter payload it
#: could only recognise by matching prose (`python3 -c "os.system('git
#: clone')"`), which is why one branch below is a program rule and why the
#: stage answers fail-closed for the rest.
SECOND_TREE_DENY_PATTERNS: tuple[str, ...] = (
    _GIT_CALL + r"clone\b",
    _GIT_CALL + r"worktree[ \t]+"
    + _GIT_FLAGS + r"add\b",
    _GIT_CALL + r"submodule[ \t]+"
    + _GIT_FLAGS + r"add\b",
    # `git init` only makes a second repository when it writes one the
    # worktree does not already hold: a bare one, or one whose git directory
    # is somewhere else.
    _AT_A_CALL + r"(?=[^;|&]*(?:--bare|--separate-git-dir)\b)"
    + _GIT + r"[ \t]+" + _GIT_OPTS + r"init\b",
    # The same three behind an alias defined on the SAME command line:
    # `git -c alias.c=clone c a b` runs clone, so the alias body is what
    # decides. A body that is shell text (`alias.x='!git clone ...'`) names
    # the command itself and is caught by the rules above.
    _AT_A_CALL + _GIT + r"[ \t]+[^;|&]*-c[ \t]+[\"']?alias\.[\w.-]+="
    r"(?:clone|worktree|submodule|init)\b",
    # A program that RUNS the string handed to it. The text is the only place
    # this shape is visible at all, and it was refused before; not losing it
    # is what keeps this change from trading one hole for another. The list
    # is the interpreters a member's tree plausibly carries, plus the two
    # shells: `sh -c 'git clone ...'` and `bash -c '...'` run it exactly as
    # `python -c` does, and leaving them out refused the direct spelling
    # while allowing the wrapped one (measured 2026-12-08: `sh -c 'git clone
    # . inner'` was allowed until the shell was named here).
    _RUNS_A_STRING + r"[^|&]*?\bgit\b[^|&]*?\b(?:clone\b|submodule[ \t]+add\b"
    r"|worktree[ \t]+add\b|init\b[^|&]*(?:--bare|--separate-git-dir)\b)",
)


#: The plumbing commands that BUILD A COMMIT (or its objects or refs) without
#: going through ``git commit``: ``commit-tree`` writes a commit object,
#: ``update-ref`` moves a branch onto any object, ``hash-object -w`` stores a
#: loose object (``-w`` is the writing form; bare ``hash-object <path>`` prints
#: a hash and stores nothing, and stays allowed -- ``read_only_shapes.py``).
#: A member that used them sidestepped DELFIN's commit path and with it the
#: trailer, the signers check and every stage that reads the message
#: (measured: night-recall zz-fix, SQC engine-spike, night-sec-refs built
#: commits this way because the commit path appended what the checkers
#: refused -- package cpl fixes the producer too). ``git am`` was already
#: refused for the same reason below: patch application "writes files the
#: write-scope check cannot see"; plumbing writes refs the ref cage cannot
#: see. The shapes mirror SECOND_TREE_DENY_PATTERNS and its measurement:
#: anchored at a command position, git's own options read through, quoted and
#: path-qualified program words caught, a MENTION in prose left alone, the
#: same behind a same-command-line alias and inside an interpreter payload.
GIT_PLUMBING_DENY_PATTERNS: tuple[str, ...] = (
    _GIT_CALL + r"commit-tree\b",
    _GIT_CALL + r"update-ref\b",
    # only the writing form stores an object; the read stays available.
    _GIT_CALL
    + r"hash-object\b(?=[^;|&]*(?:\s-w\b|\s--write\b))",
    # The same verbs behind an alias defined on the SAME command line.
    _AT_A_CALL + _GIT + r"[ \t]+[^;|&]*-c[ \t]+[\"']?alias\.[\w.-]+="
    r"(?:commit-tree|update-ref)\b",
    # A program that RUNS the string handed to it; the text is the only
    # place this shape is visible (see SECOND_TREE_DENY_PATTERNS).
    _RUNS_A_STRING + r"[^|&]*?\bgit\b[^|&]*?\b(?:commit-tree\b|update-ref\b"
    r"|hash-object\b[^|&]*(?:-w\b|--write\b))",
)


# ---------------------------------------------------------------------------
# Member-wide COMMON patterns. Every role refuses all of these.
#
# The vocabulary mirrors the operators' proven per-worktree deny file
# (the write-tighten model) translated into pathless/runtime forms:
# nothing here is tied to a concrete machine, user or home.
# ---------------------------------------------------------------------------

COMMON_DENY_PATTERNS: tuple[str, ...] = (
    # the product's shell deny list, the one definition every shell entry
    # point reads (``shell_deny``); the member-wide rules below extend it
    *BASH_DENY_PATTERNS,
    # delete nothing (mv to .gate/ instead)
    r"(?:^|[;|&`(]|\s)rm\s",
    r"\bunlink\b",
    r"rmtree",
    r"\bos\.remove\(",
    r"\.unlink\(",
    r"\bshred\b",
    # repository hygiene: a member works in the one worktree it was started in.
    # A second tree inside it is what w166 left behind (``.worktree-a1``,
    # ``.worktree-base``) -- files the stage cannot tell from work, and a
    # checkout nobody asked for. `git worktree add` was already here; the
    # shapes that make the same thing without touching the (read-only) shared
    # ``worktrees`` directory are named beside it. `git clone` writes only
    # inside the member's own tree, so the narrowed git MOUNT cannot refuse it
    # (measured 2026-12-06); this list is the layer that does, and
    # `stages.nested_repo_roots` still holds whatever gets through another way.
    #
    # The four shapes are anchored at a command position and read git's own
    # options now; see SECOND_TREE_DENY_PATTERNS for what that fixed and the
    # measurement behind it.
    *SECOND_TREE_DENY_PATTERNS,
    r"git\s+fetch\b",
    r"git\s+pull\b",
    # patch application writes files the write-scope check cannot see:
    # only the dry run (--check, taken as a whole flag) is allowed
    r"git\s+apply\b(?![^;|&]*--check(?:\s|$|[;&|]))",
    r"git\s+am\b",
    r"(?:^|[;&`(>\{\}]\s*)patch\s",
    # git plumbing that assembles a commit (or its objects/refs) beside the
    # commit path: named above with the measurement behind each shape.
    *GIT_PLUMBING_DENY_PATTERNS,
    # tests only through the project's test entry; a bare `pytest` is a
    # command only when it stands on its own (not inside `pytest.ini` or
    # `pytest-results.txt`)
    r"python\s+-m\s+pytest\b",
    r"python3\s+-m\s+pytest\b",
    r"(?:^|[;&`(>\s])pytest(?=\s|$|[;&|])",
    # no "||" chains, and no unicode / whitespace look-alikes that fake a
    # separator (FULLWIDTH SEMICOLON, NBSP, ZERO WIDTH SPACE, ...)
    r"\|\|",
    r"[\u00a0\u200b\u202f\uFF1B\uFD3E\uFD3F\u2212\u2011]",
    # cluster control is DELFIN's job list, never the raw commands
    r"(?:^|[;|&`(]\s*|\bxargs\s+|\bexec\s+)(?:squeue|sbatch|scancel|scontrol)\b",
    # secret env reads
    r"(?:^|[;|&`(]\s*)(?:env|printenv|set)\s*(?:$|[;|&>])",
    r"\bprintenv\b",
    r"\$\{?\w*(?:KEY|TOKEN|SECRET|PASSW)\w*",
    r"environ\b[^;|&]*(?:KEY|TOKEN|SECRET|PASSW)",
    r"getenv\([^)]*(?:KEY|TOKEN|SECRET|PASSW)",
    r"/proc/[^\s]*/environ",
    # secret stores (pathless so no home is hard-coded)
    r"\.ssh\b",
    r"\.env(?:\b|\.)",
    r"\.pem\b",
    r"(?:\.|/)(?:id_rsa|id_ed25519|id_dsa)\b",
    # own policy files and credential stores
    r"\.delfin/(?:settings|trusted_workspaces|mcp_servers)",
    # "credentials" is refused everywhere except a Python module named
    # credentials.py (code, not secrets)
    r"credentials(?!\.py\b)",
)

#: NO push for EVERY role: the push is done by the user/bot, never a member.
#:
#: The first rule reads the two words as adjacent, so a global option before
#: the subcommand (`git -C . push`, `git --no-pager push`, `git -c a=b push`)
#: hid it (measured 2026-12-26: no builder pattern refused `git -C . push
#: origin main`). It stays, for every text it refuses; the rules after it
#: read git's options through, follow a same-line alias, and look into a
#: payload, exactly as SECOND_TREE_DENY_PATTERNS does.
NO_PUSH_PATTERNS: tuple[str, ...] = (
    r"git\s+push\b",
    _GIT_CALL + r"push\b",
    _AT_A_CALL + _GIT + r"[ \t]+[^;|&]*-c[ \t]+[\"']?alias\.[\w.-]+=push\b",
    _RUNS_A_STRING + r"[^|&]*?\bgit\b[^|&]*?\bpush\b",
)

#: A reviewer (and QS) commits no product code -- only its adversarial
#: tests. `git add`/`git commit` that touch delfin/ (or stage everything)
#: are refused; staging ``tests/test_*_adversarial.py`` stays allowed.
#: Each rule twice: as the two adjacent words (kept, for every text it
#: refuses) and with git's own options read through (`git -C . add
#: delfin/x.py`, `git -c a=b commit -a`), which the adjacent form missed.
_REVIEWER_COMMIT_ALL = r"commit\b[^;|&]*\s(?:--all\b|-[b-zA-Z]*a[a-zA-Z]*\b)"
_REVIEWER_STAGE_CODE = (r"(?:add|commit\s+-a|commit\s+--all)\b[^;|&]*"
                        r"(?:\sdelfin/|\s-A\b|\s--all\b|\s\.(?:\s|$))")
REVIEWER_NO_CODE_PATTERNS: tuple[str, ...] = (
    r"git\s+" + _REVIEWER_COMMIT_ALL,
    r"git\s+" + _REVIEWER_STAGE_CODE,
    _GIT_CALL + _REVIEWER_COMMIT_ALL,
    _GIT_CALL + _REVIEWER_STAGE_CODE,
)

#: A QS runs only the QS test entry, never a product test run.
QS_TEST_SCOPE_PATTERNS: tuple[str, ...] = (
    r"gate\s+tests/[^;\|&]*\.py",
)


#: Role -> extra deny patterns. The DATA a caller or a test reads. The
#: effective policy of a role = COMMON + home-derived + NO_PUSH + extras.
ROLE_DENY: dict[str, tuple[str, ...]] = {
    "builder": (),
    "reviewer": REVIEWER_NO_CODE_PATTERNS,
    # QS may commit neither product code nor (like a reviewer) touch it.
    # Its test running is restricted to the QS entry.
    "qs": REVIEWER_NO_CODE_PATTERNS + QS_TEST_SCOPE_PATTERNS,
}


def _home_owner(home: Path) -> str:
    """The first path component after a ``home`` mount, as the owner key.

    ``/home/<user>``                 -> ``<user>``
    ``/home/alice/team/one``          -> ``alice``   (nested home tree)
    ``/pfs/data6/home/alice/team/one``  -> ``alice``
    When no ``home`` component exists, the final part is the fallback.
    """
    parts = home.parts
    for i, part in enumerate(parts):
        if part == "home" and i + 1 < len(parts):
            return parts[i + 1]
    return home.name


def home_deny_patterns(home: Path | str | None = None) -> list[str]:
    """The home-derived deny patterns, built at runtime from ``home``.

    Returns the patterns that refuse other users' homes (absolute and via
    ``~user`` expansion) while protecting the member's own, plus reads of
    the member's own ``~/.delfin``. No concrete path is a literal here.
    """
    resolved = Path(home) if home is not None else Path.home()
    resolved = resolved.expanduser()
    owner = _home_owner(resolved)
    esc = re.escape(owner)
    return [
        # tilde / $HOME forms toward the member's own .delfin are refused,
        # like the absolute form below (the user's own state is off-limits)
        r"(?:~|\$HOME|\$\{HOME\})/\.delfin\b",
        # walking OUT of the member's own home via '..' lands in another
        # user's territory by definition -- refuse it.  This never blocks a
        # legitimate command: a member's own files live *inside* ~, and any
        # '../' past the home root is someone else's.
        r"(?:~|\$HOME|\$\{HOME\})/(?:\.\./)+",
        # the member's own home .delfin, derived (no literal user/path)
        re.escape(str(resolved)) + r"/\.delfin\b",
        # absolute other-user homes: /home/<OTHER>/... and
        # /pfs/dataN/home/<OTHER>/... ; the member's own is protected
        r"/home/(?!" + esc + r"/)[\w.-]+/",
        r"/pfs/data\d+/home/(?!" + esc + r"/)[\w.-]+/",
        # ~<OTHER>/ home expansion; the member's own ~<owner>/ is allowed
        r"~(?!" + esc + r"/)[\w.-]+/",
    ]


def deny_patterns_for(role: str, *, home: Path | str | None = None
                      ) -> list[str]:
    """The role's effective deny pattern list, deduped, in stable order.

    Raises :class:`PolicyError` for an unknown role -- an unknown role is
    a typo today and a permission widening tomorrow (same rule the spec's
    closed vocabulary enforces).
    """
    if role not in ROLE_DENY:
        raise PolicyError(
            f"unknown role {role!r} (valid: {sorted(ROLE_DENY)})")
    merged: list[str] = []
    for group in (COMMON_DENY_PATTERNS,
                  tuple(home_deny_patterns(home)),
                  NO_PUSH_PATTERNS,
                  ROLE_DENY[role]):
        for pattern in group:
            if pattern not in merged:
                merged.append(pattern)
    return merged
