"""Which shell command plan mode runs: the one rule for every path.

Plan mode changes nothing, and it used to refuse the ``bash`` tool by
NAME on the native and MCP paths while the external-CLI hook already ran
a command of a read-only form. A plan turn then lost every ``ls``,
``git status`` and ``git log`` it reached for (measured on the terminal
agent: 16 of 19 read-only steps refused, the turn stopped after three
refusals). The native gate (``api_client._execute_pinned``,
``_run_permission_gate``), the MCP gate (``_gate_mcp_tool``) and the CLI
hook (``cli_gate._plan_gate``) now all ask :func:`admits`; there is no
second copy of the rule.

A command it admits is then decided by the bash gate as in default mode
with nobody to ask (:func:`default_view`): the deny list, the secret
paths and the read gate still hold, and a command off the auto-allow
list is refused rather than put to a person.
"""
from __future__ import annotations

import dataclasses
import re
import shlex

from .git_global_options import git_global_words

#: Programs a plan-mode command may run: each prints what it reads and
#: changes nothing, with the options ``_plan_segment_read_only`` refuses.
_PLAN_READ_PROGRAMS = frozenset({
    "ls", "pwd", "cat", "head", "tail", "wc", "file", "stat", "which",
    "basename", "dirname", "realpath", "readlink", "echo", "grep", "egrep",
    "fgrep", "rg", "diff", "cmp", "comm", "cut", "tr", "uniq", "nl", "sort",
    "du", "df", "whoami", "uname", "id", "true", "false", "md5sum",
    "sha1sum", "sha256sum", "sha512sum", "cksum", "find", "cd", "git",
})
#: git sub-commands that read the repository.
_PLAN_GIT_READS = frozenset({
    "status", "diff", "log", "show", "blame", "ls-files", "ls-tree",
    "rev-parse", "describe", "shortlog", "cat-file", "rev-list",
    "merge-base", "name-rev", "for-each-ref", "count-objects",
    "check-ignore", "grep", "branch", "remote", "tag", "stash",
})
_PLAN_GIT_BRANCH_FLAGS = frozenset({
    "-a", "--all", "-r", "--remotes", "-v", "-vv", "--verbose",
    "--show-current", "--list", "-l"})
#: Shell text a plan-mode command may not contain: substitution,
#: redirection, sub-shells and groups, escapes, line breaks.
_PLAN_REFUSED_CHARS = frozenset("`$<>(){}\\\n\r")
#: Programs whose options can write or run a program: with an unquoted
#: glob in the command, a planted file name such as ``--output=x`` or
#: ``--pre=./y`` would become one of their options.
_PLAN_GLOB_UNSAFE = frozenset({"find", "sort", "rg", "git", "file", "uniq"})


def _unquoted_glob(cmd: str) -> bool:
    """Whether ``cmd`` has a ``*``, ``?`` or ``[`` outside quotes (one the
    shell expands into file names)."""
    quote = ""
    for c in cmd:
        if quote:
            if c == quote:
                quote = ""
        elif c in "'\"":
            quote = c
        elif c in "*?[":
            return True
    return False


def _plan_segment_read_only(words: list, globbed: bool = False) -> bool:
    """Whether one simple command (its words) only reads. ``globbed``: the
    command has an unquoted glob (``_unquoted_glob``)."""
    if not words:
        return False
    prog, rest = words[0], words[1:]
    if prog not in _PLAN_READ_PROGRAMS:
        return False
    if globbed and prog in _PLAN_GLOB_UNSAFE:
        return False
    if prog == "find":
        return not any(w in ("-exec", "-execdir", "-ok", "-okdir", "-delete",
                             "-fls") or w.startswith("-fprint") for w in rest)
    if prog == "sort":
        # -o FILE / --output writes; --compress-program runs a program.
        # A long option may be cut to any unique prefix: --co is
        # --compress-program, --o is --output.
        return not any(re.match(r"-[A-Za-z]*o", w) or w.startswith("--o")
                       or w.startswith("--co") for w in rest
                       if w.startswith("-"))
    if prog == "uniq":
        return len([w for w in rest if not w.startswith("-")]) <= 1
    if prog == "rg":
        # --pre runs a program on every file; --hostname-bin runs one.
        return not any(w.startswith(("--pre", "--hostname-bin"))
                       for w in rest)
    if prog == "file":
        return not any(w in ("-C", "--compile") for w in rest)
    if prog != "git":
        return True
    opts, i = git_global_words(rest)
    # --no-pager and -C only: -c, --git-dir, --exec-path, ... change what
    # git runs or where.
    if any(o not in ("--no-pager", "-C") or (o == "-C" and v is None)
           for o, v in opts):
        return False
    if i >= len(rest) or rest[i] not in _PLAN_GIT_READS:
        return False
    sub, sargs = rest[i], rest[i + 1:]
    # --output writes a file; --ext-diff runs a program; -O /
    # --open-files-in-pager opens the files in one. git takes any unique
    # prefix of a long option, so every --o... but --oneline is refused.
    if any((w.startswith("--o") and w != "--oneline") or w.startswith("--ext")
           for w in sargs):
        return False
    if sub == "grep" and any(re.match(r"-[A-Za-z]*O", w) for w in sargs):
        return False
    if sub == "branch":
        return all(w in _PLAN_GIT_BRANCH_FLAGS for w in sargs)
    if sub == "tag":
        # A pattern after --list, no other option (-d after -l deletes).
        return not sargs or (sargs[0] in ("-l", "--list") and not any(
            w.startswith("-") for w in sargs[1:]))
    if sub == "stash":
        return bool(sargs) and sargs[0] in ("list", "show")
    if sub == "remote":
        # Not `remote show`: it contacts the remote.
        return (all(w in ("-v", "--verbose") for w in sargs)
                or (sargs[:1] == ["get-url"] and len(sargs) == 2))
    return True


def _plan_read_only(cmd: str) -> bool:
    """Whether a shell command only reads, so plan mode may run it.

    An allow list, not a filter: every simple command of a pipeline or
    list (``|``, ``&&``, ``||``, ``;``) is one of ``_PLAN_READ_PROGRAMS``,
    spelled by its bare name, with no option that writes or runs a
    program; the text has no substitution, redirection, sub-shell,
    escape, background ``&`` or line break; a program whose options can
    write (``_PLAN_GLOB_UNSAFE``) is not run with an unquoted glob. Anything
    this reader cannot place is not read-only.

    Rejected: the auto-allow list (it admits touch, mkdir, cp, mv,
    git commit, python and pytest, which change files); refusing every
    command by the tool's name, as the native gate did (a plan turn looks
    at the repository with ls, git status and git log, and lost each of
    them).
    """
    cmd = str(cmd or "").strip()
    if not cmd or len(cmd) > 4000 or any(c in _PLAN_REFUSED_CHARS for c in cmd):
        return False
    try:
        lexer = shlex.shlex(cmd, posix=True, punctuation_chars=";&|")
        lexer.whitespace_split = True
        # No comments: shlex ends a word at '#', the shell does not, so
        # `echo a#b; rm x` read as `echo a` and the rm was never seen.
        # Read as a word, a '#' starts nothing the check could miss.
        lexer.commenters = ""
        tokens = list(lexer)
    except ValueError:
        return False
    globbed = _unquoted_glob(cmd)
    words: list = []
    for tok in tokens + [";"]:
        if tok in ("|", "||", "&&", ";"):
            if not _plan_segment_read_only(words, globbed):
                return False
            words = []
        elif tok and all(c in ";&|" for c in tok):
            return False            # &, |&, ;; and the like
        else:
            words.append(tok)
    return True


#: How a refusal names the forms, said the same on every path.
READ_ONLY_FORMS = (
    "ls, cat, head, tail, wc, grep, rg, find without -exec/-delete, "
    "git status/diff/log/show/branch, joined with |, &&, || or ; and with "
    "no redirection, substitution or glob handed to find, git or sort")


def admits(bare_name: str, args) -> bool:
    """Whether plan mode runs this call although its name is not on the
    read-only tool list: the foreground ``bash`` tool with a command of a
    read-only form (:func:`_plan_read_only`). ``bash_background`` stays
    refused: a job outlives the check of the turn that started it."""
    if bare_name != "bash" or not isinstance(args, dict):
        return False
    return _plan_read_only(str(args.get("command") or ""))


def default_view(perms):
    """The permissions a plan-mode read-only command is decided under:
    default mode, nobody to ask. None when they cannot be copied, which
    the caller treats as a refusal."""
    try:
        return dataclasses.replace(perms, mode="default",
                                   confirm_callback=None)
    except Exception:
        return None


# What a refused tool was reached for, and what answers the same
# question inside plan mode. Only entries where the substitute genuinely
# serves the SAME intent: a reader looking at a directory, a file or a
# pattern. There is deliberately no entry for the write tools -- nothing
# read-only replaces an edit, and inventing a consolation tool there
# would send the model somewhere it does not want to go.
_PLAN_READONLY_SUBSTITUTES: dict[str, str] = {
    "bash": ("list_files to see a directory, read_file to read a file, "
             "grep_file to search inside files"),
    "bash_background": ("list_files to see a directory, read_file to read "
                        "a file, grep_file to search inside files"),
}


# Lookups plan mode refuses at depth 0 (see _PLAN_DELEGATE_TOOLS for why
# they stay refused). Reached for, they mean a question, not work to plan.
_PLAN_LOOKUP_TOOLS: frozenset[str] = frozenset({"web_search", "web_fetch"})

_PLAN_QUESTION_WAY_OUT = (
    "If the user asked a question, nothing has to change, so do not submit a "
    "plan: answer it now from what you already know and say what you could "
    "not check. A web search needs plan mode to end first. You may call "
    "ask_user_question to offer leaving plan mode, but a yes there does not "
    "change the mode: only exit_plan_mode (the user approves it) or the "
    "user's own /mode ends it. Do not promise a search before the mode has "
    "changed; a plan is only for work that changes something.")


def _plan_redirect_text(round_results) -> str:
    """The steer after a round plan mode refused calls in.

    When every refused call was a lookup (web_search, web_fetch), the
    model was answering a question: it is told to answer or ask, not to
    submit a plan. Otherwise it is told to present its plan, and still
    that a pure question is answered rather than planned."""
    refused = [r for r in round_results or ()
               if "plan mode (read-only)" in str(r)]
    lookups_only = bool(refused) and all(
        any(f"'{t}' is not on the plan-mode" in str(r)
            for t in _PLAN_LOOKUP_TOOLS)
        for r in refused)
    if lookups_only:
        return ("[system] You are in PLAN MODE (read-only); web lookups are "
                "refused here and retrying them only wastes turns — do NOT "
                "call them again. " + _PLAN_QUESTION_WAY_OUT)
    return ("[system] You are in PLAN MODE. Tools that create tasks "
            "or change files/run non-read-only commands are REJECTED "
            "here, and retrying them only wastes turns — do NOT call "
            "them again. To proceed with work that changes something, "
            "present your plan: call `exit_plan_mode` with the full plan "
            "(as prose, including the steps you were trying to create as "
            "tasks) as its argument. That submits the plan for the user's "
            "approval, which is the ONLY way execution begins. If the user "
            "only asked a question, answer it instead, or call "
            "ask_user_question; a plan is only for work that changes "
            "something.")


def _plan_mode_refusal(bare: str) -> str:
    """Why plan mode refused this call, said as what was actually checked.

    The gate matches a tool NAME against ``_PLAN_READONLY_TOOLS``; it
    never looks at the arguments. The refusal used to answer "because it
    can change something", which is a claim about the CALL -- and for
    ``bash`` with ``ls -la`` it is simply false. A refusal that asserts
    more than the check established teaches the model a wrong model of
    the gate, and it did: a recorded session read the message, concluded
    the directory was out of reach, and spent the turn on documentation
    search while ``list_files`` sat unused on the allow list.

    So: name the list, and where the same intent has a read-only tool,
    name that tool. A refusal that only says no leaves the model to
    guess what yes looks like.
    """
    lead = (f"plan mode (read-only) — '{bare}' is not on the plan-mode "
            f"read-only tool list, so the call was refused before its "
            f"arguments were looked at." if bare != "bash" else
            "plan mode (read-only) — 'bash' runs only a read-only form "
            f"({READ_ONLY_FORMS}); this command is not one.")
    if bare in _PLAN_LOOKUP_TOOLS:
        # A lookup refused: there is nothing to plan. Demanding a plan
        # here left a research question without any answer (2026-12-04).
        return f"{lead} {_PLAN_QUESTION_WAY_OUT}"
    substitute = _PLAN_READONLY_SUBSTITUTES.get(bare, "")
    if substitute:
        lead += (f" To LOOK at something, use {substitute} — those run in "
                 f"plan mode and answer the same question.")
    return (f"{lead} When investigating is finished, call exit_plan_mode "
            f"with the plan; execution begins after the user approves it. "
            f"If you cannot say what you would do until the user decides "
            f"something, call ask_user_question instead of submitting a "
            f"plan with the question in it.")


def decide_in_plan_mode(executor, name: str, args, perms, **gate_kwargs):
    """``_run_permission_gate``'s plan-mode answer: the refusal, or, for a
    command of a read-only form, the gate's own decision of it as in
    default mode with nobody to ask (:func:`default_view`), the mode pinned
    to that view for the nested call. The cage admission
    (``caged_admission``) is not offered: as on the CLI hook, a command
    off the auto-allow list is refused rather than run caged unasked."""
    from . import api_client as _ac
    view = default_view(perms) if admits(name, args) else None
    if view is None:
        return _plan_mode_refusal(_ac._bare_tool_name(name))
    with _ac._pin_permission_mode(view):
        return executor._run_permission_gate(name, args, view, **gate_kwargs)
