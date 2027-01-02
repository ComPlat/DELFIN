"""Git as DELFIN's own code runs it on a repository it does not control.

DELFIN reads repository state -- branch, status, recent commits, a diff --
from outside the sandbox: for the launch banner, the system prompt, the
evidence fingerprint, project introspection, held-branch recovery and
worktrees. The repository is the session's workspace, which a command in
the sandbox can write. Git runs programs named in the repository's own
configuration and attributes (fsmonitor, clean/smudge/process filters,
hooks, pager, textconv, external diff, ssh command, credential helper,
...). Run plainly, such a read would execute whatever the repository names,
with the user's rights and outside every sandbox layer.

``run`` is the one way DELFIN's code runs git on such a repository:

- fixed ``-c`` overrides after git's own name and before the subcommand,
  so no caller argument can weaken them: no fsmonitor, no hooks, no pager,
  no editor, no askpass, no external diff, no signature program;
- every program-naming key defined in the repository's own config (scope
  ``local`` or ``worktree``, includes followed) is overridden with an
  empty value; a filter is also marked not required, so a blanked filter
  passes the content through instead of failing the command. The user's
  global and the system configuration are trusted and left alone;
- a key whose name cannot be overridden on the command line (a
  subsection containing ``=``) refuses the call instead of running it;
- ``diff``/``log``/``show`` get ``--no-textconv --no-ext-diff``,
  ``blame``/``grep`` ``--no-textconv``; ``status``/``diff`` ignore submodules (a submodule is
  another repository with its own configuration);
- ``--no-optional-locks``: a read never takes the session's index lock;
- the environment carries no inherited ``GIT_*`` variable that points git
  elsewhere or names a program, no terminal prompt and no optional locks,
  and no substitution: an object reads as itself, whatever
  ``refs/replace`` or a graft file says;
  stdin is ``/dev/null`` unless the caller hands git its input.

Never raises: a failure is a ``CompletedProcess`` with a non-zero return
code and the reason in ``stderr``, the shape every caller already handles.
Codes DELFIN sets itself are outside git's own range of answers: 124 the
command did not finish in time (``TIMED_OUT``), 126 it could not be started
(``NOT_STARTED``), 127 git is not installed (``MISSING``), 128 the
repository's configuration could not be neutralised (``Refused``, or its
listing did not finish). git itself answers 1 for "no match" and "not an
ancestor", so a timeout reported as 1 would read as an answer.

``check_output`` has the contract of ``subprocess.check_output`` (raises
``CalledProcessError``; ``FileNotFoundError`` when git is missing) for the
callers written against it. ``merge_stderr`` folds stderr into stdout in
the order git wrote them, as ``stderr=subprocess.STDOUT`` does.

Rejected: reimplementing ``status`` from the index stat data (measured
equivalent to ``status`` with the overrides above, at the cost of a second
implementation to keep in step); dropping the system configuration
(``GIT_CONFIG_NOSYSTEM``), which on shared clusters carries
``safe.directory`` and would stop git from reading shared repositories.
"""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from typing import Optional, Sequence

#: Keys whose value git runs as a program (or, for include paths, reads as
#: more configuration), matched on the lower-cased key: git compares
#: section and variable names case-insensitively. Subsection names
#: (``<driver>``, ``<url>``, ``<format>``) are case-sensitive in git; the
#: match lower-cases them too, which only widens it. The bash gate
#: (api_client) uses the same expression for ``git config`` writes.
PROGRAM_KEY_RE = re.compile(
    r"(?:core\.(?:hookspath|fsmonitor|sshcommand|pager|editor|askpass|"
    r"gitproxy|alternaterefscommand)"
    r"|sequence\.editor|gpg\.(?:.+\.)?program|credential\.(?:.+\.)?helper"
    r"|diff\.external|diff\..+\.(?:textconv|command)"
    r"|filter\..+\.(?:clean|smudge|process)|merge\..+\.driver"
    r"|(?:difftool|mergetool)\..+\.cmd|interactive\.difffilter"
    r"|remote\..+\.(?:uploadpack|receivepack)|submodule\..+\.update"
    r"|pager\..+|alias\..+|include\.path|includeif\..+\.path)")

#: Overrides that hold whatever the repository or the caller says.
FIXED_OVERRIDES: tuple[str, ...] = (
    "core.fsmonitor=false",
    "core.hooksPath=/dev/null",
    "core.pager=cat",
    "core.editor=:",
    "sequence.editor=:",
    "core.askPass=",
    "core.alternateRefsCommand=",
    "diff.external=",
    "log.showSignature=false",
    "protocol.ext.allow=never",
    "submodule.recurse=false",
    "status.submoduleSummary=false",
    "diff.ignoreSubmodules=all",
    "gc.auto=0",
    "maintenance.auto=false",
)

#: Repository scopes whose program keys are neutralised.
_UNTRUSTED_SCOPES = frozenset({"local", "worktree"})

#: Per subcommand, the flags that keep it from running a textconv or an
#: external diff program (git grep has no --no-ext-diff).
_NO_PROGRAM_FLAGS = {
    "diff": ("--no-textconv", "--no-ext-diff"),
    "log": ("--no-textconv", "--no-ext-diff"),
    "show": ("--no-textconv", "--no-ext-diff"),
    "blame": ("--no-textconv",),
    "grep": ("--no-textconv",),
}

#: Configuration ``-c`` pairs passed before a subcommand.
#:
#: ``git grep`` runs one thread per core unless told otherwise, and when a
#: thread cannot be created it exits 128 with "fatal: grep: failed to create
#: thread: Resource temporarily unavailable" -- no match and no "no match".
#: Measured 2026-11-20 on a 384-core workstation at load 192, inside an agent
#: session whose thread budget was already partly spent: `git grep -q -E
#: '(def|class) present\b'` in a two-file repository exited 128, and the same
#: command with grep.threads=1 exited 0. Every git grep behind this module
#: failed there, which knowledge_curation reads as "cannot tell" and so
#: silently reported no broken function references.
#:
#: Four: enough to keep a search parallel over a large tree, few enough that
#: the pool is not a function of what the host reports. This bounds this
#: module's reads of the repository, not the user's own git commands.
_SUBCOMMAND_CONFIG = {
    "grep": ("grep.threads=4",),
}
_SUBMODULE_AWARE = frozenset({"status", "diff"})

_DEFAULT_TIMEOUT_S = 30.0

TIMED_OUT = 124
NOT_STARTED = 126
MISSING = 127
REFUSED = 128

#: Inherited variables that are kept: where the user's own configuration
#: lives and who commits. None of them points git at another repository,
#: index or work tree, and none names a program git runs on the
#: repository's behalf.
_KEPT_ENV = frozenset({
    "GIT_CONFIG_GLOBAL", "GIT_CONFIG_NOSYSTEM",
    "GIT_AUTHOR_NAME", "GIT_AUTHOR_EMAIL", "GIT_AUTHOR_DATE",
    "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL", "GIT_COMMITTER_DATE",
})


#: What ``swarm.wave._launch`` names for a swarm member (``swarm.member_objects``):
#: its private object store, the shared one, and its worktree.
MEMBER_OBJECTS_ENV = "DELFIN_MEMBER_OBJECTS"
MEMBER_SHARED_ENV = "DELFIN_MEMBER_SHARED_OBJECTS"
MEMBER_WORKTREE_ENV = "DELFIN_MEMBER_WORKTREE"
#: The mount point of the read-only shared store inside a member's store.
MEMBER_SHARED_MOUNT = ".shared"


def member_object_env(cwd) -> dict:
    """Inside a swarm member's process, for git on the member's own worktree:
    ``GIT_OBJECT_DIRECTORY`` (its private store) and the shared store as
    ``GIT_ALTERNATE_OBJECT_DIRECTORIES``, so DELFIN's own git calls there see
    the member's commits and write where the member's cage writes. {} for any
    other directory and outside a member (the harness never reads a
    member's store this way: ``member_objects.import_run`` rehashes)."""
    priv = os.environ.get(MEMBER_OBJECTS_ENV) or ""
    shared = os.environ.get(MEMBER_SHARED_ENV) or ""
    wt = os.environ.get(MEMBER_WORKTREE_ENV) or ""
    if not (priv and shared and wt):
        return {}
    # Imported here: only a member's process names a store, and the prior-art
    # step imports this module with ``delfin`` as a bare namespace package.
    from delfin.agent.bypass_scope import _swarm_member   # the one reader of the run flag
    if not _swarm_member():
        return {}
    try:
        from delfin.common.paths import is_within
        if not is_within(str(cwd), wt):
            return {}
        # The store's own alternates name only the in-cage mount point; one
        # the member rewrote would have this uncaged process read elsewhere.
        with open(os.path.join(priv, "info", "alternates"), encoding="utf-8") as fh:
            if fh.read(64) != f"{MEMBER_SHARED_MOUNT}\n":
                return {}
    except (OSError, ValueError):
        return {}
    return {"GIT_OBJECT_DIRECTORY": priv, "GIT_ALTERNATE_OBJECT_DIRECTORIES": shared}


#: Set on every command, after the caller's own variables: git reads every
#: object as itself. ``refs/replace/<id>`` makes git read one object as
#: another; the refs are the repository's, writable by whatever runs in it,
#: so a replaced base commit would read as a commit of the writer's choice to
#: every diff, merge and scan DELFIN makes against it. A repository's
#: ``core.useReplaceRefs`` can only turn them off, never back on.
#: ``GIT_GRAFT_FILE`` names a path that cannot exist, because git 2.43 still
#: reads the deprecated ``info/grafts`` under ``GIT_NO_REPLACE_OBJECTS``:
#: measured, a one-line graft file cut main's history to one commit.
_NO_OBJECT_SUBSTITUTION = {
    "GIT_NO_REPLACE_OBJECTS": "1",
    "GIT_GRAFT_FILE": os.path.join(os.devnull, "no-grafts"),
}


class Refused(Exception):
    """The repository names a program in a way an override cannot reach."""


def _env(extra: Optional[dict] = None) -> dict:
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("GIT_") or k in _KEPT_ENV}
    env.update({
        "GIT_TERMINAL_PROMPT": "0",
        "GIT_OPTIONAL_LOCKS": "0",
        "GIT_PAGER": "cat",
        "GIT_EDITOR": ":",
        "GIT_ASKPASS": "",
        "SSH_ASKPASS": "",
    })
    if extra:
        env.update(extra)
    env.update(_NO_OBJECT_SUBSTITUTION)
    return env


def _base(cwd: str) -> list[str]:
    argv = ["git", "-C", str(cwd), "--no-pager", "--no-optional-locks"]
    for kv in FIXED_OVERRIDES:
        argv += ["-c", kv]
    return argv


def repository_program_overrides(cwd: str, *, timeout: float = 10.0,
                                 env: Optional[dict] = None) -> list[str]:
    """``key=`` overrides for every program-naming key the repository at
    *cwd* defines in its own (local or worktree) configuration, includes
    followed. Raises ``Refused`` for a key the command line cannot name,
    and when the listing does not finish: the overrides are then unknown.
    *env* is the caller's extra environment, so the listing reads the
    configuration the command itself will read."""
    try:
        proc = subprocess.run(
            _base(cwd) + ["config", "--null", "--list", "--show-scope",
                          "--includes"],
            capture_output=True, timeout=timeout, env=_env(env), check=False,
            stdin=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        raise Refused("the repository's configuration could not be read "
                      f"within {timeout:g} s; git was not run") from None
    except OSError:
        return []
    if proc.returncode != 0:
        return []
    out: list[str] = []
    seen: set[str] = set()
    # --null --show-scope: "<scope>\0<key>\n<value>\0" per entry.
    parts = proc.stdout.split(b"\0")
    for i in range(0, len(parts) - 1, 2):
        scope = parts[i].decode("utf-8", "replace").strip()
        entry = parts[i + 1].decode("utf-8", "replace")
        key = entry.split("\n", 1)[0].strip()
        if scope not in _UNTRUSTED_SCOPES or not key:
            continue
        if not PROGRAM_KEY_RE.fullmatch(key.lower()):
            continue
        if key.lower().startswith(("include.", "includeif.")):
            # Not overridable: git refuses an include key on the command
            # line ("relative config includes must come from files"), and
            # actions/checkout writes an includeIf into every CI checkout.
            # Nothing is lost: --includes lists the included entries under
            # the including scope, so a program key in an included file is
            # overridden like any other.
            continue
        if "=" in key:
            raise Refused(f"the repository's configuration names a program "
                          f"under a key DELFIN cannot override: {key[:80]!r}")
        if key in seen:
            continue
        seen.add(key)
        out.append(f"{key}=")
        low = key.lower()
        if low.startswith("filter.") and low.rsplit(".", 1)[-1] in (
                "clean", "smudge", "process"):
            name = key[len("filter."):].rsplit(".", 1)[0]
            req = f"filter.{name}.required=false"
            if req not in seen:
                seen.add(req)
                out.append(req)
    return out


def argv_for(args: Sequence[str], cwd: str, *, timeout: float = 10.0,
             env: Optional[dict] = None) -> list[str]:
    """The full command line ``run`` executes. Raises ``Refused``."""
    args = [str(a) for a in args]
    argv = _base(cwd)
    for kv in repository_program_overrides(cwd, timeout=timeout, env=env):
        argv += ["-c", kv]
    if not args:
        return argv
    sub, rest = args[0], args[1:]
    for kv in _SUBCOMMAND_CONFIG.get(sub, ()):
        argv += ["-c", kv]
    argv.append(sub)
    argv += list(_NO_PROGRAM_FLAGS.get(sub, ()))
    if sub in _SUBMODULE_AWARE:
        argv.append("--ignore-submodules=all")
    return argv + rest


def run(args: Sequence[str], cwd, *, timeout: float = _DEFAULT_TIMEOUT_S,
        text: bool = True, input=None, env: Optional[dict] = None,
        merge_stderr: bool = False) -> subprocess.CompletedProcess:
    """Run ``git <args>`` in *cwd* as described in the module docstring.
    *env* adds to (or overrides in) the cleaned environment, e.g.
    ``GIT_INDEX_FILE`` for a private index."""
    def failed(argv, code, msg):
        return subprocess.CompletedProcess(argv, code, "" if text else b"",
                                           msg if text else msg.encode())
    try:
        argv = argv_for(args, str(cwd), timeout=min(timeout, 10.0), env=env)
    except Refused as exc:
        return failed(list(args), REFUSED, str(exc))
    streams = ({"stdout": subprocess.PIPE, "stderr": subprocess.STDOUT}
               if merge_stderr else {"capture_output": True})
    if input is None:
        streams["stdin"] = subprocess.DEVNULL
    # Inside a swarm member's process, on its own worktree: the member's
    # private object store first, the shared one as alternate (member_objects).
    env = {**member_object_env(cwd), **(env or {})} or None
    try:
        return subprocess.run(argv, text=text, input=input, timeout=timeout,
                              env=_env(env), check=False, **streams)
    except FileNotFoundError as exc:
        return failed(argv, MISSING, f"git is not installed: {exc}")
    except subprocess.TimeoutExpired:
        return failed(argv, TIMED_OUT,
                      f"git {' '.join(map(str, args[:1]))} did not finish "
                      f"within {timeout:g} s")
    except OSError as exc:
        return failed(argv, NOT_STARTED, str(exc))


def check_output(args: Sequence[str], cwd, *,
                 timeout: float = _DEFAULT_TIMEOUT_S, text: bool = True):
    """stdout of ``run``; raises like ``subprocess.check_output``:
    ``FileNotFoundError`` when git is missing, ``CalledProcessError`` for
    any other non-zero code (a timeout included)."""
    r = run(args, cwd, timeout=timeout, text=text)
    if r.returncode == MISSING:
        raise FileNotFoundError(r.stderr)
    if r.returncode != 0:
        raise subprocess.CalledProcessError(r.returncode, r.args, r.stdout,
                                            r.stderr)
    return r.stdout


def out(cwd, *args: str, timeout: float = _DEFAULT_TIMEOUT_S) -> str:
    """stdout of a successful run, "" otherwise."""
    r = run(args, cwd, timeout=timeout)
    return r.stdout if r.returncode == 0 else ""


def branch_name_ok(name: str, cwd=None) -> bool:
    """Whether git will accept *name* as a branch name -- asked of git.

    THE ONE PLACE for this question. Two copies of the answer had drifted
    apart before it existed: a hand-written character class in the agent's
    worktree code and another in the branch dropdown's module, and both
    accepted names ``git worktree add`` then refused -- ``a.lock``,
    ``a/b.lock``, ``a/.hidden``, ``a^b``, ``a~1`` are all legal to their
    class and illegal to git.

    ``git check-ref-format --branch <name>`` is the question, and it needs
    no repository: measured here, it answers the same in an empty temporary
    directory as inside a checkout for ordinary names. It reads revision
    shorthand, and that is the one place its answer depends on where the
    process stands -- measured on 2026-12-10, ``--branch @{-1}/7126ffc2``
    exits 128 in a plain directory and 0 in a checkout that has switched
    branches. A prefix is a name somebody asked for, not a revision
    expression, so shorthand is refused here outright and the answer no
    longer moves with ``os.getcwd()``.

    Two rules this carries beyond the character class it replaced, both
    measured against ``git branch --no-track -- <name> <base>`` and
    ``git worktree add -b``:

    * a name beginning with ``-`` is read as an OPTION by both, and refused;
    * a name that is exactly ``HEAD`` is refused. A ``HEAD`` component
      inside a longer name (``x/HEAD``, ``HEAD/x``) is accepted by
      ``check-ref-format --branch`` and by ``git branch`` alike (git 2.x,
      measured 2026-12-20), so it is not refused here.

    Both are answered by ``check-ref-format --branch`` itself, which is why
    the caller does not repeat them.

    Fails CLOSED: a git that is missing, that cannot start, that times out
    or that answers anything but 0 is a name this function does not vouch
    for, because the caller is about to create a ref with it. Callers pass
    a directory only to choose which git configuration the check runs
    under; it may be ``None`` for a name judged before any repository is
    known.

    "Fails CLOSED" covers the working directory too, and it has to be
    handled HERE: with no *cwd* the directory is ``os.getcwd()``, and a
    process whose cwd has been removed raises ``FileNotFoundError`` from
    that call. ``run`` cannot catch it -- the argv is built from the
    directory before git starts -- so the exception reached the tool
    dispatch and ``enter_worktree`` answered by raising instead of with
    an error object. Measured on the base of the commit that added this
    function: the same call succeeded, because nothing asked git there.
    No working directory means no answer to vouch for, which is the
    documented "not ok", not a crash.
    """
    try:
        workdir = str(cwd) if cwd is not None else os.getcwd()
    except OSError:
        return False
    if "@{" in name:  # revision shorthand: git's answer depends on cwd
        return False
    r = run(["check-ref-format", "--branch", name], workdir, timeout=10)
    return r.returncode == 0


def is_repository(path) -> bool:
    """Whether git itself calls ``path`` a repository. Authoritative, and
    costs a subprocess: it also answers yes inside a subdirectory of a
    checkout, and no for a ``.git`` that git cannot use."""
    try:
        return Path(path).exists() and run(
            ["rev-parse", "--git-dir"], path, timeout=5).returncode == 0
    except Exception:  # fail-closed: False is 'not a repository', which bench_ab refuses on
        return False


def is_checkout(path) -> bool:
    """Whether ``path`` is the top of a git checkout, read from its layout.

    Input: a directory. Output: True when ``path/.git`` is something git
    can work with -- a directory holding ``HEAD``, or the ``gitdir:`` file
    a linked worktree and a submodule get. No subprocess, so it can be
    called for every parent of a path; ``is_repository`` is the
    authoritative answer and costs one.

    Eight call sites asked ``(path / ".git").exists()``. That is a
    neighbouring question: an empty directory named ``.git`` answers yes,
    and git answers "not a git repository" for the same path. Measured on
    a workstation where something had left an empty ``/tmp/.git`` behind:
    every path under ``/tmp`` was classified as a repository checkout, and
    a refusal about the calculation archive named the wrong rule. Fails
    closed -- an unreadable ``.git`` is not a checkout.
    """
    try:
        dot = Path(path) / ".git"
        if dot.is_dir():
            return (dot / "HEAD").exists()
        if dot.is_file():
            return dot.read_text(errors="replace").strip().startswith("gitdir:")
    except Exception:  # fail-closed: an unreadable .git is not a checkout: the module's documented choice
        pass
    return False
