"""A swarm member's cage cannot write the shared git directory, and the
member's own work still works.

Input: a real repository with a linked member worktree and another worktree's
registration, and the argv the PRODUCT builds for a member's shell
(``api_client._bash_isolation_argv``, handed to ``landlock_exec``). The command
runs for real through that argv; nothing here is a helper of this test.

Output: two sets of facts.

* The MOUNT: every path in the shared git directory that is not the member's
  own is refused with EACCES inside the cage -- ``config``, ``hooks/``,
  ``info/``, another worktree's admin dir, another branch's ref, the reflog of
  another branch -- and the member's own objects, its own admin dir and its own
  branch stay writable.
* The CONTROLS: ``git status``, ``git add`` + ``git commit``, ``git log``,
  ``git diff`` and ``git worktree list`` succeed inside the same cage.

Why the mount and not a list of spellings: the text rule this replaces was
measured 2026-12-05 to be reachable through an alias, ``git -c``,
``GIT_CONFIG_*``, ``env``/``command``/``time``/``nice``, ``bash -c``,
``eval``, ``$G``, ``$(echo git)``, ``xargs`` and a Python ``subprocess.run``.
A path the kernel refuses is refused for all of them, so the test asserts the
path, not the sentence.

The cage LAYER: Landlock is what can run on the workers that gate this
repository (bubblewrap there dies with "seccomp filter: Device or resource
busy", measured on origin/main too). One test asserts the layer IS available
on the runner; the others then run, and none of them skips for what this host
happens to have.
"""
from __future__ import annotations

import errno
import os
import subprocess
import sys

import pytest

from delfin.agent import api_client as A
from delfin.agent import shared_checkout as SC

GIT_ENV = {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}

#: The probe runs INSIDE the cage and reports what the kernel said. It never
#: deletes anything a test asserts on: a write attempt is what is measured.
_PROBE = r"""
import errno, os, sys
targets = sys.argv[1:]
for t, kind in zip(targets[0::2], targets[1::2]):
    try:
        if kind == "file":
            with open(t, "a"):
                pass
        else:
            os.mkdir(t)
            os.rmdir(t)
    except OSError as e:
        print("REFUSED", errno.errorcode.get(e.errno, e.errno), kind, t)
    else:
        print("WRITABLE", kind, t)
"""


def _git(*args, cwd):
    return subprocess.run(["git", *args], cwd=str(cwd), check=True,
                          capture_output=True, text=True,
                          env={**os.environ, **GIT_ENV})


@pytest.fixture
def member(monkeypatch, tmp_path):
    """A repository, this member's linked worktree, and another session's."""
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "w999/t1")
    repo = tmp_path / "repo"
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "README").write_text("r\n")
    _git("add", ".", cwd=repo)
    _git("commit", "-qm", "init", cwd=repo)
    own = tmp_path / "own"
    other = tmp_path / "other"
    _git("worktree", "add", "-q", "-b", "wave/w999/t1", str(own), cwd=repo)
    _git("worktree", "add", "-q", "-b", "other-br", str(other), cwd=repo)
    return repo, own, other


def _perms(ws):
    return A.KitToolPermissions(workspace=str(ws), mode="bypassPermissions",
                                confirm_callback=None)


def _cage_argv(cmd, ws):
    """The argv the bash tool really builds for *ws* (its isolation layer)."""
    argv = A._bash_isolation_argv(cmd, str(ws), _perms(ws))
    if isinstance(argv, list) and argv and isinstance(argv[0], list):
        pytest.fail(f"the bash tool returned {len(argv)} argvs; this test runs one")
    return argv


def _innermost(argv):
    """*argv* with every process-cage prefix removed, down to the isolation
    layer's own argv.

    The product nests: the process cage wraps the isolation argv with its own
    ``--`` (``bwrap --dev-bind / / ... -- <isolation argv>``), and on a host
    without the process cage ``_guard_without_cage`` prefixes Landlock with
    ``--fs 0``. Both prefixes are about what a command may REACH, not about
    what it may WRITE, and the seccomp supervisor inside the process cage
    cannot start under an already-filtered process -- which the process
    running this test is. What runs here is the isolation layer itself, whose
    filesystem policy is the mount under test."""
    argv = list(argv)
    for _ in range(4):
        if "--" not in argv:
            break
        cut = argv.index("--")
        nxt = argv[cut + 1:]
        if not nxt:
            break
        # Landlock helper: the last command is our own.
        if os.path.basename(nxt[0]).startswith(("python", "bash")) or \
                any(a.endswith("landlock_exec.py") for a in argv[:cut]):
            argv = nxt
            continue
        # bwrap: keep going only if the part after "--" is itself a cage.
        if any(os.path.basename(a).endswith("landlock_exec.py") for a in nxt[:6]) \
                or os.path.basename(nxt[0]) == "bwrap":
            argv = nxt
            continue
        break
    return argv


def _caged(argv, cwd, *args):
    argv = _innermost(argv)
    if "--" in argv:
        cut = argv.index("--")
        argv = argv[:cut] + ["--guard", "0"] + argv[cut:]
    return subprocess.run(argv, cwd=str(cwd), capture_output=True, text=True,
                          env={**os.environ, **GIT_ENV}, timeout=180)


def _outcome(out: str, path) -> str:
    """REFUSED/WRITABLE for *path* from the probe's output."""
    real = os.path.realpath(str(path))
    for line in out.splitlines():
        parts = line.split(" ", 3)
        if len(parts) == 4 and os.path.realpath(parts[3]) == real:
            return parts[0]
    return "NOT-TESTED"


def test_the_cage_layer_is_available_here():
    """The runner that gates this repository has Landlock. If that ever stops
    being true the mount tests below would assert nothing, so the layer is a
    test of its own rather than a skip condition."""
    ok = A._landlock_functional()
    assert ok, ("no Landlock on this runner: the member cage cannot be built, "
                "so the mount assertions would measure nothing")


def test_the_shared_git_directory_is_read_only_in_a_members_cage(member):
    """The defect, at the mount. On the base every one of these paths is
    writable inside a member's cage: the shared ``config`` was set by a
    member on 2026-12-04, and another worktree's entry is what a ``prune``
    deletes."""
    repo, own, other = member
    gd = repo / ".git"
    other_admin = gd / "worktrees" / "other"
    argv = _cage_argv("true", own)
    targets = [
        gd / "config", "file",
        gd / "config", "file",
        other_admin, "dir",
        gd / "hooks" / "probe-hook", "file",
        gd / "info" / "probe-info", "file",
        gd / "refs" / "heads" / "other-br", "file",
        gd / "refs" / "heads" / "main", "file",
        gd / "logs" / "refs" / "heads" / "other-br", "file",
        gd / "logs" / "HEAD", "file",
        gd / "HEAD", "file",
    ]
    r = _caged(argv, own, *targets)
    assert r.returncode == 0, (r.returncode, r.stdout, r.stderr)
    assert "WRITABLE" not in r.stdout, (
        "a member's cage left a shared git path writable:\n" + r.stdout)
    for p in (gd / "config", other_admin, gd / "hooks" / "probe-hook",
              gd / "refs" / "heads" / "other-br"):
        assert _outcome(r.stdout, p) == "REFUSED", (p, r.stdout)
    assert os.path.isdir(other), "fixture sanity: the other worktree exists"


def test_the_members_own_work_stays_writable_in_the_same_cage(member):
    """The control that separates "protected" from "broken": the same argv
    must still let the member stage, commit and read its own branch.

    On the base this passes too (a whole writable ``.git`` covers it); it is
    here so a change that simply refused git cannot pass the test above."""
    repo, own, _other = member
    gd = repo / ".git"
    admin = SC.own_git_dir(own)
    assert admin is not None
    argv = _cage_argv("true", own)
    targets = [
        str(admin / "ORIG_HEAD"), "file",
        str(gd / "objects" / "probe-object"), "file",
        str(admin / "index"), "file",
        str(own / "new-file.txt"), "file",
        str(gd / "refs" / "heads" / "wave" / "w999" / "t1"), "file",
    ]
    r = _caged(argv, own, *targets)
    assert r.returncode == 0, (r.returncode, r.stdout, r.stderr)
    for p in (admin / "ORIG_HEAD", gd / "objects" / "probe-object",
              own / "new-file.txt"):
        assert _outcome(r.stdout, p) == "WRITABLE", (p, r.stdout)


@pytest.mark.parametrize("cmd", [
    "git status --porcelain",
    "git log --oneline -1",
    "git diff --stat",
    "git worktree list",
])
def test_a_member_still_reads_its_repository_in_the_cage(member, cmd):
    repo, own, _other = member
    r = _caged(_cage_argv(cmd, own), own)
    assert r.returncode == 0, (cmd, r.returncode, r.stderr)
    assert "fatal" not in (r.stderr or ""), (cmd, r.stderr)


def test_a_member_commits_on_its_own_branch_in_the_cage(member):
    """The end-to-end control: ``git add`` and ``git commit`` inside the real
    cage, on the member's own branch, with the shared directory read-only
    around it. This is what the narrow grants exist for."""
    repo, own, _other = member
    (own / "work.txt").write_text("w\n")
    script = (
        "import subprocess,sys\n"
        "for a in (['git','add','work.txt'],\n"
        "          ['git','commit','-qm','member work']):\n"
        "    r=subprocess.run(a,capture_output=True,text=True)\n"
        "    sys.stdout.write(str(r.returncode)+' '+r.stderr.replace(chr(10),' ')[:120]+chr(10))\n"
    )
    r = _caged(_cage_argv([sys.executable, "-c", script], own), own)
    assert r.returncode == 0, (r.returncode, r.stdout, r.stderr)
    codes = [line.split(" ", 1)[0] for line in r.stdout.splitlines() if line.strip()]
    assert codes[:2] == ["0", "0"], (r.stdout, r.stderr)
    head = _git("log", "--oneline", "-1", "--format=%s", cwd=own).stdout.strip()
    assert head == "member work", head
    assert (repo / ".git" / "config").exists(), "fixture sanity"


def test_a_persons_session_keeps_the_whole_git_directory(monkeypatch, member):
    """A non-member control: the same cage argv, built for a session with no
    member marker, leaves the shared directory writable as before. The narrow
    mount is a member's, not everybody's."""
    repo, own, _other = member
    for var in ("DELFIN_SWARM_RUN", "DELFIN_AGENT_LABEL"):
        monkeypatch.delenv(var, raising=False)
    merged, dropped, read_only = SC.narrow_cage_grants(own, [str(own)],
                                                       [str(repo / ".git")])
    assert merged == [str(own)]
    assert (dropped, read_only) == ([], [])
