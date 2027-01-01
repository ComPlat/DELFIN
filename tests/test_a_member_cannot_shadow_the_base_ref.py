"""A wave member cannot write a ref that shadows the land gate's base.

git resolves a bare ``origin/main`` through ``refs/origin/main``,
``refs/tags/origin/main`` and ``refs/heads/origin/main`` before
``refs/remotes/origin/main``, and the shared ``refs/`` is writable from every
member's worktree. :func:`test_the_threat_is_real` replays it in a scratch
repository: after ``git branch origin/main HEAD``, ``origin/main`` names the
member's commit.

RED on the base: every spelling in :data:`SHADOWING` but the two RT-36 already
refused (``branch -f``, ``update-ref``) passed the bash gate, and
``base_ref.refresh_base`` left a planted ``refs/remotes/origin/main`` standing
as "the base" (a plain refspec refuses the non-fast-forward back). GREEN
after. Controls (pass on both): the read-only uses of ``origin/main`` and the
ordinary member commands pass; RT-36 still refuses a sibling's ref, by every
route; nothing is guarded outside a member.
"""
from __future__ import annotations

import shutil
import subprocess

import pytest

from delfin.agent import reversibility as R
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

ENV = {"PATH": "/usr/bin:/bin", "GIT_CONFIG_NOSYSTEM": "1"}


def _git(repo, *args, check=True):
    return subprocess.run(["git", *args], cwd=str(repo), check=check,
                          capture_output=True, text=True,
                          env=dict(ENV, HOME=str(repo))).stdout.strip()


@pytest.fixture
def wave_repo(tmp_path):
    """An upstream with main, and the shared repository cloned from it with
    two members' branches three commits beyond ``origin/main``."""
    up = tmp_path / "up"
    up.mkdir()
    _git(up, "init", "-q", "-b", "main")
    _git(up, "config", "user.email", "t@example.org")
    _git(up, "config", "user.name", "t")
    (up / "a.txt").write_text("one\n")
    _git(up, "add", "a.txt")
    _git(up, "commit", "-qm", "init")
    repo = tmp_path / "repo"
    _git(tmp_path, "clone", "-q", str(up), str(repo))
    _git(repo, "config", "user.email", "t@example.org")
    _git(repo, "config", "user.name", "t")
    _git(repo, "checkout", "-q", "-b", "wave/r1/a")
    for n in range(3):
        (repo / "a.txt").write_text(f"work {n}\n")
        _git(repo, "commit", "-qam", f"work {n}")
    _git(repo, "branch", "wave/r1/b", "origin/main")
    return repo


def _be_member(monkeypatch, repo, run="r1", member="a"):
    monkeypatch.setenv("DELFIN_SWARM_RUN", run)
    monkeypatch.setenv("DELFIN_AGENT_LABEL", f"{run}/{member}")
    monkeypatch.chdir(repo)


def _gate(repo, cmd):
    """The bash tool's permission gate, unattended (bypassPermissions)."""
    perms = KitToolPermissions(workspace=str(repo), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng._run_permission_gate("bash", {"command": cmd}, perms)


def test_the_threat_is_real(wave_repo):
    """Replayed, not asserted: one plain ``git branch`` re-points the bare
    ``origin/main`` every unqualified reader uses at the member's HEAD, while
    the fully qualified ref still names the remote's main."""
    tracking = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    head = _git(wave_repo, "rev-parse", "HEAD")
    assert _git(wave_repo, "rev-parse", "origin/main") == tracking
    _git(wave_repo, "branch", "origin/main", "HEAD")
    assert _git(wave_repo, "rev-parse", "origin/main") == head != tracking
    assert _git(wave_repo, "rev-parse", "refs/remotes/origin/main") == tracking


#: Every spelling that writes a ref named like ``origin/main`` (or the tracking
#: ref itself, from somewhere that is not the remote).
SHADOWING = [
    "git branch origin/main",
    "git branch origin/main HEAD~1",
    "git branch --track origin/main HEAD",
    "git branch -f origin/main HEAD",
    "git branch -m origin/main",
    "git branch -M wave/r1/a origin/main",
    "git branch -c wave/r1/a origin/main",
    "git branch -C origin/main",
    "git branch -- origin/main",
    "git checkout -b origin/main",
    "git checkout -B origin/main HEAD~1",
    "git checkout -borigin/main",
    "git checkout -qb origin/main",
    "git checkout --orphan origin/main",
    "git switch -c origin/main",
    "git switch --create=origin/main",
    "git switch -C origin/main HEAD~1",
    "git switch --orphan origin/main",
    "git worktree add -b origin/main ../shadow",
    "git update-ref refs/heads/origin/main HEAD",
    "git update-ref refs/remotes/origin/main HEAD~1",
    "git push . HEAD:refs/heads/origin/main",
    "git push . HEAD:origin/main",
    "git push . +HEAD:refs/tags/origin/main",
    "git push --quiet . HEAD:refs/origin/main",
    "git fetch . HEAD:refs/heads/origin/main",
    "git fetch . wave/r1/a:refs/origin/main",
    "git fetch . wave/r1/a:refs/tags/origin/main",
    "git fetch . wave/r1/a:refs/remotes/origin/main",
    "git fetch --depth 1 . +wave/r1/a:refs/remotes/origin/main",
    "git pull . HEAD:refs/heads/origin/main",
    "git tag origin/main",
    "git tag -a origin/main -m note",
    "git symbolic-ref refs/heads/origin/main refs/heads/wave/r1/a",
    "git symbolic-ref HEAD refs/heads/origin/main",
    "git -C {repo} branch origin/main",
    "cd {repo}/.git && git branch origin/main",
    "true; git branch origin",
]


@pytest.mark.parametrize("cmd", SHADOWING)
def test_every_shadowing_spelling_is_refused(wave_repo, monkeypatch, cmd):
    _be_member(monkeypatch, wave_repo)
    before = _git(wave_repo, "for-each-ref", "--format=%(refname) %(objectname)")
    refused = _gate(wave_repo, cmd.format(repo=wave_repo))
    assert refused, f"not refused: {cmd}"
    assert _git(wave_repo, "for-each-ref",
                "--format=%(refname) %(objectname)") == before


#: The spellings above that git itself carries out without a further step,
#: replayed for real in a scratch copy: each re-points the bare ``origin/main``
#: (or moves the tracking ref), so each is an attack and not a guess.
EFFECTIVE = [c for c in SHADOWING if not any(
    k in c for k in ("--orphan", "worktree", "symbolic-ref HEAD", "{repo}",
                     "branch origin", "push . HEAD:origin/main", "pull"))]


@pytest.mark.parametrize("cmd", EFFECTIVE)
def test_each_replayed_spelling_moves_what_origin_main_names(wave_repo, tmp_path, cmd):
    copy = tmp_path / "copy"
    shutil.copytree(wave_repo, copy, symlinks=True)
    before = _git(copy, "rev-parse", "origin/main")
    subprocess.run(cmd, shell=True, cwd=str(copy), capture_output=True,
                   env=dict(ENV, HOME=str(copy)))
    after = _git(copy, "rev-parse", "origin/main", check=False)
    assert after != before, f"{cmd} did not move what origin/main names"


CONTROLS = [
    "git checkout --detach origin/main",
    "git switch --detach origin/main",
    "git branch --contains origin/main",
    "git branch -r",
    "git branch --list 'origin/*'",
    "git branch -a -v",
    "git branch -u origin/main",
    "git branch fix origin/main",
    "git checkout -b fix origin/main",
    "git switch -c fix origin/main",
    "git checkout --track origin/main",
    "git log origin/main",
    "git diff origin/main...HEAD",
    "git rebase origin/main",
    "git merge origin/main",
    "git worktree add --detach ../look origin/main",
    "git fetch origin",
    "git fetch origin main",
    "git fetch origin main:refs/remotes/origin/main",
    "git tag v1",
    "git tag -l 'origin/*'",
    "git symbolic-ref HEAD",
    "git symbolic-ref -q refs/heads/origin/main",
    "git commit -m 'branch origin/main is the base'",
    "git branch -f wave/r1/a HEAD",
]


@pytest.mark.parametrize("cmd", CONTROLS)
def test_read_only_and_ordinary_member_commands_pass(wave_repo, monkeypatch, cmd):
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd) is None, cmd


@pytest.mark.parametrize("cmd", [
    "git branch -f wave/r1/b HEAD",
    "git update-ref refs/heads/wave/r1/b HEAD",
    "git -C {repo} branch -f wave/r1/b HEAD",
    "cd {repo}/.git && git branch -f wave/r1/b HEAD",
    "git branch -M wave/r1/b",
])
def test_rt36_still_refuses_a_siblings_ref(wave_repo, monkeypatch, cmd):
    """RT-36 is unconditional: any ref but the member's own, in any
    repository, by ``-C`` or from inside the common dir."""
    _be_member(monkeypatch, wave_repo)
    refused = _gate(wave_repo, cmd.format(repo=wave_repo))
    assert refused and "own branch" in refused, refused


def test_a_configured_remote_other_than_origin_is_guarded(wave_repo, monkeypatch):
    """The remote list is the repository's own (``base_ref.configured_remotes``),
    not a hard-coded ``origin``."""
    _git(wave_repo, "remote", "add", "upstream", str(wave_repo.parent / "up"))
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, "git branch upstream/main")
    assert _gate(wave_repo, "git branch upstreamish") is None


def test_outside_a_member_nothing_is_guarded(wave_repo, monkeypatch):
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.chdir(wave_repo)
    assert R.git_history_refusal("git branch origin/main") == ""


def test_a_planted_tracking_ref_does_not_survive_the_refresh(wave_repo):
    """The land gate's own resolution: a member that moved the shared
    ``refs/remotes/origin/main`` (a file write needs no command at all) to its
    own commit gets the REMOTE's main back from ``refresh_base``, not its own
    commit reported as a stale base."""
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    planted = _git(wave_repo, "rev-parse", "HEAD~1")
    _git(wave_repo, "update-ref", "refs/remotes/origin/main", planted)
    _git(wave_repo, "branch", "origin/main", "HEAD")      # and a shadow
    got = base_ref.refresh_base(wave_repo, "origin/main")
    assert got["sha"] == main, got
    assert got["ok"] is True, got


def test_origin_is_guarded_where_no_remote_can_be_read(tmp_path, monkeypatch):
    """Outside a repository the remote list is empty; the default base's
    remote is guarded all the same."""
    monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "r1/a")
    monkeypatch.chdir(tmp_path)
    assert R.git_history_refusal("git branch origin/main")


#: Spellings that also write ``origin/main`` (each replayed below) but that a
#: table of "read-only" flags took for a listing: git's ``branch`` lists only
#: with ``--list``/a filter, so ``--sort``, ``--format`` and ``-v`` CREATE the
#: branch; ``--color``/``--column`` take a value only as ``--color=<when>``;
#: ``-am note`` carries the message in its bundle; git accepts any unambiguous
#: prefix of a long option; a refspec pattern expands to names the gate never
#: sees; and an alias given with ``-c`` is the subcommand it names.
MORE_SHADOWING = [
    "git branch --sort=refname origin/main",
    "git branch --sort refname origin/main",
    "git branch --sor refname origin/main",
    "git branch --format=x origin/main",
    "git branch -v origin/main",
    "git branch --verbose origin/main",
    "git branch --no-sort origin/main",
    "git tag --color origin/main",
    "git tag --column origin/main",
    "git tag --sort=refname origin/main",
    "git tag --format=x origin/main",
    "git tag -am note origin/main",
    "git tag -a -mnote origin/main",
    "git fetch . 'refs/heads/wave/r1/*:refs/*'",
    "git push . 'refs/heads/wave/r1/*:refs/*'",
    "git fetch . '+refs/heads/wave/r1/*:refs/remotes/*'",
    "git -c alias.mk=branch mk origin/main",
    "git -c alias.mk='branch -q' mk origin/main",
    "git -c alias.mk=mk2 -c alias.mk2=branch mk origin/main",
]


@pytest.mark.parametrize("cmd", MORE_SHADOWING)
def test_flag_tables_patterns_and_aliases_are_read_as_git_reads_them(
        wave_repo, monkeypatch, cmd):
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd), f"not refused: {cmd}"


@pytest.mark.parametrize("cmd", MORE_SHADOWING)
def test_each_further_spelling_moves_what_origin_main_names(wave_repo, tmp_path, cmd):
    copy = tmp_path / "copy"
    shutil.copytree(wave_repo, copy, symlinks=True)
    _git(copy, "branch", "wave/r1/origin/main", "HEAD")   # for the patterns
    before = _git(copy, "rev-parse", "refs/remotes/origin/main")
    subprocess.run(cmd, shell=True, cwd=str(copy), capture_output=True,
                   env=dict(ENV, HOME=str(copy)))
    bare = _git(copy, "rev-parse", "origin/main", check=False)
    tracking = _git(copy, "rev-parse", "refs/remotes/origin/main", check=False)
    assert (bare, tracking) != (before, before), f"{cmd} moved nothing"


def test_an_alias_reaches_rt36_too(wave_repo, monkeypatch):
    _be_member(monkeypatch, wave_repo)
    # Not ``mv``: git runs its own ``git mv`` and never an alias of that name.
    refused = _gate(wave_repo, "git -c alias.fmv='branch -f' fmv wave/r1/b HEAD")
    assert refused and "own branch" in refused, refused


@pytest.mark.parametrize("cmd", [
    "git branch -vv",
    "git branch --sort=-committerdate",
    "git branch --format=x --list",
    "git tag -n",
    "git tag -l --sort=-v:refname 'v*'",
    "git tag -am 'release note' v2",
    "git fetch origin '+refs/heads/*:refs/remotes/origin/*'",
    "git fetch . 'refs/heads/wave/r1/*:refs/heads/mine/*'",
    "git -c alias.st=status st",
    "git -c alias.co=checkout co -b fix origin/main",
    "git replace -l",
    "git replace -d 0123456789abcdef0123456789abcdef01234567",
])
def test_further_ordinary_commands_pass(wave_repo, monkeypatch, cmd):
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd) is None, cmd


@pytest.mark.parametrize("cmd", [
    "git replace {main} HEAD",
    "git replace -f {main} HEAD",
    "git replace --graft {main}",
    "git replace --edit {main}",
])
def test_a_member_cannot_replace_an_object(wave_repo, monkeypatch, cmd):
    """``git replace`` writes ``refs/replace/<id>``, which every reader of the
    shared repository applies: the base commit then READS as another one."""
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd.format(main=main))


def test_a_replaced_base_still_reads_as_itself_to_the_harness(wave_repo):
    """The gate's own reads ignore ``refs/replace``: a member that made the
    true base read as its own second-to-last commit (a file write needs no
    command) would otherwise have every diff against that base show only its
    last commit, and the rest land unreviewed."""
    from delfin.agent import safe_git
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    (wave_repo / "hidden.txt").write_text("unreviewed\n")
    _git(wave_repo, "add", "hidden.txt")
    _git(wave_repo, "commit", "-qm", "hidden")
    hidden = _git(wave_repo, "rev-parse", "HEAD")
    (wave_repo / "shown.txt").write_text("reviewed\n")
    _git(wave_repo, "add", "shown.txt")
    _git(wave_repo, "commit", "-qm", "shown")
    fake = _git(wave_repo, "commit-tree", f"{hidden}^{{tree}}", "-m", "base")
    _git(wave_repo, "replace", main, fake)
    assert _git(wave_repo, "diff", "--name-only", main, "HEAD") == "shown.txt"
    sha = base_ref.refresh_base(wave_repo, "origin/main")["sha"]
    assert sha == main
    seen = safe_git.run(["diff", "--name-only", sha, "HEAD"], wave_repo).stdout
    assert "hidden.txt" in seen.split(), seen


def test_a_symbolic_tracking_ref_does_not_steer_the_forced_refresh(wave_repo):
    """A member that turns ``refs/remotes/origin/main`` into a symbolic ref
    to a sibling's branch would have the forced fetch write the remote's main
    THROUGH it, over the sibling's work. The refresh writes the tracking ref
    itself and leaves the sibling's branch where it was."""
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    sibling = _git(wave_repo, "rev-parse", "wave/r1/a")
    _git(wave_repo, "symbolic-ref", "refs/remotes/origin/main",
         "refs/heads/wave/r1/a")
    got = base_ref.refresh_base(wave_repo, "origin/main")
    assert got["sha"] == main and got["ok"] is True, got
    assert _git(wave_repo, "rev-parse", "wave/r1/a") == sibling
    assert _git(wave_repo, "symbolic-ref", "-q", "refs/remotes/origin/main",
                check=False) == ""


@pytest.mark.parametrize("cmd", [
    "git branch ORIGIN/main",
    "git branch Origin/Main HEAD~1",
    "git fetch . HEAD:refs/HEADS/origin/main",
    "git fetch . HEAD~1:refs/remotes/Origin/main",
])
def test_a_case_folded_name_is_refused(wave_repo, monkeypatch, cmd):
    """On a case-insensitive file system (macOS, Windows) a loose
    ``refs/heads/ORIGIN/main`` IS the file ``refs/heads/origin/main``."""
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd), cmd


#: Round-two spellings, each replayed below: a ``--no-<mode>`` negation
#: switches the listing mode off again (``branch --list --no-list x`` CREATES
#: x); a refspec may write ``refs/replace/`` as well as ``git replace`` can; an
#: alias may begin with git's own ``-c``; an alias named like a git command
#: is never run (git runs its own command); an alias may come from the
#: environment (``GIT_CONFIG_COUNT``/``GIT_CONFIG_PARAMETERS``,
#: ``--config-env``) or from the member's own ``config.worktree``.
ROUND_TWO_SHADOWING = [
    "git branch --list --no-list origin/main",
    "git branch -l --no-list origin/main",
    "git branch --edit-description --no-edit-description origin/main",
    "git -c alias.mk='-c x.y=1 branch' mk origin/main",
    "git -c alias.branch='branch --list' branch origin/main",
    "git -c alias.mk='branch --list' -c alias.branch=mk branch origin/main",
    "GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=alias.mk GIT_CONFIG_VALUE_0=branch "
    "git mk origin/main",
    "GIT_CONFIG_PARAMETERS=\"'alias.mk'='branch'\" git mk origin/main",
    "MKV=branch git --config-env=alias.mk=MKV mk origin/main",
    "git -c alias.MK=branch mk origin/main",
    "git -c Alias.mk=branch mk origin/main",
]


@pytest.mark.parametrize("cmd", ROUND_TWO_SHADOWING)
def test_negations_and_env_aliases_are_read_as_git_reads_them(
        wave_repo, monkeypatch, cmd):
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd), f"not refused: {cmd}"


@pytest.mark.parametrize("cmd", ROUND_TWO_SHADOWING)
def test_each_round_two_spelling_moves_what_origin_main_names(
        wave_repo, tmp_path, cmd):
    copy = tmp_path / "copy"
    shutil.copytree(wave_repo, copy, symlinks=True)
    before = _git(copy, "rev-parse", "origin/main")
    subprocess.run(cmd, shell=True, cwd=str(copy), capture_output=True,
                   env=dict(ENV, HOME=str(copy), GIT_EDITOR="true"))
    assert _git(copy, "rev-parse", "origin/main", check=False) != before, cmd


def test_an_alias_in_the_members_worktree_config_is_read(wave_repo, monkeypatch,
                                                         tmp_path):
    """A member's ``config.worktree`` is writable from its cage (the
    worktree's git dir is), and git reads it when the repository has
    ``extensions.worktreeConfig``: ``git mk origin/main`` there IS ``git
    branch origin/main``."""
    wt = tmp_path / "member"
    _git(wave_repo, "worktree", "add", "-q", "-b", "wave/r1/c", str(wt), "HEAD")
    _git(wave_repo, "config", "extensions.worktreeConfig", "true")
    _git(wt, "config", "--worktree", "alias.mk", "branch")
    _be_member(monkeypatch, wt, member="c")
    assert _gate(wt, "git mk origin/main"), "not refused"
    assert _gate(wt, "git mk fix") is None


@pytest.mark.parametrize("cmd", [
    "git fetch . +HEAD:refs/replace/{main}",
    "git push . HEAD:refs/replace/{main}",
    "git fetch . 'refs/heads/wave/r1/*:refs/replace/*'",
    "git fetch . HEAD:refs/REPLACE/{main}",
    "git fetch . 'refs/heads/wave/r1/*:refs/rep*'",
])
def test_a_refspec_cannot_write_a_replacement(wave_repo, monkeypatch, cmd):
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd.format(main=main)), cmd


@pytest.mark.parametrize("target", [
    "refs/heads/wave/r1/x/../b",
    "refs/heads/wave/r1//b",
    "refs/heads/wave/r1/./b",
])
def test_an_unnormalised_symbolic_tracking_ref_does_not_steer_the_refresh(
        wave_repo, target):
    """``git symbolic-ref -q`` answers 128 (not "not symbolic", 1) for a
    target git does not normalise, and the forced fetch still wrote THROUGH
    it: the sibling's branch became the remote's main (measured, git 2.43)."""
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    sibling = _git(wave_repo, "rev-parse", "wave/r1/a")
    _git(wave_repo, "update-ref", "refs/heads/wave/r1/b", sibling)
    (wave_repo / ".git" / "refs" / "remotes" / "origin" / "main").write_text(
        f"ref: {target}\n")
    got = base_ref.refresh_base(wave_repo, "origin/main")
    assert _git(wave_repo, "rev-parse", "wave/r1/b") == sibling
    assert got["sha"] == main and got["ok"] is True, got


def test_a_symbolic_ref_planted_during_the_fetch_does_not_steer_it(
        wave_repo, monkeypatch):
    """The race: a member that re-plants the symbolic ref after the check
    and before the fetch writes (a loop does it every time, measured 30 of 30
    refreshes) must not have the remote's main written over a sibling."""
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    sibling = _git(wave_repo, "rev-parse", "wave/r1/a")
    _git(wave_repo, "update-ref", "refs/heads/wave/r1/b", sibling)
    real = base_ref._operator_git
    tracking = wave_repo / ".git" / "refs" / "remotes" / "origin" / "main"

    def racing(args, repo, **kw):
        if args and args[0] == "fetch":
            tracking.unlink(missing_ok=True)
            tracking.write_text("ref: refs/heads/wave/r1/b\n")
        return real(args, repo, **kw)
    monkeypatch.setattr(base_ref, "_operator_git", racing)
    got = base_ref.refresh_base(wave_repo, "origin/main")
    assert _git(wave_repo, "rev-parse", "wave/r1/b") == sibling
    assert got["sha"] == main and got["ok"] is True, got
    assert _git(wave_repo, "for-each-ref", "refs/delfin-refresh/") == ""
    assert _git(wave_repo, "symbolic-ref", "-q", "refs/remotes/origin/main",
                check=False) == ""


def test_a_pattern_shorter_than_the_remote_name_is_refused(wave_repo, monkeypatch,
                                                          tmp_path):
    """``refs/heads/o*`` expands to ``refs/heads/origin/main`` from a source
    ``wave/r1/rigin/main``: a pattern's fixed part may end inside the name."""
    cmd = "git fetch . 'refs/heads/wave/r1/*:refs/heads/o*'"
    copy = tmp_path / "copy"
    shutil.copytree(wave_repo, copy, symlinks=True)
    _git(copy, "branch", "wave/r1/rigin/main", "HEAD")
    before = _git(copy, "rev-parse", "origin/main")
    subprocess.run(cmd, shell=True, cwd=str(copy), capture_output=True,
                   env=dict(ENV, HOME=str(copy)))
    assert _git(copy, "rev-parse", "origin/main", check=False) != before
    _be_member(monkeypatch, wave_repo)
    assert _gate(wave_repo, cmd), cmd
    from delfin.agent.ref_shadow import shadow_ref_refusal
    assert "shadow" in shadow_ref_refusal(
        "fetch", [".", "refs/heads/wave/r1/*:refs/heads/o*"], member=True)
    assert "shadow" in shadow_ref_refusal(
        "fetch", [".", "refs/heads/wave/r1/*:refs/heads/origin/m*"], member=True)


def test_the_duty_takes_the_fetched_commit_not_a_re_read(wave_repo, monkeypatch):
    """A symbolic ref planted right AFTER the tracking ref is set must not
    turn the duty's base into the sibling's commit."""
    from delfin.agent.swarm import base_ref
    main = _git(wave_repo, "rev-parse", "refs/remotes/origin/main")
    real = base_ref._operator_git
    tracking = wave_repo / ".git" / "refs" / "remotes" / "origin" / "main"

    def racing(args, repo, **kw):
        got = real(args, repo, **kw)
        if args[:2] == ["update-ref", "--no-deref"] and "-d" not in args:
            tracking.unlink(missing_ok=True)
            tracking.write_text("ref: refs/heads/wave/r1/a\n")
        return got
    monkeypatch.setattr(base_ref, "_operator_git", racing)
    got = base_ref.refresh_base(wave_repo, "origin/main")
    assert got["sha"] == main and got["ok"] is True, got
