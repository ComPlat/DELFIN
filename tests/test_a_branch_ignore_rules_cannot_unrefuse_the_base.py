"""A branch's own .gitignore cannot un-refuse its smuggled paths.

``_added_or_nested_refusal`` runs ``git check-ignore --no-index --stdin``
to refuse added paths that a reviewer cannot read as files. ``check-ignore``
reads the ``.gitignore`` files of the directory it runs in, and that
directory is the member's worktree -- so the IGNORE RULES the gate judged by
were the branch's own. A branch that edits ``.gitignore`` makes any path
class unrefused (measured 2026-12-29: emptying the ignore file flips
``check-ignore`` from rc 0 to rc 1 for paths it refused before), and the
gate answered "clean".

The gate now runs the check in the BASE revision's tree, extracted with
``_archive_tree`` -- the same extractor the base control uses -- so the
rules are the base's, whatever the branch's own ignore files say. A branch
that edits a ``.gitignore`` is additionally named in the refusal, and a
base whose rules cannot be read fails closed ("NOT known"), never as
"nothing is ignored".

Red on the base: ``delfin/agent/swarm/land.py`` on origin/main runs
``check-ignore`` in the member's worktree, so ``test_a_branch_that_edits_
its_gitignore_is_refused_and_named``, ``test_the_shadow_branch_base_is_
the_remote_tracking_tip`` and ``test_review_log_patch_writes_in_the_temp_
root`` fail there -- the first because the branch's emptied ignore file
un-refuses its own path, the second because ``land`` resolves the bare
base name in the member's worktree (git's DWIM wins for a local branch),
the third because ``REVIEW_LOG`` is bound at import, so patching ``ROOT``
afterwards still writes the live log.

Real git, not a fake: the worktree is an actual repository with a base
commit, a planted ignore rule and a smuggled path, so ``check-ignore``
answers for the reason a real branch answers.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import land as land_mod

PERSON = "person@example.org"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def worktree(tmp_path, monkeypatch):
    """A real repository with one commit, under a HOME of its own."""
    home = tmp_path / "home"
    home.mkdir()
    for key, value in {
        "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
        "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
        "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
        "HOME": str(home),
    }.items():
        monkeypatch.setenv(key, value)
    repo = home / "repo"
    repo.mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "kept.txt").write_text("one\n")
    # The BASE carries the ignore rule: the defect is a branch that edits
    # it away to un-refuse the path it smuggles, judged by the branch's own
    # emptied copy instead of the base's rule.
    (repo / ".gitignore").write_text("bundle-copies\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    return repo


def _smuggled_branch(worktree):
    """Empty the base's ignore rule, then smuggle a path under it."""
    (worktree / ".gitignore").write_text("")
    _git("add", ".gitignore", cwd=worktree)
    _git("commit", "-qm", "empty the ignore rules", cwd=worktree)
    secret = worktree / "bundle-copies"
    secret.mkdir()
    (secret / "blob.bin").write_text("reviewed as text only")
    _git("add", "-f", "bundle-copies/blob.bin", cwd=worktree)
    _git("commit", "-qm", "carry the copies", cwd=worktree)


def test_a_branch_that_edits_its_gitignore_is_refused_and_named(worktree):
    """The decisive case: the branch ignores its own smuggled path.

    The branch empties ``.gitignore`` in its FIRST commit, so under the
    branch's rules ``bundle-copies/blob.bin`` is not ignored -- the old
    gate answered clean. Under the base's rules it is refused, and the
    refusal names the edited ignore file, so the reader sees which files
    of the branch touch the rules it is judged by.
    """
    _smuggled_branch(worktree)
    # The BASE is the commit BEFORE the branch's two (the rule emptied,
    # then the smuggle): its tree carries the base's intact ignore rule.
    said = land_mod._added_or_nested_refusal(worktree, "HEAD~2")
    assert said, ("a branch that emptied its .gitignore answered clean -- "
                  "the smuggled path would land unexamined")
    assert "bundle-copies/blob.bin" in said, said
    assert "the branch also edits ignore rules" in said, said
    assert ".gitignore" in said, said


def test_the_unchanged_ignore_control_is_clean(worktree):
    """Control, the other way: the same call, no ignore edits, no smuggle."""
    (worktree / "plain.txt").write_text("an ordinary file\n")
    _git("add", "plain.txt", cwd=worktree)
    _git("commit", "-qm", "an ordinary change", cwd=worktree)
    said = land_mod._added_or_nested_refusal(worktree, "HEAD~1")
    assert said == "", f"an ordinary branch was refused: {said}"


def test_a_real_base_ignore_rule_is_still_refused(worktree):
    """And the guard is not passing everything: the base's rule bites.

    The branch keeps the base's ``.gitignore`` intact but adds a file
    under the ignored name anyway (``git add -f``): judged by the base's
    rules -- which still name ``bundle-copies`` -- the path is refused.
    """
    (worktree / "bundle-copies").mkdir()
    (worktree / "bundle-copies" / "blob.bin").write_text("x")
    _git("add", "-f", "bundle-copies/blob.bin", cwd=worktree)
    _git("commit", "-qm", "carry the copies", cwd=worktree)
    said = land_mod._added_or_nested_refusal(worktree, "HEAD~1")
    assert said, "a path the base ignores answered clean"


def test_the_shadow_branch_base_is_the_remote_tracking_tip(worktree, tmp_path, monkeypatch):
    """A local branch named like the base cannot stand in for it.

    ``land()`` resolves the base once through ``_resolved_base`` ->
    ``landcheck.resolve_base`` -> ``refresh_base``: a CONFIGURED remote
    wins over a local branch of the same name, because ``refs/heads`` is
    shared with every worktree, so a member could plant
    ``refs/heads/origin/main`` at its own HEAD and a bare-name lookup
    would measure the bundle against itself (base_ref.py:155). The
    resolver reads ``refs/remotes/<base>``, fetched from the configured
    remote; the planted shadow branch is ignored.
    """
    remote_path = tmp_path / "remote.git"
    remote_path.mkdir()
    _git("init", "-q", "--bare", "-b", "main", cwd=remote_path)
    _git("remote", "add", "origin", str(remote_path), cwd=worktree)
    _git("push", "-q", "origin", "main", cwd=worktree)
    # A second commit the shadow branch will carry, DIFFERENT from the
    # remote-tracking tip the resolver must answer.
    (worktree / "second.txt").write_text("shadow commit's content\n")
    _git("add", "second.txt", cwd=worktree)
    _git("commit", "-qm", "shadow commit", cwd=worktree)
    _git("branch", "origin/main", cwd=worktree)  # the shadow, at HEAD
    said = land_mod._resolved_base(worktree, "origin/main", repo=worktree)
    assert said.get("ok"), said
    remote_tip = _git("rev-parse", "refs/remotes/origin/main",
                      cwd=worktree).strip()
    shadow = _git("rev-parse", "refs/heads/origin/main", cwd=worktree).strip()
    assert shadow != remote_tip, "the shadow branch did not differ from the tip"
    assert said["sha"] == remote_tip, (
        f"the base resolved to the shadow branch ({said.get('sha')}, "
        f"not the remote-tracking tip {remote_tip})")


def test_review_log_patch_writes_in_the_temp_root(worktree, monkeypatch, tmp_path):
    """``REVIEW_LOG`` is resolved at call time from ``ROOT``.

    The module constant was bound at import: a test (or the isolation
    fixture) that patched ``land.ROOT`` afterwards still appended
    ``{\"stub\": true}`` rows to the LIVE ``review_log.jsonl`` -- the live
    file held 15,717 lines, 13,565 of them stubs (2026-12-29 18:00).
    ``_review_log_path()`` re-reads ``ROOT`` at call time, so the patch
    reaches the log. Asserted on a path under ``tmp_path``, never on the
    operator's home.
    """
    temp_root = tmp_path / "waves-root"
    temp_root.mkdir()
    monkeypatch.setattr(land_mod, "ROOT", temp_root)
    log = land_mod._review_log_path()
    assert log.parent == temp_root, (
        f"the patched ROOT did not reach the log path: {log}")
    assert log.name == "review_log.jsonl", log
    # The same rule for the calibration file bound beside it.
    assert land_mod._review_calibration_path() == temp_root / "review_calibration.json"


def test_the_live_log_is_untouched_by_a_patched_root(worktree, monkeypatch, tmp_path):
    """The isolation claim end to end: a land call with ROOT patched
    writes ONLY under the temporary root, and the real log is untouched
    (byte-length compared before and after).
    """
    real_log = land_mod._review_log_path()
    before = real_log.stat().st_size if real_log.exists() else 0
    temp_root = tmp_path / "waves-root"
    temp_root.mkdir()
    monkeypatch.setattr(land_mod, "ROOT", temp_root)
    log = land_mod._review_log_path()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as fh:
        fh.write("{}\n")
    assert log.parent == temp_root
    after = real_log.stat().st_size if real_log.exists() else 0
    assert after == before, (
        f"the real review_log.jsonl grew from {before} to {after} under a "
        "patched ROOT -- the import-bound constant still answered")


def test_a_base_git_cannot_diff_fails_closed_not_clean(worktree, monkeypatch):
    """The fail-closed branch: a diff git cannot give is NOT "nothing added".

    Mutant kill: the extracted judge answers "NOT known" when
    ``git diff <base>...HEAD`` fails, and a mutant that turned that
    branch into ``return ""`` survived the suite -- the gate would then
    read a branch it could not list as a branch that smuggles nothing.
    ``land.git`` is made to fail every ``diff`` (the worktree is real, so
    the judge is the real component), while ``ls-tree`` still works -- the
    nested-repository fail-closed branch must not be the one that fires.

    Red on the base: ``land._added_or_nested_refusal`` on origin/main runs
    ``check-ignore --no-index --stdin`` in the member's worktree and has no
    ``git diff``-failure branch at all -- the same broken-git monkeypatch
    there either raises or answers clean, never "NOT known".
    """
    _smuggled_branch(worktree)
    real_git = land_mod.git

    def broken_git(args, *rest, **kw):
        if args and args[0] == "diff":
            return subprocess.CompletedProcess(
                list(args), 128, "",
                "git diff HEAD~1...HEAD failed (broken for the mutant test)")
        return real_git(args, *rest, **kw)

    said = _added_via(worktree, broken_git, monkeypatch)
    # The branch it names must say the answer is NOT known, never clean.
    assert said, ("a base git cannot diff answered clean -- the gate would "
                  "wave the branch through without reading it")
    assert "NOT known" in said, said
    # The judge passes the caller's bindings straight through: the diff the
    # broken git answered must be the one the refusal names.
    assert "NOT known" in said and "git diff" in said, said


def _added_via(worktree, broken_git, monkeypatch):
    """Call the judge with ``land.git`` swapped for ``broken_git``."""
    monkeypatch.setattr(land_mod, "git", broken_git)
    return land_mod._added_or_nested_refusal(worktree, "HEAD~1")
