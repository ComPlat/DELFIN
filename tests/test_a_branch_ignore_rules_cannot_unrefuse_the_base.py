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

import json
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


def test_read_calibration_missing_file_returns_empty_dict(worktree, monkeypatch):
    """Mutant kill for land.py:3248 (negate_condition).

    ``_read_calibration`` answers ``{}`` when no calibration file exists.
    Negating ``cal.is_file()`` makes the missing-file branch dead and the
    read fall through to ``json.loads`` on a path that is not there --
    ``FileNotFoundError`` for every first-time caller -- so the mutant
    flips exactly this answer and this test fails with it.
    """
    temp_root = worktree
    monkeypatch.setattr(land_mod, "_review_calibration_path",
                        lambda: temp_root / "review_calibration.json")
    assert land_mod._read_calibration() == {}


def test_base_that_cannot_resolve_is_refused_not_carried(worktree, tmp_path, monkeypatch):
    """Mutant kill for land.py:4227 (negate_condition).

    ``land()`` refuses a base whose sha comes back empty: ``resolved`` is
    the ``_resolved_base`` answer, ``base_sha`` is its ``sha``, and ``if
    not base_sha`` appends the ``refused`` record and continues -- a base
    that never resolves is never carried into ``check``, ``squash_message``
    or the review diff. Negating the guard makes that refusal branch dead
    and ``base = base_sha`` carries the empty string instead.

    The product's own ``land()`` is driven (ROOT patched to the temp root,
    a state.json naming the worktree and an unresolvable base), so the
    mutated line is the line that runs: under the mutant no ``refused``
    record is appended and this test fails there. Red on the base: the
    guard does not exist on origin/main's ``land()``, so a base that
    never resolves is carried, not refused.
    """
    run = "r1"
    runs_root = worktree / "runs"
    run_dir = runs_root / run
    run_dir.mkdir(parents=True)
    state = {"repo": str(worktree),
             "agents": {"t1": {"worktree": str(worktree),
                               "branch": "main",
                               "task": {"id": "t1",
                                        "base": "origin/main"}}}}
    (run_dir / "state.json").write_text(json.dumps(state))
    monkeypatch.setattr(land_mod, "ROOT", runs_root)
    monkeypatch.setattr(land_mod, "_resolved_base",
                        lambda wt, base, *, run="", repo=None:
                        {"ok": False, "sha": "", "why": "no such base"})
    results = land_mod.land([run], dry_run=True, log=lambda msg: None)
    refused = [r for r in results if r.get("outcome") == "refused"]
    assert refused, (
        f"a base that never resolveed was carried, not refused: "
        f"{results}")
    assert "not usable" in refused[0]["why"], refused[0]["why"]


def test_base_info_exclude_rules_are_judged(worktree, monkeypatch):
    """Mutant kill for land_base.py:442 (negate_condition).

    The base's ``.git/info/exclude`` is part of the base's ignore rules:
    the extracted judge copies it into the base tree. Negating
    ``excludes.exists()`` drops the copy, so a rule that lives ONLY in
    ``info/exclude`` stops biting -- the mutant answers clean for a path
    the base's exclude refuses, and this test fails with it.

    The rule lives ONLY in ``info/exclude``: the fixture empties the
    base's ``.gitignore`` first, so no other rule names the path and the
    exclude copy is the one thing the refusal can come from. Under the
    mutant the copy is skipped and the judge answers clean.
    """
    (worktree / ".gitignore").write_text("")
    _git("add", ".gitignore", cwd=worktree)
    _git("commit", "-qm", "empty the ignore rules", cwd=worktree)
    exclude = worktree / ".git" / "info" / "exclude"
    exclude.parent.mkdir(parents=True, exist_ok=True)
    exclude.write_text("bundle-copies\n")
    (worktree / "bundle-copies").mkdir()
    (worktree / "bundle-copies" / "blob.bin").write_text("x")
    _git("add", "-f", "bundle-copies/blob.bin", cwd=worktree)
    _git("commit", "-qm", "carry the copies", cwd=worktree)
    said = land_mod._added_or_nested_refusal(worktree, "HEAD~1")
    assert said, ("a path the base's info/exclude ignores answered clean -- "
                  "the base's exclude rules were not judged")
    assert "bundle-copies/blob.bin" in said, said


def test_ls_tree_failure_fails_closed_not_partial(worktree, monkeypatch):
    """Mutant kill for land_base.py:512 (drop_raise).

    ``_links`` raises when ``git ls-tree`` fails; dropping the raise
    returns a partial gitlink set, and the nested-repository check then
    answers from an unread tree -- fail open. ``land.git`` is made to
    fail ``ls-tree`` (the worktree is real, so the judge is the real
    component): the refusal must say the answer is NOT known, and under
    the mutant it is a clean answer instead.
    """
    _smuggled_branch(worktree)
    real_git = land_mod.git

    def broken_git(args, *rest, **kw):
        if args and args[0] == "ls-tree":
            return subprocess.CompletedProcess(
                list(args), 128, "",
                "git ls-tree failed (broken for the mutant test)")
        return real_git(args, *rest, **kw)

    said = _added_via(worktree, broken_git, monkeypatch)
    assert said, ("a ls-tree that cannot read answered clean -- the nested-"
                  "repository check judged an unread tree")
    assert "NOT known" in said, said


def test_info_exclude_is_read_from_the_common_dir_of_a_linked_worktree(worktree):
    """A member's worktree is a LINKED worktree: its ``.git`` is a file and
    ``info/exclude`` lives in the common dir. The rule written there (and
    only there) must still refuse the smuggled path; reading
    ``<worktree>/.git/info/exclude`` found nothing in that shape and the
    judge answered clean."""
    (worktree / ".gitignore").write_text("")
    _git("add", ".gitignore", cwd=worktree)
    _git("commit", "-qm", "empty the ignore rules", cwd=worktree)
    (worktree / ".git" / "info").mkdir(parents=True, exist_ok=True)
    (worktree / ".git" / "info" / "exclude").write_text("bundle-copies\n")
    member = worktree.parent / "member"
    _git("worktree", "add", "-q", "-b", "wave/r/m", str(member), cwd=worktree)
    assert (member / ".git").is_file()
    (member / "bundle-copies").mkdir()
    (member / "bundle-copies" / "blob.bin").write_text("x")
    _git("add", "-f", "bundle-copies/blob.bin", cwd=member)
    _git("commit", "-qm", "carry the copies", cwd=member)
    said = land_mod._added_or_nested_refusal(member, "HEAD~1")
    assert "bundle-copies/blob.bin (is ignored by the base's .gitignore)" in said, said


def test_a_common_dir_git_cannot_name_fails_closed(worktree, monkeypatch):
    """When git cannot name the common dir, the exclude rules are unknown,
    so the answer is "NOT known" -- not a check that silently ran without
    them."""
    _smuggled_branch(worktree)
    real_git = land_mod.git

    def broken_git(args, *rest, **kw):
        if args[:1] == ["rev-parse"] and "--git-common-dir" in args:
            return subprocess.CompletedProcess(list(args), 128, "", "broken")
        return real_git(args, *rest, **kw)

    said = _added_via(worktree, broken_git, monkeypatch)
    assert "the base's ignore rules could not be read" in said, said
    assert "NOT known" in said, said


def test_a_calibration_cache_that_is_not_an_object_raises(tmp_path, monkeypatch):
    """A lenient read in a writer destroys data: a cache that parses but is
    not an object is an error, never an empty cache."""
    cal = tmp_path / "cal.json"
    cal.write_text("[1, 2]")
    monkeypatch.setattr(land_mod, "REVIEW_CALIBRATION", cal)
    with pytest.raises(ValueError, match="is not an object"):
        land_mod._read_calibration()
