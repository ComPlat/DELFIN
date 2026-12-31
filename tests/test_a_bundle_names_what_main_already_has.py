"""Rule L: a bundle that adds what main already has says so, or it does not land.

The commonest rework reason for swarm pull requests was a second, weaker copy
of an existing mechanism (#1090 re-built ``dashboard/branch_cleanup.py``'s
delete without its undo log). The land duty now compares every definition a
bundle adds with main's (:mod:`delfin.agent.swarm.prior_art`) and holds a close
match that ``scratch/PR.md`` does not name under ``## Prior art``.

Each test drives the duty itself (``landcheck.run``) on a planted repository
with real pytest, as the other self-check tests do. On the base the duty has no
such measurement, so every "holds" assertion below is red there.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck, member_files


def _prior_art():
    """The module this bundle ADDS, imported when a test runs, not when the
    file is collected.

    The duty runs a bundle's added tests against the BASE's product code
    (item 3: a test that passes there measured nothing). ``prior_art`` does
    not exist on the base, so a module-level import makes this whole file
    uncollectable there -- pytest exits 4 and writes no report, which the
    duty records as NOT MEASURED rather than as this file's tests being red.
    Importing inside the test keeps the file collectable on the base: the
    concise tests below then fail on their own terms, one per case.
    """
    from delfin.agent.swarm import prior_art

    return prior_art


from test_the_harness_runs_the_landers_self_check import Repo, _real_pytest  # noqa: E402

#: A deleter on main: the literals are the git verbs and messages two
#: implementations of one mechanism share.
_MAIN_DELETE = '''
def delete(repo, rows):
    """Remove the worktrees and branches in ``rows``."""
    for row in rows:
        if row["kind"] == "worktree":
            r = git(["worktree", "remove", row["path"]], repo)
            if r.returncode:
                raise RuntimeError("git worktree remove failed")
        else:
            git(["branch", "-D", row["name"]], repo)
    git(["worktree", "prune", "--expire=now"], repo)
'''

#: The bundle's copy: same verbs, its own reporting around them.
_BUNDLE_APPLY = '''
def apply_plan(repo, plan):
    """Carry out a saved plan and say what was removed."""
    removed = []
    for row in plan:
        if row["kind"] == "worktree":
            r = git(["worktree", "remove", row["path"]], repo)
            if r.returncode:
                raise RuntimeError("git worktree remove failed")
            removed.append(row["path"])
        else:
            git(["branch", "-D", row["name"]], repo)
            removed.append(row["name"])
    git(["worktree", "prune", "--expire=now"], repo)
    print("removed:", ", ".join(removed), "of the plan file", "sprawl-plan.json")
    return removed
'''


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _duty(repo):
    return landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                         cage=(True, ""))


def _bundle_with_a_copy(repo):
    repo.advance_main("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE)
    repo.change("delfin/sprawl.py", "def git(*a):\n    pass\n" + _BUNDLE_APPLY)
    repo.change("tests/test_sprawl.py",
                "import delfin.sprawl as s\n\n\ndef test_it_imports():\n"
                "    assert s.apply_plan\n")
    repo.commit()


def test_a_copy_of_a_main_mechanism_holds_the_landing(repo):
    """Red on the base: there the duty has no prior-art measurement and the
    findings never name ``delete``."""
    _bundle_with_a_copy(repo)
    result = _duty(repo)
    hits = [f for f in result["findings"] if f.startswith("possible duplicate")]
    assert hits, result["findings"]
    assert any("sprawl.py::apply_plan" in f and "delete" in f for f in hits), hits
    assert not result["ok"]


def test_naming_it_under_prior_art_answers_it(repo):
    """The control: the same bundle with a PR.md that names ``delete`` and says
    why is not held for it."""
    _bundle_with_a_copy(repo)
    member_files.write_text(repo.wt, "scratch/PR.md",
                            "# sprawl\n\n## Prior art\n"
                            "- cleanup.delete: reused for removal; apply_plan only "
                            "adds the per-repository plan file.\n", make_dirs=True)
    result = _duty(repo)
    assert result["prior_art"], "the candidate must still be recorded"
    assert not [f for f in result["findings"] if f.startswith("possible duplicate")], \
        result["findings"]


_FOUND = [{"new": "delfin/sprawl.py::apply_plan", "existing": "delfin/cleanup.py:3 delete",
           "existing_name": "delete", "why": "body uses ..."}]


@pytest.mark.parametrize("text", [
    "## Prior art\n- nothing similar exists\n",
    "delete is mentioned, but in no section\n",
    # the section ends at the next heading: a later mention answers nothing
    "## Prior art\nNone found.\n\n## Tests\nthe undeleted branch stays; delete it\n",
    # a word that merely contains the name is not the name
    "## Prior art\n- nothing; branches are not deleted here\n",
    # a heading inside a code fence is not a heading
    "```\n## Prior art\n- delete\n```\n",
], ids=["no-name", "no-section", "later-section", "substring", "fenced"])
def test_a_section_that_does_not_name_it_does_not_answer_it(text):
    assert _prior_art().unexplained(_FOUND, text) == _FOUND


@pytest.mark.parametrize("text", [
    "## Prior art\n- delete: reused for removal\n",
    "# PR\n\n### Prior art\n- `delete` (cleanup.py): reused\n\n### Tests\nok\n",
], ids=["plain", "nested-level"])
def test_naming_it_in_the_section_answers_it(text):
    assert _prior_art().unexplained(_FOUND, text) == []


def test_a_rename_in_place_is_not_a_copy(repo):
    """Renaming ``delete`` to ``remove_rows`` in one module leaves no copy
    behind: the deleted definition is not prior art (review of #1094)."""
    repo.change("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE)
    repo.commit()
    base = land_git_head(repo)
    repo.change("delfin/cleanup.py", "def git(*a):\n    pass\n"
                + _MAIN_DELETE.replace("def delete", "def remove_rows"))
    repo.commit()
    assert landcheck.prior_art(repo.wt, base) == []


def test_a_path_git_would_quote_is_still_searched(repo):
    """``git diff --name-only`` without ``-z`` quotes a non-ASCII path, and a
    copy in ``delfin/spräwl.py`` was never compared (review of #1094)."""
    repo.change("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE)
    repo.commit()
    base = land_git_head(repo)
    repo.change("delfin/spräwl.py", "def git(*a):\n    pass\n" + _BUNDLE_APPLY)
    repo.commit()
    found = landcheck.prior_art(repo.wt, base)
    assert any("spräwl.py::apply_plan" in c["new"] for c in found), found


def land_git_head(repo) -> str:
    from delfin.agent.swarm import land as land_mod
    return land_mod.git(["rev-parse", "HEAD"], repo.wt).stdout.strip()


def test_a_moved_definition_is_not_its_own_prior_art(repo):
    """The scrub split moved ``_redact_tool_result`` out of ``api_client``: a
    name that leaves one module and arrives in another is a move."""
    body = _MAIN_DELETE.replace("def delete", "def remove_rows")
    repo.advance_main("delfin/old_home.py", "def git(*a):\n    pass\n" + body)
    repo.change("delfin/old_home.py", "def git(*a):\n    pass\n")
    repo.change("delfin/new_home.py", "def git(*a):\n    pass\n" + body)
    repo.commit()
    # The measurement itself (the duty would stop earlier on the add/add
    # conflict this planted history makes in old_home.py).
    found = landcheck.prior_art(repo.wt, repo.base)
    assert not [c for c in found if "remove_rows" in c["new"]], found
    # The control: the same body arriving WITHOUT leaving is a candidate.
    repo.change("delfin/old_home.py", "def git(*a):\n    pass\n" + body)
    repo.commit()
    found = landcheck.prior_art(repo.wt, repo.base)
    assert [c for c in found if "remove_rows" in c["new"]], found


def test_only_rare_literals_count():
    """Two bodies that both decode ``utf-8`` are not one mechanism: a literal
    most definitions use is not evidence (27-60 candidates per merged bundle
    before this, measured on main 2026-12-07)."""
    def d(name, lits, path):
        return {"path": path, "line": 1, "name": name, "qualname": name,
                "parts": _prior_art().name_parts(name), "literals": frozenset(lits),
                "lines": 10}
    common = ["utf-8", "replace", "strict"]
    existing = {f"delfin/m{i}.py::f{i}": d(f"f{i}", common, f"delfin/m{i}.py")
                for i in range(_prior_art().RARE_LITERALS + 1)}
    added = {"delfin/n.py::g": d("g", common, "delfin/n.py")}
    assert _prior_art().candidates(added, existing) == []
    existing["delfin/x.py::h"] = d("h", ["--expire=now", "-D", "prune"], "delfin/x.py")
    added["delfin/n.py::k"] = d("k", ["--expire=now", "-D", "prune", "x1", "x2"], "delfin/n.py")
    got = _prior_art().candidates(added, existing)
    assert [c["existing_name"] for c in got] == ["h"], got


def test_a_search_that_cannot_run_is_a_finding(repo, monkeypatch):
    """Fail closed: a prior-art search that raised is NOT 'nothing resembles it'."""
    _bundle_with_a_copy(repo)

    def broken(*a, **k):
        raise RuntimeError("ls-tree failed")
    monkeypatch.setattr(landcheck, "prior_art", broken)
    result = _duty(repo)
    assert any("prior-art search could not run" in f for f in result["findings"]), \
        result["findings"]
    assert not result["ok"]


def test_the_land_gate_gives_the_ci_verdict():
    """One rule for both entry points (``prior_art.verdicts``). In CI
    (``strict_names=False``) a private homonym (#1651's ``_doctor_repair``
    against ``doctor_repair_plan``), a same-module sibling and an allowlisted
    row do not block; a public cross-module match blocks until the
    ``## Prior art`` section names it. At the land gate the first two block
    too."""
    def c(new, existing, name):
        return {"new": new, "existing": existing, "existing_name": name, "why": "x"}
    found = [c("delfin/a.py::_doctor_repair", "delfin/r.py:3 doctor_repair_plan",
               "doctor_repair_plan"),
             c("delfin/a.py::copy_rows", "delfin/a.py:9 move_rows", "move_rows"),
             c("delfin/a.py::Cache", "delfin/b.py:1 Cache", "Cache"),
             c("delfin/a.py::apply_plan", "delfin/cleanup.py:3 delete", "delete"),
             c("delfin/a.py::push_rows", "delfin/c.py:5 send_rows", "send_rows")]
    text, rows = "## Prior art\n- send_rows: different wire\n", {"Cache": "two caches on purpose"}
    got = _prior_art().verdicts(found, text, rows, strict_names=False)
    assert [k for k, _ in got] == ["private", "same-module", "allowed",
                                   "unexplained", "explained"]
    assert [x for _, x in got] == found
    # The land gate (the default, strict): nobody reviews the bundle's names
    # there, so a name the bundle chose is no answer -- only ``## Prior art``
    # or a reviewed row is.
    got = _prior_art().verdicts(found, text, rows)
    assert [k for k, _ in got] == ["unexplained", "unexplained", "allowed",
                                   "unexplained", "explained"]


def test_a_private_copy_holds_the_landing(repo):
    """The copy renamed to an underscore helper is INFO in CI, where a person
    reviews the pull request; at the land gate the bundle chose that name
    itself, so it is held until ``## Prior art`` names ``delete``."""
    repo.advance_main("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE)
    repo.change("delfin/sprawl.py", "def git(*a):\n    pass\n"
                + _BUNDLE_APPLY.replace("def apply_plan", "def _apply_plan"))
    repo.change("tests/test_sprawl.py",
                "import delfin.sprawl as s\n\n\ndef test_it_imports():\n"
                "    assert s._apply_plan\n")
    repo.commit()
    result = _duty(repo)
    assert [c for c in result["prior_art"] if "_apply_plan" in c["new"]], result["prior_art"]
    assert any(f.startswith("possible duplicate") and "_apply_plan" in f
               for f in result["findings"]), result["findings"]
    assert not result["ok"]
    member_files.write_text(repo.wt, "scratch/PR.md",
                            "## Prior art\n- cleanup.delete: kept; the plan file is new.\n",
                            make_dirs=True)
    assert not [f for f in _duty(repo)["findings"] if f.startswith("possible duplicate")]


def test_a_copy_in_the_same_module_holds_the_landing(repo):
    """A twin added next to the original is a note in CI; at the land gate the
    bundle chose where to put it, so it is held like any other copy."""
    import subprocess
    repo.advance_main("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE)
    subprocess.run(["git", "merge", "-q", "--no-edit", "main"], cwd=repo.wt, check=True,
                   capture_output=True)
    repo.change("delfin/cleanup.py", "def git(*a):\n    pass\n" + _MAIN_DELETE
                + "\n" + _BUNDLE_APPLY)
    repo.change("tests/test_sprawl.py",
                "import delfin.cleanup as s\n\n\ndef test_it_imports():\n"
                "    assert s.apply_plan\n")
    repo.commit()
    result = _duty(repo)
    assert any(f.startswith("possible duplicate") and "cleanup.py::apply_plan" in f
               for f in result["findings"]), result["findings"]
    assert not result["ok"]


def test_every_candidate_of_a_change_is_kept():
    """Three same-module siblings (INFO) must not crowd out a fourth,
    cross-module match that blocks: the change search keeps every one."""
    pa = _prior_art()
    body = '''(rows):
    for r in rows:
        r["state"] = "parked-for-review"
        r["queue"] = "slow-lane-alpha"
        r["owner"] = "the-night-shift"
    return rows
'''
    base = {}
    for path, name in [("delfin/a.py", "park_rows_one"), ("delfin/a.py", "park_rows_two"),
                       ("delfin/a.py", "park_rows_three"), ("delfin/b.py", "park_rows_four")]:
        for q, d in pa.definitions(path, f"def {name}{body}").items():
            base[f"{path}::{q}"] = d
    head = {k: v for k, v in base.items() if k.startswith("delfin/a.py")}
    for q, d in pa.definitions("delfin/a.py", "def park_rows_new" + body).items():
        head[f"delfin/a.py::{q}"] = d
    found = pa.change_candidates(["delfin/a.py"], base, head)
    assert len(found) == 4, found
    assert any(c["existing_name"] == "park_rows_four" for c in found), found


_ALLOW = ".github/ci/prior-art-allow.txt"
_ROW = "delete\tthe plan file keeps its own undo log\n"


def test_an_allow_row_the_bundle_adds_itself_holds_the_landing(repo):
    """The checked party never supplies the answer: in CI a person reads a
    new allowlist row in the pull request's diff, at the land gate nobody
    does. The same copy with the bundle's own row for ``delete`` is held,
    and the finding says why."""
    _bundle_with_a_copy(repo)
    repo.change(_ALLOW, _ROW)
    repo.commit()
    result = _duty(repo)
    assert not result.get("prior_art_error"), result.get("prior_art_error")
    hits = [f for f in result["findings"] if f.startswith("possible duplicate")]
    assert any("apply_plan" in f and "allow row added by the bundle: needs the "
               "operator's review" in f for f in hits), result["findings"]
    assert not result["ok"]


def test_an_allow_row_main_already_has_answers_it(repo):
    """The control: the same row, reviewed onto main, allows the copy."""
    repo.advance_main(_ALLOW, _ROW)
    _bundle_with_a_copy(repo)
    repo.change(_ALLOW, _ROW)
    repo.commit()
    result = _duty(repo)
    assert result["prior_art"], "the candidate must still be recorded"
    assert not [f for f in result["findings"] if f.startswith("possible duplicate")], \
        result["findings"]
    assert not result.get("prior_art_error"), result.get("prior_art_error")


def test_a_changed_allow_row_is_the_bundle_s_own(repo):
    """A row whose reason the bundle rewrote is not the row main reviewed."""
    import subprocess
    repo.advance_main(_ALLOW, _ROW)
    # The bundle starts from the main that has the row, then rewrites it.
    subprocess.run(["git", "merge", "-q", "--no-edit", "main"], cwd=repo.wt, check=True,
                   capture_output=True)
    _bundle_with_a_copy(repo)
    repo.change(_ALLOW, "delete\tanything goes\n")
    repo.commit()
    hits = [f for f in _duty(repo)["findings"] if "allow row added by the bundle" in f]
    assert hits


def test_an_unreviewed_row_blocks_only_what_nothing_else_answers():
    """A row the checked party supplied answers nothing; a private homonym and
    a ``## Prior art`` answer still need no row."""
    def c(new, name):
        return {"new": new, "existing": f"delfin/r.py:3 {name}", "existing_name": name,
                "why": "x"}
    found = [c("delfin/a.py::copy_rows", "move_rows"), c("delfin/a.py::_copy", "send_rows"),
             c("delfin/a.py::push_rows", "named_rows")]
    rows = {"move_rows": "r", "send_rows": "r", "named_rows": "r"}
    got = _prior_art().verdicts(found, "## Prior art\n- named_rows: no\n", rows,
                                frozenset(rows), strict_names=False)
    assert [k for k, _ in got] == ["unreviewed-allow", "private", "explained"]
    got = _prior_art().verdicts(found, "## Prior art\n- named_rows: no\n", rows,
                                frozenset(rows))
    assert [k for k, _ in got] == ["unreviewed-allow", "unreviewed-allow", "explained"]
    assert _prior_art().BLOCKING == {"unexplained", "unreviewed-allow"}


def test_the_land_gate_reads_no_allow_file_through_a_link(repo, tmp_path):
    """The bundle's rows are read from its commit, never from the worktree
    file: a link there to a file of the operator's put that file's lines into
    the gate's finding (the reader quotes a malformed row), and a FIFO there
    would hang the duty."""
    import os
    _bundle_with_a_copy(repo)
    outside = tmp_path / "operator-only.json"
    outside.write_text('{"token": "sk-not-for-the-member"}\n')
    target = os.path.join(repo.wt, _ALLOW)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    os.symlink(outside, target)
    result = _duty(repo)
    # The commit has no allow file: no row, no error, the link never read.
    assert not result.get("prior_art_error"), result.get("prior_art_error")
    assert "sk-not-for-the-member" not in repr(result)
    assert any(f.startswith("possible duplicate") for f in result["findings"]), \
        result["findings"]


def test_main_s_rows_are_read_at_the_commit_or_refused(tmp_path):
    """``load_allowlist_at``: absent at the revision is empty; a malformed
    copy, an unknown revision and an allow path that is a directory are
    refusals, never an empty list (an empty list would read as "nothing
    reviewed", which here is strict, but a refusal must say it could not
    read)."""
    import subprocess
    from delfin.agent.ci_prior_art import CheckError, load_allowlist_at

    def git(*a):
        return subprocess.run(["git", "-C", str(tmp_path), *a], check=True,
                              capture_output=True, text=True).stdout.strip()

    git("init", "-q")
    (tmp_path / "x").write_text("x\n")
    git("add", "x")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "a")
    assert load_allowlist_at(tmp_path, "HEAD") == {}
    allow = tmp_path / _ALLOW
    allow.parent.mkdir(parents=True)
    allow.write_text(_ROW)
    git("add", _ALLOW)
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "b")
    assert load_allowlist_at(tmp_path, "HEAD") == {"delete": "the plan file keeps its own undo log"}
    assert load_allowlist_at(tmp_path, "HEAD~1") == {}
    # The worktree copy is not what is read: the commit is.
    allow.write_text("delete\tsomething else\n")
    assert load_allowlist_at(tmp_path, "HEAD")["delete"].startswith("the plan file")
    with pytest.raises(CheckError):
        load_allowlist_at(tmp_path, "no-such-rev")
    allow.write_text("delete-without-a-reason\n")
    git("add", _ALLOW)
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "c")
    with pytest.raises(CheckError):
        load_allowlist_at(tmp_path, "HEAD")
    git("rm", "-q", _ALLOW)
    (tmp_path / _ALLOW).mkdir(parents=True)
    (tmp_path / _ALLOW / "f").write_text(_ROW)
    git("add", _ALLOW)
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "d")
    with pytest.raises(CheckError):
        load_allowlist_at(tmp_path, "HEAD")


def test_a_malformed_allow_list_on_main_holds_the_landing(repo):
    """A list the gate cannot read answers nothing: the duty says the search
    could not run, and the bundle is not ok."""
    repo.advance_main(_ALLOW, "delete-without-a-reason\n")
    _bundle_with_a_copy(repo)
    result = _duty(repo)
    assert "allowlist" in (result.get("prior_art_error") or ""), result.get("prior_art_error")
    assert any("prior-art search could not run" in f for f in result["findings"])
    assert not result["ok"]


def test_an_allow_copy_git_cannot_show_is_a_refusal(tmp_path, monkeypatch):
    """The file is listed at the revision but ``git show`` refuses it: that
    is a refusal too, never the empty list."""
    import subprocess
    from delfin.agent import ci_prior_art, safe_git

    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    allow = tmp_path / _ALLOW
    allow.parent.mkdir(parents=True)
    allow.write_text(_ROW)
    subprocess.run(["git", "-C", str(tmp_path), "add", _ALLOW], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t", "-c",
                    "user.email=t@t", "commit", "-qm", "a"], check=True)
    real = safe_git.run

    def refusing(args, cwd, **kw):
        if args and args[0] == "show":
            return subprocess.CompletedProcess(list(args), 128, "", "fatal: refused")
        return real(args, cwd, **kw)

    monkeypatch.setattr(ci_prior_art.safe_git, "run", refusing)
    with pytest.raises(ci_prior_art.CheckError, match="cannot be read"):
        ci_prior_art.load_allowlist_at(tmp_path, "HEAD")
