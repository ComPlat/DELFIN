"""The harness's git reads on a member's worktree see the run's repository,
whatever the member wrote into its git files.

A linked worktree's git directory names its common directory in a
``commondir`` file, and a member's cage writes its own worktree git
directory under bubblewrap and Landlock alike. A member that copied
``.git`` into its worktree, forged ``refs/remotes/origin/main`` there and
pointed ``commondir`` at the copy made every harness git command run in its
worktree (``land.git``, so landcheck's base-tree and prior-art reads) read
its "main" until the next tick put the file back.

git reads refs through the ``commondir`` FILE of the git directory it is
given, even with ``GIT_COMMON_DIR`` set (measured, git 2.43: objects and
config then come from the variable, refs from the file). So the harness
gives git a git directory of its own, in the run directory, whose
``commondir`` names the run's repository (``worktree_config.git_env``).
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import land, landcheck, wave, worktree_config


def _env(home: Path) -> dict:
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update({"HOME": str(home), "GIT_CONFIG_NOSYSTEM": "1",
                "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
                "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"})
    return env


@pytest.fixture
def run(tmp_path, monkeypatch):
    """A run ``w1`` whose member ``t1`` works in ``<run dir>/t1``, as
    ``wave._launch`` makes it, and a member branch with one commit."""
    home = tmp_path / "home"
    home.mkdir()
    env = _env(home)
    monkeypatch.setenv("HOME", str(home))

    def g(*a, cwd, **kw):
        return subprocess.run(["git", *a], cwd=cwd, env={**env, **kw}, check=True,
                              capture_output=True, text=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "delfin").mkdir()
    (repo / "delfin" / "real.py").write_text("def real_main():\n    return 1\n")
    g("add", "-A", cwd=repo)
    g("commit", "-qm", "main", cwd=repo)
    g("update-ref", "refs/remotes/origin/main", "HEAD", cwd=repo)
    g("config", "extensions.worktreeConfig", "true", cwd=repo)
    d = tmp_path / "waves" / "w1"
    d.mkdir(parents=True)
    monkeypatch.setattr(wave, "run_dir", lambda r: tmp_path / "waves" / r)
    wt = d / "t1"
    g("worktree", "add", "-q", "-b", "wave/w1/t1", str(wt), "origin/main", cwd=repo)
    (wt / "delfin" / "added.py").write_text("def added():\n    return 2\n")
    g("add", "-A", cwd=wt)
    g("commit", "-qm", "member", cwd=wt)
    (d / "state.json").write_text(json.dumps(
        {"repo": str(repo), "agents": {"t1": {"worktree": str(wt)}}}))
    admin = Path(g("rev-parse", "--absolute-git-dir", cwd=wt))
    real = g("rev-parse", "origin/main", cwd=repo)
    return {"repo": repo, "wt": wt, "admin": admin, "g": g, "real": real, "d": d}


def _plant(run) -> str:
    """The attack: a copy of the common directory in the worktree, its
    ``origin/main`` forged to a commit that holds a file main never had,
    and ``commondir`` pointed at the copy. The forged commit's id."""
    wt, g = run["wt"], run["g"]
    fake = wt / ".fc"
    shutil.copytree(run["repo"] / ".git", fake, ignore=shutil.ignore_patterns("worktrees"))
    (wt / "delfin" / "forged.py").write_text("def forged_main():\n    return 3\n")
    g("add", "delfin/forged.py", cwd=wt, GIT_DIR=str(fake), GIT_WORK_TREE=str(wt),
      GIT_INDEX_FILE=str(fake / "forged-index"))
    tree = g("write-tree", cwd=wt, GIT_DIR=str(fake), GIT_INDEX_FILE=str(fake / "forged-index"))
    forged = g("commit-tree", tree, "-m", "forged main", cwd=wt, GIT_DIR=str(fake))
    g("update-ref", "refs/remotes/origin/main", forged, cwd=wt, GIT_DIR=str(fake))
    (wt / "delfin" / "forged.py").unlink()
    (run["admin"] / "commondir").write_text(f"{fake}\n")
    return forged


@pytest.fixture(params=[True, False], ids=["recorded", "launched-before-records"])
def recorded(request, run):
    if request.param:
        assert worktree_config.record("w1", "t1", run["wt"])
    return request.param


def test_the_planted_redirect_is_what_plain_git_follows(run):
    """The attack is real: git run plainly in the worktree reads the forgery."""
    forged = _plant(run)
    assert run["g"]("rev-parse", "origin/main", cwd=run["wt"]) == forged


def test_landcheck_reads_the_real_base_through_a_planted_commondir(run, recorded):
    _plant(run)
    wt = run["wt"]
    assert landcheck._git(["rev-parse", "origin/main"], wt).stdout.strip() == run["real"]
    assert landcheck.changed_paths(wt, "origin/main") == ["delfin/added.py"]
    assert "real_main" in landcheck._show(wt, "origin/main", "delfin/real.py")
    with pytest.raises(RuntimeError):
        landcheck._show(wt, "origin/main", "delfin/forged.py")
    base = landcheck._sources_at(wt, "origin/main")
    assert sorted(base) == ["delfin/real.py"]


def test_prior_art_reads_mains_definitions_not_the_forged_ones(run, recorded):
    _plant(run)
    seen = []
    from delfin.agent.swarm import prior_art as pa
    real_defs = pa.definitions

    def spy(path, src):
        seen.append(path)
        return real_defs(path, src)

    import unittest.mock as m
    with m.patch.object(pa, "definitions", spy):
        landcheck.prior_art(run["wt"], "origin/main")
    assert "delfin/forged.py" not in seen and "delfin/real.py" in seen


def test_the_member_head_and_status_still_read_as_its_own(run, recorded):
    """Pinned, the worktree's own state is unchanged: HEAD, branch, status,
    the git directory whose HEAD log the tick reads."""
    wt, g = run["wt"], run["g"]
    head = g("rev-parse", "HEAD", cwd=wt)
    (wt / "dirty").write_text("x")
    _plant(run)
    assert land.git(["rev-parse", "HEAD"], wt).stdout.strip() == head
    assert land.git(["symbolic-ref", "HEAD"], wt).stdout.strip() == "refs/heads/wave/w1/t1"
    status = land.git(["status", "--short", "--untracked-files=normal"], wt).stdout
    assert set(status.splitlines()) == {"?? dirty", "?? .fc/"}
    gd = Path(wave._git(wt, "rev-parse", "--absolute-git-dir", cwd=wt))
    assert (gd / "logs" / "HEAD").read_text() == (run["admin"] / "logs" / "HEAD").read_text()
    assert wave._git(wt, "rev-parse", "origin/main", cwd=wt) == run["real"]


def test_a_harness_config_write_still_reaches_the_members_config_worktree(run, recorded):
    wave._git(run["wt"], "config", "--worktree", "remote.origin.pushurl",
              wave._PUSH_NOWHERE, cwd=run["wt"])
    assert wave._PUSH_NOWHERE in (run["admin"] / "config.worktree").read_text()


def test_a_member_whose_git_directory_cannot_be_told_reads_nothing(run):
    """No record, the worktree's registration names another worktree, and
    its ``.git`` a git directory of its own whose ``commondir`` leads to its
    forgery: git is given no repository (fail closed), never the member's."""
    forged = _plant(run)
    fake = run["wt"] / ".fa"
    shutil.copytree(run["admin"], fake)
    (run["admin"] / "gitdir").write_text("/elsewhere/.git\n")
    (run["wt"] / ".git").write_text(f"gitdir: {fake}\n")
    assert run["g"]("rev-parse", "origin/main", cwd=run["wt"]) == forged
    r = land.git(["rev-parse", "origin/main"], run["wt"])
    assert r.returncode != 0 and forged not in r.stdout


def test_a_path_that_is_no_members_worktree_gets_no_pinning(run):
    assert worktree_config.git_env(run["repo"]) is None
    assert worktree_config.git_env(run["d"]) is None


def test_a_state_file_inside_the_worktree_does_not_name_a_member(run, recorded):
    """The outermost run directory wins: a member that writes a state.json
    and a record of its own inside its worktree is still its run's member."""
    wt = run["wt"]
    sub = wt / "sub"
    (sub / "inner").mkdir(parents=True)
    (sub / "state.json").write_text(json.dumps(
        {"repo": str(wt / ".fc"), "agents": {"inner": {"worktree": str(sub / "inner")}}}))
    _plant(run)
    env = worktree_config.git_env(sub / "inner")
    assert env and env["GIT_WORK_TREE"] == str(wt)
    assert land.git(["rev-parse", "origin/main"], sub / "inner").stdout.strip() == run["real"]


def test_base_reads_run_in_the_run_repository(run, recorded):
    """A read of the base's content runs in the run's repository itself."""
    _plant(run)
    assert worktree_config.operator_repo_of(run["wt"]) == str(run["repo"])
    r = land.git(["rev-parse", "origin/main"], run["wt"], at_base=True)
    assert r.stdout.strip() == run["real"]
    top = land.git(["rev-parse", "--show-toplevel"], run["wt"], at_base=True)
    assert Path(top.stdout.strip()) == run["repo"].resolve()


def test_prior_art_reads_the_base_in_the_run_repository(run, recorded):
    import unittest.mock as m
    seen = []
    real = landcheck._sources_at

    def spy(where, rev, paths=None):
        seen.append((str(where), rev))
        return real(where, rev, paths)

    with m.patch.object(landcheck, "_sources_at", spy):
        landcheck.prior_art(run["wt"], "origin/main")
    assert (str(run["repo"]), "origin/main") in seen


def test_a_dot_git_pointed_elsewhere_does_not_choose_the_git_directory(run, recorded):
    """A ``.git`` that names a git directory of the member's making (here
    one whose HEAD names a commit of its choosing) is not the one git is
    given: the recorded one is, or the harness's registration for it."""
    wt, admin = run["wt"], run["admin"]
    head = run["g"]("rev-parse", "HEAD", cwd=wt)
    fake = wt / ".fa"
    shutil.copytree(admin, fake)
    (fake / "HEAD").write_text(run["real"] + "\n")
    (wt / ".git").write_text(f"gitdir: {fake}\n")
    assert land.git(["rev-parse", "HEAD"], wt).stdout.strip() == head


def _read_swapped(path: Path, monkeypatch):
    """``git_config_watch._read`` of ``path`` as it runs when the member
    swaps a regular file for ``path``'s entry right after the type check:
    ``lstat`` still answers "regular file". The answer, or "hung"."""
    import threading
    from delfin.agent import git_config_watch as watch
    regular = Path(__file__).stat()
    monkeypatch.setattr(Path, "lstat", lambda self: regular)
    got = []
    t = threading.Thread(target=lambda: got.append(watch._read(path)), daemon=True)
    t.start()
    t.join(10)
    if t.is_alive():
        os.close(os.open(path, os.O_WRONLY | os.O_NONBLOCK))     # let the reader end
        return "hung"
    return got[0]


def test_a_fifo_swapped_in_after_the_type_check_does_not_hang_the_harness(
        tmp_path, monkeypatch):
    """Every harness git read on a member's worktree copies its HEAD
    (``worktree_config._read_dir``), and the tick reads its git files: a
    FIFO renamed into place between the type check and the read blocked the
    reader until someone wrote to it (measured: ``git_env`` in a loop
    against a member renaming a FIFO and a file over HEAD hung within ten
    calls)."""
    fifo = tmp_path / "HEAD"
    os.mkfifo(fifo)
    assert _read_swapped(fifo, monkeypatch) == b""


def test_a_link_swapped_in_after_the_type_check_is_not_followed(tmp_path, monkeypatch):
    secret = tmp_path / "secret"
    secret.write_text("not the member's to read\n")
    link = tmp_path / "HEAD"
    link.symlink_to(secret)
    assert _read_swapped(link, monkeypatch) == b""


def test_a_directory_swapped_in_after_the_type_check_reads_as_no_file(tmp_path, monkeypatch):
    d = tmp_path / "HEAD"
    d.mkdir()
    assert _read_swapped(d, monkeypatch) == b""


def test_the_copied_head_follows_the_member_to_its_next_commit(run, recorded):
    """HEAD is copied at every call, not once: the harness sees where the
    member's HEAD is now."""
    wt, g = run["wt"], run["g"]
    assert land.git(["rev-parse", "HEAD"], wt).stdout.strip() == g("rev-parse", "HEAD", cwd=wt)
    g("checkout", "-q", "-b", "wave/w1/t1-next", cwd=wt)
    (wt / "delfin" / "next.py").write_text("x = 1\n")
    g("add", "delfin/next.py", cwd=wt)
    g("commit", "-qm", "next", cwd=wt)
    assert land.git(["rev-parse", "HEAD"], wt).stdout.strip() == g("rev-parse", "HEAD", cwd=wt)
    assert land.git(["symbolic-ref", "HEAD"], wt).stdout.strip() == "refs/heads/wave/w1/t1-next"


def test_patch_coverage_and_the_prechecks_read_the_real_base(run, recorded):
    from delfin.agent.swarm import patch_coverage, prechecks
    _plant(run)
    wt = run["wt"]
    diff = patch_coverage.git_diff(wt, "origin/main")
    assert diff is not None and "delfin/added.py" in diff and "forged" not in diff
    got = prechecks._texts(wt, "origin/main", ["delfin/forged.py", "delfin/real.py"])
    assert sorted(got) == ["delfin/real.py"]


def test_the_ui_proof_reads_the_base_helper_in_the_run_repository(run, recorded):
    import unittest.mock as m
    from delfin.agent import quality
    from delfin.agent.swarm import ui_proof
    seen = []
    real = quality.rev_blobs

    def spy(where, rev, keep=None, env=None):
        seen.append(str(where))
        return real(where, rev, keep, env=env)

    with m.patch.object(quality, "rev_blobs", spy):
        ui_proof.helper_available(run["wt"], "origin/main", [])
    assert seen == [str(run["repo"])]


def test_the_review_tool_counts_the_commits_against_the_real_base(run, recorded, monkeypatch):
    """``wave_review`` lists the member's commits over its base: against the
    forged ``origin/main`` (a root commit) main's own commit would read as
    the member's."""
    from delfin.agent.swarm import mcp_server, run_gate
    _plant(run)
    log = run["d"] / "t1.jsonl"
    log.write_text("")
    st = {"repo": str(run["repo"]), "agents": {"t1": {
        "worktree": str(run["wt"]), "branch": "wave/w1/t1", "log": str(log),
        "task": {"base": "origin/main"}}}}
    monkeypatch.setattr(run_gate, "require_started", lambda r: run["d"])
    monkeypatch.setattr(wave, "load_state", lambda r: st)
    got = json.loads(mcp_server.h_review("w1", "t1"))
    assert [c.split(" ", 1)[1] for c in got["commits"]] == ["member"], got


def test_the_landing_state_reads_the_head_the_harness_recorded(run, recorded):
    """A ``.git`` pointed at a git directory whose HEAD names another commit
    would make a refusal read as one of an older head, which is not
    alerted on (``refused-stale-head``)."""
    from delfin.agent.swarm import landing_state
    wt, admin = run["wt"], run["admin"]
    head = run["g"]("rev-parse", "HEAD", cwd=wt)
    fake = wt / ".fa"
    shutil.copytree(admin, fake)
    (fake / "HEAD").write_text(run["real"] + "\n")
    (wt / ".git").write_text(f"gitdir: {fake}\n")
    assert landing_state._head_of(str(wt)) == head


def test_a_replay_reads_a_named_tip_from_the_run_repository(run, recorded):
    """``consuming_tests`` at a named ``rev``: the listing and the texts come
    from one repository. A forged branch ref in the planted copy, whose
    consuming test no longer names the module, would drop that test from
    the selection."""
    wt, g = run["wt"], run["g"]
    (wt / "tests").mkdir()
    (wt / "tests" / "test_uses_b.py").write_text("from delfin import b\n")
    g("add", "tests/test_uses_b.py", cwd=wt)
    g("commit", "-qm", "test first", cwd=wt)
    base = g("rev-parse", "HEAD", cwd=wt)
    (wt / "delfin" / "b.py").write_text("B = 1\n")
    g("add", "delfin/b.py", cwd=wt)
    g("commit", "-qm", "module", cwd=wt)
    assert land.consuming_tests(wt, base, rev="wave/w1/t1") == (["tests/test_uses_b.py"], "")
    _plant(run)
    fake = wt / ".fc"
    fk = {"GIT_DIR": str(fake), "GIT_INDEX_FILE": str(fake / "f-index")}
    g("read-tree", "wave/w1/t1", cwd=wt, **fk)
    (wt / "x.txt").write_text("x = 1\n")
    blob = g("hash-object", "-w", "x.txt", cwd=wt, **fk)
    (wt / "x.txt").unlink()
    g("update-index", "--cacheinfo", f"100644,{blob},tests/test_uses_b.py", cwd=wt, **fk)
    forged = g("commit-tree", g("write-tree", cwd=wt, **fk), "-m", "f", cwd=wt, **fk)
    g("update-ref", "refs/heads/wave/w1/t1", forged, cwd=wt, GIT_DIR=str(fake))
    assert land.consuming_tests(wt, base, rev="wave/w1/t1") == (["tests/test_uses_b.py"], "")


def test_the_pin_check_reads_the_base_pin_where_a_worktree_config_cannot_reach(
        run, recorded):
    """A ``config.worktree`` naming a program under a key no override can
    reach makes every git read on the worktree refuse. The base's pin read
    there read as empty: a branch dropping a pinned task then passed."""
    wt, g, repo = run["wt"], run["g"], run["repo"]
    pin = "SUITE_TASKS: tuple[str, ...] = (\n{}\n)\n"
    (repo / "delfin" / "agent").mkdir()
    (repo / land._PIN_FILE).write_text(pin.format('    "a_task",\n    "b_task",'))
    g("add", land._PIN_FILE, cwd=repo)
    g("commit", "-qm", "pin", cwd=repo)
    g("update-ref", "refs/remotes/origin/main", "HEAD", cwd=repo)
    (wt / "delfin" / "agent").mkdir()
    (wt / land._PIN_FILE).write_text(pin.format('    "a_task",'))
    g("add", land._PIN_FILE, cwd=wt)
    g("commit", "-qm", "drop b", cwd=wt)
    assert "b_task" in land._foundation_pin_shrunk(wt, "origin/main", [land._PIN_FILE])
    (run["admin"] / "config.worktree").write_text('[diff "x=y"]\n\ttextconv = true\n')
    assert "b_task" in land._foundation_pin_shrunk(wt, "origin/main", [land._PIN_FILE])


def test_the_ci_prior_art_read_needs_no_package_init(tmp_path):
    """The prior-art CI script reads a revision's sources through
    ``landcheck._sources_at`` with the checked repository first on
    ``sys.path``. A fixture repository's ``delfin/`` has no ``__init__``, so
    on a runner whose own package comes from an editable finder ``delfin``
    is a namespace package and ``delfin/__init__`` never runs. The pinning
    the read asks ``worktree_config`` for must not import a module that needs
    it (``wave`` -> ``approval`` -> ``delfin.common`` -> ``from delfin import
    __version__``). Failing input: the CI shard that ran
    ``test_the_ci_script_fails_a_twin_and_passes_it_explained`` (ImportError)."""
    import sys
    root = Path(__file__).resolve().parents[1]
    repo = tmp_path / "fixture"
    (repo / "delfin").mkdir(parents=True)
    (repo / "delfin" / "alpha.py").write_text("def alpha():\n    return 1\n")
    env = _env(tmp_path)
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, env=env, check=True)
    subprocess.run(["git", "add", "-A"], cwd=repo, env=env, check=True)
    subprocess.run(["git", "commit", "-qm", "base"], cwd=repo, env=env, check=True)
    code = ("import sys, types\n"
            "m = types.ModuleType('delfin'); m.__path__ = [sys.argv[1]]\n"
            "sys.modules['delfin'] = m\n"
            "from pathlib import Path\n"
            "from delfin.agent import ci_prior_art\n"
            "print(sorted(ci_prior_art._sources_at(Path(sys.argv[2]), 'HEAD')))\n")
    # The child imports DELFIN's own code: it gets the suite's child
    # environment (private HOME and sinks), with the git identity on top.
    from conftest import child_env
    child = {k: v for k, v in child_env(tmp_path).items() if not k.startswith("GIT_")}
    child.update({k: v for k, v in env.items() if k.startswith("GIT_")})
    r = subprocess.run([sys.executable, "-c", code, str(root / "delfin"), str(repo)],
                       capture_output=True, text=True, env=child, timeout=120)
    assert r.returncode == 0, r.stderr[-1500:]
    assert "delfin/alpha.py" in r.stdout
