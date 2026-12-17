"""One helper answers "how many commits is this branch ahead of its base?".

Measured on ``origin/main`` (2026-12-14, ``git grep -n 'rev-list' --
delfin/agent/swarm/``): the argv ``git rev-list --count <base>..<ref>`` was
spelled inline in FIVE places --

* ``final_guard.branch_commits``  (is a budget/timeout ending empty?)
* ``stages._arm_commits``         (an integrator's arms)
* ``stages._integrator_empty``    (the integrator's own branch)
* ``wave.status``                 (the per-member ``commits`` row)
* ``wave.packages``               (the per-package arm/integrator counts)

Five copies of one range expression is five chances to drift: swapping ``..``
for ``...`` in one of them would silently change which endings count as
delivered -- exactly the class of defect the final-guard and empty-integrator
holds exist to prevent.

This file proves three things.

1. **The helper's contract is the old behaviour, exactly.** Same argv, same
   argument order, ``int(out or 0)`` reading of empty output (so whitespace or
   non-integer text still RAISES, as it did inline), and -- the point of the
   package -- a git failure PROPAGATES. The helper returns no default, so no
   caller can mistake "git could not answer" for "nothing was delivered".

2. **Every caller routes through it.** Replacing ``gitrefs.count_ahead`` and
   re-running each CALLER must change every result. A caller whose result does
   not move is a caller that still computes the count itself. The two protected
   callers are measured in a copy of this tree with
   ``tests/fixtures/rvc-protected-files.patch`` applied, because ``wave.py``
   and ``stages.py`` may not be edited on this branch.

3. **The routes are real.** With the patch applied, no ``rev-list ... --count``
   remains anywhere under ``delfin/agent/swarm/`` except the helper's own body,
   and the two protected callers reach the helper through the entries the
   product calls (``wave.status`` / ``wave.packages``), not by a private alias.

RED on ``origin/main``: ``delfin.agent.swarm.gitrefs`` does not exist there, so
the helper's contract cannot even be imported, and every test that replaces the
helper cannot import it either. The guard's own count is red there by (2): with
no helper to replace, the guard answers its own number. The spelling scan is red
there by (3): five spellings survive.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
#: The patch is committed under ``tests/fixtures/`` on purpose: ``scratch/`` is
#: gitignored (``.gitignore:178``), so a test reading it from there passes in the
#: author's tree and errors in every clean checkout -- it would prove nothing
#: about the branch. This fixture is the tracked copy a person applies and the
#: one this test reads; ``test_the_shipped_patch_and_the_fixture_agree`` holds
#: any copy left at the old scratch path identical to it.
PATCH = Path(__file__).resolve().parent / "fixtures" / "rvc-protected-files.patch"

#: The helper itself and the two files this branch may not edit. Everything
#: else under ``swarm/`` must ask the helper.
_HELPER = "delfin/agent/swarm/gitrefs.py"
_PROTECTED = ("delfin/agent/swarm/wave.py", "delfin/agent/swarm/stages.py")
_ALLOWED = (_HELPER, *_PROTECTED)


# ---------------------------------------------------------------------------
# 1. The helper's contract -- the behaviour the five inline sites had
# ---------------------------------------------------------------------------

def test_the_helper_spells_the_range_exactly_as_the_callers_did():
    """``rev-list --count <base>..<ref>``, exclusive of base, in that order."""
    from delfin.agent.swarm import gitrefs

    seen = []

    def fake_git(repo, *args):
        seen.append((repo, *args))
        return " 4 \n"

    assert gitrefs.count_ahead(fake_git, "/repo", "origin/main", "wave/r1/x") == 4
    assert seen == [("/repo", "rev-list", "--count", "origin/main..wave/r1/x")]


def test_the_helper_reads_empty_output_exactly_as_the_inline_spellings_did():
    """Every inline site read ``int(_git(...) or 0)``.

    That maps only a FALSY answer to 0. Whitespace-only or non-integer text
    raises ValueError, exactly as it did inline -- pinning both stops a future
    ``int(out or 0)`` -> ``int(out.strip() or 0)`` tidy-up from changing what a
    caller catches.
    """
    from delfin.agent.swarm import gitrefs

    assert gitrefs.count_ahead(lambda *a: "", "/r", "b", "t") == 0
    with pytest.raises(ValueError):
        gitrefs.count_ahead(lambda *a: "not-a-count", "/r", "b", "t")
    assert gitrefs.count_ahead(lambda *a: " 4 \n", "/r", "b", "t") == 4


def test_a_git_failure_is_never_turned_into_a_number():
    """The core property: a failure stays a failure in the caller's hands.

    Input that would make this fail: a runner raising CalledProcessError (a ref
    that does not resolve), OSError (no git) or ValueError (junk output). Any
    of these must escape count_ahead -- returning 0 here is the fail-open this
    package exists to prevent.
    """
    from delfin.agent.swarm import gitrefs

    boom = subprocess.CalledProcessError(128, ["git"], "", "bad revision")
    for exc in (boom, OSError("no git"), ValueError("not a number")):
        with pytest.raises(type(exc)):
            gitrefs.count_ahead(
                lambda *a, _e=exc: (_ for _ in ()).throw(_e), "/r", "b", "t")


def test_the_error_tuple_names_every_case_the_callers_caught():
    """``GIT_ERRORS`` is what the routed callers catch; losing a case turns a
    caller that answered 0/None into one that raises."""
    from delfin.agent.swarm import gitrefs

    assert subprocess.CalledProcessError in gitrefs.GIT_ERRORS
    assert OSError in gitrefs.GIT_ERRORS
    assert ValueError in gitrefs.GIT_ERRORS
    # FileNotFoundError is what safe_git raises for "git is not installed";
    # it is an OSError, which is why OSError must stay in the tuple. Ask the
    # shipped helper rather than the exception hierarchy: a runner raising it
    # must come out as an error the callers' except tuple catches.
    def missing_git(*a):
        raise FileNotFoundError("git is not installed")

    with pytest.raises(FileNotFoundError) as exc:
        gitrefs.count_ahead(missing_git, "/r", "b", "t")
    assert isinstance(exc.value, gitrefs.GIT_ERRORS)


def test_the_default_runner_asks_the_repository_it_was_given(tmp_path):
    """``git=None`` is the module's own safe_git adapter, against real git.

    RED before the fix: the default runner passed four positionals to
    ``safe_git.check_output(args, cwd)``, so every ``count_ahead(None, ...)``
    call -- exactly how the shipped rvc patch routes ``stages._arm_commits``
    and ``stages._integrator_empty`` -- raised a TypeError that is not in
    GIT_ERRORS. No contract test drove the default runner, so the suite was
    green while it shipped.

    The repository passed as ``repo`` is the repository the count is asked of:
    the inline ``wave._git(repo, ...)`` spellings set ``cwd=repo``. A ref that
    does not resolve raises CalledProcessError (in GIT_ERRORS), never a number.
    """
    from delfin.agent.swarm import gitrefs

    repo = tmp_path / "repo"
    repo.mkdir()

    def git(*args):
        subprocess.run(["git", *args], cwd=repo, check=True,
                       capture_output=True, text=True)

    git("init", "-q", "-b", "main")
    git("config", "user.email", "t@example.org")
    git("config", "user.name", "t")
    (repo / "f").write_text("a\n")
    git("add", "f")
    git("commit", "-qm", "one")
    git("checkout", "-qb", "wave/r/a1")
    (repo / "f").write_text("b\n")
    git("commit", "-qam", "two")
    git("checkout", "-q", "main")

    assert gitrefs.count_ahead(None, repo, "main", "wave/r/a1") == 1
    with pytest.raises(subprocess.CalledProcessError) as exc:
        gitrefs.count_ahead(None, repo, "main", "no/such/ref")
    assert isinstance(exc.value, gitrefs.GIT_ERRORS)


# ---------------------------------------------------------------------------
# 2. The editable caller in this tree
# ---------------------------------------------------------------------------

def test_the_guard_reads_its_count_through_the_helper(tmp_path, monkeypatch):
    """Drive ``final_guard.branch_commits`` -- a real caller -- while the
    helper is replaced.

    If the guard still spelled the count itself, the replacement would change
    nothing and this test would see 3 (what ``wave._git`` answers), not 7.
    """
    from delfin.agent.swarm import final_guard, gitrefs

    task = {"id": "w/t1", "branch": "wave/w/t1", "base": "main"}
    monkeypatch.setattr(final_guard.wave, "load_state",
                        lambda run: {"repo": str(tmp_path)})
    monkeypatch.setattr(final_guard.wave, "_git", lambda repo, *args: "3")
    monkeypatch.setattr(gitrefs, "count_ahead", lambda *a, **k: 7)

    assert final_guard.branch_commits("run", task, dict(task)) == 7


def test_a_missing_branch_key_is_still_read_as_unknown(tmp_path, monkeypatch):
    """Control, green on both trees: the guard's ``KeyError`` handling.

    It answers None for an agent record with no ``branch`` -- the case that
    would break if the routing stopped catching KeyError.
    """
    from delfin.agent.swarm import final_guard

    monkeypatch.setattr(final_guard.wave, "load_state",
                        lambda run: {"repo": str(tmp_path)})
    assert final_guard.branch_commits(
        "run", {"id": "x", "base": "main"}, {"id": "x"}) is None


# ---------------------------------------------------------------------------
# 3. The protected callers, through the stage functions the tick calls
# ---------------------------------------------------------------------------

def _state(tmp_path: Path) -> dict:
    agent = {"id": "a1", "branch": "wave/r/a1", "task": {"base": "main"},
             "worktree": str(tmp_path), "log": str(tmp_path / "a1.log")}
    return {"repo": str(tmp_path), "agents": {"a1": agent}}


def _patched_state(tree: Path) -> dict:
    agent = {"id": "a1", "branch": "wave/r/a1", "task": {"base": "main"},
             "worktree": str(tree), "log": str(tree / "a1.log")}
    return {"repo": str(tree), "agents": {"a1": agent}}


# ---------------------------------------------------------------------------
# 4. The protected callers, in a copy with the patch applied
# ---------------------------------------------------------------------------

def test_the_shipped_patch_and_the_fixture_agree():
    """The fixture this suite reads is the patch the operator is given.

    ``scratch/`` is gitignored, so the shipped copy is absent from every clean
    checkout and cannot be the one a test depends on. It is still the file a
    person applies, so the two must not drift: when the shipped copy is present
    (the author's tree, or an operator's after ``git apply``) it must be
    byte-identical to the fixture. When it is absent -- every CI checkout and
    every real run -- the fixture alone is the record, and the other four tests
    in this section still prove the routing end to end.
    """
    shipped = ROOT / "scratch" / "rvc-protected-files.patch"
    assert PATCH.is_file(), f"the fixture is missing: {PATCH}"
    if shipped.is_file():
        assert shipped.read_bytes() == PATCH.read_bytes(), (
            f"{shipped} and {PATCH} have drifted apart; copy the shipped patch "
            "over the fixture (or the reverse) and commit both")


@pytest.fixture
def patched(tmp_path):
    """A copy of THIS tree's ``delfin/`` with the shipped patch applied."""
    import shutil

    tree = tmp_path / "tree"
    shutil.copytree(ROOT / "delfin", tree / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    # ``patch``, not ``git apply``: inside a git checkout ``git apply`` resolves
    # paths against the ENCLOSING repository and skips files that are not
    # tracked there (measured: "Skipped patch ..." with exit 0 -- a silent
    # no-op that would have let this suite pass while measuring nothing).
    r = subprocess.run(["patch", "-p1", "-i", str(PATCH), "--batch",
                        "--forward"], cwd=tree, capture_output=True, text=True)
    if r.returncode != 0:
        pytest.fail(f"the shipped patch no longer applies: {r.stdout}{r.stderr}")
    return tree


def test_the_patch_applies_and_leaves_one_spelling(patched):
    """After the patch the only ``rev-list --count`` under ``swarm/`` is the
    helper's. A sixth copy reappearing anywhere fails here, by name."""
    root = patched / "delfin" / "agent" / "swarm"
    spellers = sorted(
        p.name for p in root.glob("*.py")
        if "rev-list" in p.read_text() and '"--count"' in p.read_text())
    assert spellers == [Path(_HELPER).name], (
        f"the count is still spelled by {spellers} -- every caller must route "
        "through gitrefs.count_ahead")


def test_the_status_and_package_views_reach_the_helper(patched, tmp_path):
    """Drive the two real entry points -- ``wave.status`` and
    ``wave.packages`` -- in the patched tree with the helper replaced.

    Both must report the replacement's number. A view that kept its own
    spelling reports what git said (0 on a directory that is not a repository)
    and fails here.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "a1.log").write_text('{"stop_reason": "done"}\n')
    probe = repo / "probe.py"
    probe.write_text(
        "import json, sys\n"
        "from pathlib import Path\n"
        "from delfin.agent.swarm import gitrefs, stages, wave\n"
        "\n"
        "repo = Path(sys.argv[1])\n"
        "waves = repo / 'waves'\n"
        "(waves / 'r1').mkdir(parents=True, exist_ok=True)\n"
        "(waves / 'r1' / 'tasks.json').write_text(json.dumps([\n"
        "    {'id': 'a1', 'base': 'main', 'brief': 'x'},\n"
        "    {'id': 'r1-int', 'base': 'main', 'brief': 'y'}]))\n"
        "agent = {'id': 'a1', 'branch': 'wave/r1/a1', 'task': {'base': 'main'},\n"
        "         'worktree': str(repo), 'log': str(repo / 'a1.log'),\n"
        "         'pid': 0, 'resumes': 0}\n"
        "integ = {'id': 'r1-int', 'branch': 'wave/r1/r1-int',\n"
        "         'task': {'base': 'main'}, 'worktree': str(repo),\n"
        "         'log': str(repo / 'a1.log'), 'pid': 0, 'resumes': 0}\n"
        "state = {'repo': str(repo), 'agents': {'a1': agent, 'r1-int': integ}}\n"
        "wave.root = lambda: waves\n"
        "wave.load_state = lambda run: state\n"
        "# The ONE reading every caller should go through.\n"
        "gitrefs.count_ahead = lambda *a, **k: 7\n"
        "out = {'status': [r.get('commits')"
        " for r in wave.status('r1')['members']],\n"
        "       'packages': wave.packages('r1'),\n"
        "       'arm_commits': [r['commits'] for r in stages._arm_commits(\n"
        "           'r1', {'collect': ['r1/a1']}, state)]}\n"
        "print(json.dumps(out, default=str))\n")
    # The child imports delfin's own modules, so it comes through
    # conftest.child_env: a private HOME and DELFIN_SCRATCH_STATE, so its
    # ~/.delfin sinks resolve outside the real home (the suite's in-memory
    # redirect stops at the process boundary).
    env = child_env(tmp_path)
    env.update({"PATH": "/usr/bin:/bin", "PYTHONPATH": str(patched)})
    r = subprocess.run([sys.executable, str(probe), str(repo)], cwd=repo,
                       capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr[-3000:]
    out = json_loads(r.stdout)
    assert out["status"] == [7, 7], (
        f"wave.status did not reach the helper: {out}")
    assert out["arm_commits"] == [7], (
        f"stages._arm_commits did not reach the helper: {out}")
    pkgs = out["packages"]
    assert pkgs and pkgs[0]["integrator"]["commits"] == 7, (
        f"wave.packages did not reach the helper: {out}")


def json_loads(text: str):
    """The probe's JSON, tolerant of a warning line on stdout."""
    import json

    for line in reversed(text.strip().splitlines()):
        line = line.strip()
        if line.startswith("{"):
            return json.loads(line)
    raise AssertionError(f"the probe printed no JSON: {text[-2000:]}")


def test_no_swarm_module_spells_the_count_itself():
    """On the branch as committed the two protected files still spell the
    count (they may not be edited here); every OTHER swarm module must not.

    This is the half that is red on the base, where ``final_guard`` spelled it.
    """
    root = ROOT / "delfin" / "agent" / "swarm"
    spellers = sorted(
        str(p.relative_to(ROOT)) for p in root.glob("*.py")
        if "rev-list" in p.read_text() and '"--count"' in p.read_text())
    stray = [p for p in spellers if p not in _ALLOWED]
    assert not stray, (
        f"the commit count is spelled outside the ONE helper ({_HELPER}) by "
        f"{stray} -- only the protected {list(_PROTECTED)} may still do so, "
        "and their routing is tests/fixtures/rvc-protected-files.patch")
