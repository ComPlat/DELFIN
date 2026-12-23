"""The land check answers four final-review defect classes from the diff alone.

Final reviews of swarm pull requests kept refusing shapes a reader of the diff
can decide mechanically. Each is seeded into a planted bundle here and read
from the product entry the land stage runs (``landcheck.run``) -- its blocking
``findings`` -- with a control of the same shape and no defect:

1. ``stale-pin``    a test pins a string in a module's SOURCE text, and the
                    bundle moved that string to another module (PR #1375).
2. ``git-identity`` a test commits in a scratch repository and names no git
                    identity: green on a host with one, red on CI (PR #1353).
3. ``base-import``  a NOTE: a new test file imports, unguarded, a module the
                    base lacks, so on the base it cannot even be collected (the
                    land check records that file red on the base itself).
4. ``path-compare`` a NOTE (never blocking): a path compared with a guard set as
                    text, in a function that normalises neither side.

The cage cannot be built on this host, so the duty is called with the cage
reported unavailable: these classes are answered BEFORE the cage is consulted
(that is the point -- seconds, not a run), and the duty's early return still
composes ``findings``.

RED on the base: ``landcheck`` has no pre-checks there, so no finding below
appears and every seeded test fails on its first assertion; the controls pass
on both.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

try:
    from delfin.agent.swarm import prechecks
except ImportError:  # the module is this bundle's own: a base tree has none
    prechecks = None

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    Repo, _git)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _result(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, cage=(False, "no cage on this host"),
                         budget_s=60.0)


def _hits(result: dict, needle: str) -> list[str]:
    return [f for f in result.get("findings") or [] if needle in f]


def _measured(result: dict) -> None:
    """``prechecks`` RAN: "no finding" then means checked, not skipped."""
    assert "prechecks" in result, sorted(result)
    assert not any(w.startswith("prechecks:")
                   for w in result.get("classes_not_measured") or []), result


def _on_main(repo, files: dict[str, str]) -> None:
    """Put ``files`` on main AND under the bundle: the state the bundle starts from."""
    for rel, text in files.items():
        repo.advance_main(rel, text)
    _git("merge", "-q", "--ff-only", "main", cwd=repo.wt)


# -- 1. a source pin the bundle made stale --------------------------------------

_CLI = ("def other():\n    return 1\n\n\n"
        "def summary(n):\n    return f'{n} passed \"ok\" NOT MEASURED'\n")
_CLI_AFTER = "from delfin.agent.cli_bench import summary  # noqa: F401\n\n\ndef other():\n    return 1\n"
_BENCH = "def summary(n):\n    return f'{n} passed \"ok\" NOT MEASURED'\n"


def _pin_test(target: str) -> str:
    return ("import pathlib\n\n\n"
            "def test_the_summary_line_says_it():\n"
            "    src = (pathlib.Path(__file__).resolve().parents[1] / 'delfin' / 'agent'\n"
            f"           / '{target}').read_text(encoding='utf-8')\n"
            "    i = src.index('passed \"')\n"
            "    block = src[i:i + 200]\n"
            "    assert 'NOT MEASURED' in block\n")


def _pin_base(repo) -> None:
    _on_main(repo, {"delfin/agent/__init__.py": "", "delfin/agent/cli.py": _CLI,
                    "tests/test_summary_text.py": _pin_test("cli.py")})


def test_a_pin_on_text_the_bundle_moved_away_is_refused(repo):
    """PR #1375: the bench summary moved from cli.py to cli_bench.py and a test
    kept reading cli.py. The test is not in the diff; the move is."""
    _pin_base(repo)
    repo.change("delfin/agent/cli.py", _CLI_AFTER)
    repo.change("delfin/agent/cli_bench.py", _BENCH)
    repo.commit()
    result = _result(repo)
    hit = _hits(result, "pins the source text of delfin/agent/cli.py")
    assert hit, result.get("findings")
    assert hit[0].startswith("tests/test_summary_text.py:4 "), hit
    assert "it now lives in delfin/agent/cli_bench.py" in hit[0], hit


def test_a_pin_through_getsource_is_read_too(repo):
    _on_main(repo, {"delfin/agent/__init__.py": "", "delfin/agent/cli.py": _CLI,
                    "tests/test_summary_src.py": (
                        "import inspect\nfrom delfin.agent import cli\n\n\n"
                        "def test_it():\n    src = inspect.getsource(cli)\n"
                        "    assert 'NOT MEASURED' in src\n")})
    repo.change("delfin/agent/cli.py", _CLI_AFTER)
    repo.change("delfin/agent/cli_bench.py", _BENCH)
    repo.commit()
    assert _hits(_result(repo), "tests/test_summary_src.py:5 pins the source text"), \
        _result(repo).get("findings")


def test_a_pin_by_index_alone_is_read(repo):
    """``src.index(...)`` raises when the text is gone: a pin as much as ``in``."""
    _on_main(repo, {"delfin/agent/__init__.py": "", "delfin/agent/cli.py": _CLI,
                    "tests/test_summary_text.py": _pin_test("cli.py").replace(
                        "    assert 'NOT MEASURED' in block\n", "")})
    repo.change("delfin/agent/cli.py", _CLI_AFTER)
    repo.change("delfin/agent/cli_bench.py", _BENCH)
    repo.commit()
    assert _hits(_result(repo), "no longer contains 'passed \"'")


def test_a_pin_that_was_already_stale_on_the_base_is_not_this_bundles(repo):
    """Control: the pinned text was never in the file; the bundle removed nothing."""
    _on_main(repo, {"delfin/agent/__init__.py": "", "delfin/agent/cli.py": _CLI,
                    "tests/test_summary_text.py": _pin_test("cli.py").replace(
                        "NOT MEASURED", "NEVER WRITTEN").replace('passed "', 'nope')})
    repo.change("delfin/agent/cli.py", _CLI_AFTER)
    repo.change("delfin/agent/cli_bench.py", _BENCH)
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "pins the source text"), result.get("findings")


def test_a_pin_the_bundle_moved_along_with_the_text_is_clean(repo):
    """Control: the same move, and the test now reads the module that has it."""
    _pin_base(repo)
    repo.change("delfin/agent/cli.py", _CLI_AFTER)
    repo.change("delfin/agent/cli_bench.py", _BENCH)
    repo.change("tests/test_summary_text.py", _pin_test("cli_bench.py"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "pins the source text"), result.get("findings")


def test_a_pin_on_an_unchanged_line_is_clean(repo):
    """Control: the bundle edits the file but leaves the pinned text alone."""
    _pin_base(repo)
    repo.change("delfin/agent/cli.py", _CLI.replace("return 1", "return 2"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "pins the source text"), result.get("findings")


# -- 2. a scratch repository without a git identity ---------------------------

def _git_test(argv: str) -> str:
    return ("from __future__ import annotations\nimport subprocess\n\n"
            "def _git(*args, cwd):\n"
            f"    return subprocess.run([{argv}*args], cwd=str(cwd), check=True,\n"
            "                          capture_output=True, text=True)\n\n\n"
            "def test_a_repo_commits(tmp_path):\n"
            "    _git('init', '-q', cwd=tmp_path)\n"
            "    _git('commit', '-q', '--allow-empty', '-m', 'x', cwd=tmp_path)\n")


def test_a_test_repo_without_an_identity_is_refused(repo):
    """PR #1353: green on a host with a global identity, red on a CI runner."""
    repo.change("tests/test_scratch_repo.py", _git_test("'git', "))
    repo.commit()
    hit = _hits(_result(repo), "tests/test_scratch_repo.py:11 runs `git commit`")
    assert hit and "names no git identity" in hit[0], hit


def test_a_direct_commit_argv_is_read_too(repo):
    repo.change("tests/test_scratch_repo.py", (
        "import subprocess\n\n\ndef test_it(tmp_path):\n"
        "    subprocess.run(['git', 'commit', '-qm', 'x'], cwd=tmp_path)\n"))
    repo.commit()
    assert _hits(_result(repo), "tests/test_scratch_repo.py:5 runs `git commit`")


def test_a_test_repo_that_names_its_identity_is_clean(repo):
    """Control: the same helper with ``-c user.name= -c user.email=``."""
    repo.change("tests/test_scratch_repo.py", _git_test(
        "'git', '-c', 'user.name=t', '-c', 'user.email=t@t', "))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "runs `git commit`"), result.get("findings")


def test_a_commit_string_handed_to_a_gate_is_not_a_commit(repo):
    """Control: a command a test hands to a classifier is text, never run."""
    repo.change("tests/test_scratch_repo.py", (
        "def test_it():\n    cmd = ['git', 'commit', '-m', 'x']\n"
        "    assert 'git commit -m x' == ' '.join(cmd)\n"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "runs `git commit`"), result.get("findings")


def test_a_commit_given_its_own_environment_is_not_judged(repo):
    """Control: ``env=`` handed to git may carry the identity; not read here."""
    repo.change("tests/test_scratch_repo.py", (
        "import subprocess\nfrom delfin.mod import decide as child_env\n\n\n"
        "def test_it(tmp_path):\n"
        "    subprocess.run(['git', 'commit', '-qm', 'x'], cwd=tmp_path,\n"
        "                   env=child_env(tmp_path))\n"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "runs `git commit`"), result.get("findings")


def test_a_commit_beside_a_shared_test_helper_is_not_judged(repo):
    """Control: a helper imported from another test module may set it."""
    repo.change("tests/test_scratch_repo.py", (
        "import subprocess\nfrom test_old import BASE_HELPER  # noqa: F401\n\n\n"
        "def test_it(tmp_path):\n"
        "    subprocess.run(['git', 'commit', '-qm', 'x'], cwd=tmp_path)\n"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "runs `git commit`"), result.get("findings")


# -- 3. a new test file the base cannot import --------------------------------

def test_a_new_test_importing_a_module_the_base_lacks_is_a_note(repo):
    repo.change("delfin/newmod.py", "def f():\n    return 1\n")
    repo.change("tests/test_newmod.py", (
        "from delfin.newmod import f\n\n\ndef test_f():\n    assert f() == 1\n"))
    repo.commit()
    result = _result(repo)
    notes = [f for f in result["prechecks"] if f["cls"] == "base-import"]
    assert notes and notes[0]["file"] == "tests/test_newmod.py" \
        and notes[0]["blocking"] is False \
        and "except ImportError" in notes[0]["text"], result["prechecks"]
    assert not _hits(result, "imports delfin.newmod"), result.get("findings")


def test_a_new_name_in_an_old_module_is_a_note_too(repo):
    repo.change("delfin/mod.py", "VALUE = 1\n\n\ndef decide(value):\n    return value\n\n\n"
                                 "def fresh():\n    return 2\n")
    repo.change("tests/test_fresh.py", (
        "import pytest\nfrom delfin.mod import decide, fresh\n\n\n"
        "def test_fresh():\n    assert fresh() == 2\n"))
    repo.commit()
    notes = [f for f in _result(repo)["prechecks"] if f["cls"] == "base-import"]
    assert [(n["file"], n["line"]) for n in notes] == [("tests/test_fresh.py", 2)], notes
    assert "delfin.mod.fresh" in notes[0]["text"], notes


def test_a_guarded_import_of_a_new_module_is_clean(repo):
    """Control: the repository's guarded-import shape."""
    repo.change("delfin/newmod.py", "def f():\n    return 1\n")
    repo.change("tests/test_newmod.py", (
        "try:\n    from delfin.newmod import f\n"
        "except ImportError:  # a base tree has none\n    f = None\n\n\n"
        "def test_f():\n    assert f() == 1\n"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "which the base does not have"), result.get("findings")


def test_an_import_the_base_has_is_clean(repo):
    """Control: a new test of an existing module and name."""
    repo.change("tests/test_decide.py", (
        "from delfin.mod import decide\n\n\ndef test_d():\n    assert decide(1) == 1\n"))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not _hits(result, "which the base does not have"), result.get("findings")


# -- 4. a guarded path compared as text: a note, never blocking -----------------

_GUARD = ("PROTECTED = {'loops/goal.md'}\n\n\n"
          "def allowed(path):\n    return path not in PROTECTED\n")


def test_a_path_compared_as_text_is_a_note_not_a_finding(repo):
    repo.change("delfin/agent/__init__.py", "")
    repo.change("delfin/agent/guardx.py", _GUARD)
    repo.commit()
    result = _result(repo)
    notes = [f for f in result["prechecks"] if f["cls"] == "path-compare"]
    assert notes and notes[0]["file"] == "delfin/agent/guardx.py" \
        and notes[0]["line"] == 5 and notes[0]["blocking"] is False, result["prechecks"]
    assert not _hits(result, "compares 'path'"), result.get("findings")


def test_a_path_resolved_before_the_compare_is_no_note(repo):
    repo.change("delfin/agent/__init__.py", "")
    repo.change("delfin/agent/guardx.py", _GUARD.replace(
        "    return path not in", "    path = str(Path(path).resolve())\n    return path not in")
        .replace("PROTECTED =", "from pathlib import Path\nPROTECTED ="))
    repo.commit()
    result = _result(repo)
    _measured(result)
    assert not [f for f in result["prechecks"] if f["cls"] == "path-compare"]


# -- the wiring is fail-closed ------------------------------------------------

def test_a_precheck_that_raises_is_not_measured_not_clean(repo, monkeypatch):
    if prechecks is None:
        pytest.fail("no delfin.agent.swarm.prechecks on this tree")

    def broken(*a, **k):
        raise RuntimeError("git grep refused")
    monkeypatch.setattr(prechecks, "run", broken)
    repo.change("tests/test_decide.py", "def test_d():\n    assert True\n")
    repo.commit()
    result = _result(repo)
    assert any(w.startswith("prechecks: RuntimeError")
               for w in result["classes_not_measured"]), result
    assert _hits(result, "the review-class checks did NOT run: prechecks")
