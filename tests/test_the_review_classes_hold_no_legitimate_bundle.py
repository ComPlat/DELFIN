"""A check the reviews could not act on does not hold a legitimate bundle.

Three of the land stage's review classes reported things no author could fix,
and the last six merged bundles show it: five of the six were held.  Each test
here names one shape that was a false positive and the bundle it held, and each
is written so it FAILS on the tree before the rework for the reason it states.

The population each number was measured on, so a later reader can re-derive it:
the first-parent diffs (``<merge>^1...<merge>``) of the six merges on main's
first-parent line ending at #1113, read out of the repository's object database
by ``landcheck`` itself -- not by grepping a checkout of those files, which is a
different question (what the tree looks like now, not what the bundle shipped).
"""

from __future__ import annotations

import ast
import subprocess

from delfin.agent.swarm import landcheck

#: The six merges, newest first, as ``(label, merge commit)``.
BUNDLES = (
    ("#1113", "826af3479f54ade45e5577e6e27b2dabc39a2a18"),
    ("#1095", "fefe11aeb52b19b6ddac96bd96da17ece690532c"),
    ("#1093", "dbf6cfcd4adf23f1df8c349f405f5a9630d2759e"),
    ("#1089", "bbb8f58711a3983cba2e0ee1ba1e4e71ca45a7cd"),
    ("#1088", "3d23066c7648208d907413150351a71a7d034ab1"),
    ("#1087", "fc65181e00017187ff6beac1d4a147a0b32bf02c"),
)


def _repo():
    """A checkout that can read every one of those commits.

    ``landcheck`` resolves revisions through git in a worktree, and the merges
    are ancestors of the branch under test, so THIS repository can name them.
    No temporary tree is involved: the files are read out of the object
    database at those commits, never from the working tree.
    """
    import pathlib

    return pathlib.Path(__file__).resolve().parents[1]


def _first_parent(repo, merge: str) -> str:
    """The commit the bundle was merged INTO -- what it is a diff against."""
    return f"{merge}^1"


def _has_commit(repo, rev: str) -> bool:
    r = subprocess.run(["git", "cat-file", "-e", f"{rev}^{{commit}}"],
                       cwd=repo, capture_output=True)
    return r.returncode == 0


def _bundles(repo):
    """The bundles this repository can actually read, with a message when none.

    A CI checkout has this history; a shallow one may not.  Skipping is refused
    by the repo's own rule, so a history that cannot name these commits is a
    failure HERE rather than a green test that measured nothing.
    """
    got = [(label, merge) for label, merge in BUNDLES if _has_commit(repo, merge)]
    assert got, ("none of the six measured merges is in this repository's history; "
                 "the population this file measures cannot be read")
    return got


def test_a_test_module_is_never_the_bundles_evidence():
    """`tests/*.py` is code.  A name like "..._result.py" is not a shipped verdict.

    RED before the rework: EVIDENCE_DIRS included ``tests/`` and every ``.py``
    under it was matched against VERDICT_NAME, so #1113, #1088 and #1087 were
    each held for shipping
    ``tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py`` -- a
    TEST.  The failure message names the bundle and the file.
    """
    repo = _repo()
    held = []
    for label, merge in _bundles(repo):
        base = _first_parent(repo, merge)
        for f in landcheck.evidence_files(repo, base, merge):
            if f["file"].endswith(".py"):
                held.append(f"{label}: {f['file']}")
    assert not held, (
        "a test module was reported as the bundle's own evidence: "
        + "; ".join(held))


def test_a_structural_scanner_is_not_an_uncalled_test():
    """A repo-wide scanner reads the tree; it has no product call to make.

    RED before the rework: the no-caller class held #1113 for three files that
    import ZERO delfin modules (the README package tree, the marker taxonomy, an
    end-to-end honeytoken case).  Every one is a legitimate shape the lander
    already RUNS through land.INVARIANT_SUITES, so a finding here is an author
    being asked to fix working code.
    """
    repo = _repo()
    held = []
    for label, merge in _bundles(repo):
        base = _first_parent(repo, merge)
        for f in landcheck.product_untouched_tests(repo, base, merge):
            if f["kind"] != "no-caller":
                continue
            tree = ast.parse(landcheck._show(repo, merge, f["file"]))
            imports = landcheck._imported_modules(tree)
            if not any(m.startswith("delfin") for m in imports):
                held.append(f"{label}: {f['file']} (imports no delfin module)")
    assert not held, (
        "a tree-reading scanner was reported as an uncalled test: "
        + "; ".join(held))


def test_no_fail_open_copy_disagrees_with_the_repos_ratchet():
    """The rule has ONE home: the ratchet in tests/, which the lander RUNS.

    RED before the rework: ``landcheck.fail_open_handlers`` was a second
    definition of fail-open, and the weaker one -- it read whole modules rather
    than added lines and reported 347 handlers on #1089 that the bundle never
    touched.  This asserts the copy is gone and the ratchet is wired, which is
    the only arrangement in which the two cannot disagree.
    """
    assert not hasattr(landcheck, "fail_open_handlers"), (
        "a second fail-open definition is back in the land stage; the rule "
        "lives in tests/test_no_silent_fail_open_in_a_security_module.py")
    from delfin.agent.swarm import land

    assert ("tests/test_no_silent_fail_open_in_a_security_module.py"
            in land.INVARIANT_SUITES), (
        "the fail-open ratchet is not in INVARIANT_SUITES, so the duty does not "
        "run it and nothing measures fail-open on a bundle at all")


def test_a_pin_is_code_and_a_docstring_is_not_a_pin():
    """Prose that mentions ``tmp_path`` must not silence a host read.

    RED before the rework: ``_pinned`` searched ``ast.unparse(tree)``, which
    includes docstrings, so this exact file -- a docstring naming the fixture,
    and a real read of the host in the body -- reported nothing.  The control is
    the same body with a real pin, which must still be silent.
    """
    silent_docstring = ast.parse(
        '"""This test uses tmp_path, honestly it does."""\n'
        "import os\n\n\n"
        "def test_loads():\n"
        "    assert os.getloadavg()\n")
    assert not landcheck._pinned(silent_docstring), (
        "a docstring was read as a fixture pin: the real host read in the body "
        "is then reported by nobody")

    real_pin = ast.parse(
        "import os\n\n\n"
        "def test_loads(monkeypatch):\n"
        "    monkeypatch.setattr(os, 'getloadavg', lambda: (0.0, 0.0, 0.0))\n"
        "    assert os.getloadavg()\n")
    assert landcheck._pinned(real_pin), (
        "a real monkeypatch pin was not recognised, so a correctly written test "
        "would be reported")


def _tiny_repo(root, files):
    """A repository holding ``files``, committed; returns it and a commit fn.

    Self-contained: nothing here reads DELFIN's own history or the host, so the
    two tests below assert the same thing on any machine.
    """
    import pathlib
    import subprocess as sp

    d = pathlib.Path(root)
    d.mkdir(parents=True, exist_ok=True)

    def git(*args):
        return sp.run(["git", *args], cwd=d, capture_output=True, text=True,
                      check=True)

    git("init", "-q", "-b", "main")
    git("config", "user.email", "author@example.invalid")
    git("config", "user.name", "author")
    _write_all(d, files)
    git("add", "-A")
    git("commit", "-qm", "base")
    base = git("rev-parse", "HEAD").stdout.strip()
    return d, git, base


def _write_all(d, files):
    for rel, text in files.items():
        p = d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)


def test_a_deleted_test_file_is_not_an_unreadable_tree(tmp_path):
    """A bundle that deletes a test still has its surviving tests measured.

    RED before the rework: ``added_tests`` caught ``RuntimeError`` from
    ``_show`` and dropped the file, so a deletion and a genuinely unreadable
    tree were the same event.  The deleted file is now skipped BY NAME
    (``_deleted_paths``) and the test the bundle ADDS is still returned.
    """
    d, git, base = _tiny_repo(tmp_path / "r", {
        "delfin/x.py": "def f():\n    return 1\n",
        "tests/test_a.py": "def test_one():\n    assert 1\n",
    })
    (d / "tests" / "test_a.py").unlink()
    _write_all(d, {"tests/test_b.py": "def test_two():\n    assert 2\n"})
    git("add", "-A")
    git("commit", "-qm", "bundle")

    assert landcheck._deleted_paths(d, base, "HEAD") == frozenset({"tests/test_a.py"})
    assert landcheck.added_tests(d, base, "HEAD") == ["tests/test_b.py::test_two"], (
        "the surviving added test is the measurement; a deleted file must not "
        "take it down with it")


#: All five spellings of the same act, as a test OUTSIDE the bundle would
#: carry them.  Kept in one string so both tests below use the same corpus.
_SPELLED_ELSEWHERE = (
    "def test_spellings():\n"
    "    alias()                          # alias\n"
    "    run_bash_dash_c()                # bash -c\n"
    "    quote('a b')                     # quoting\n"
    "    startswith('/usr/bin/')          # path prefix\n"
    "    env_wrap()                       # env/exec\n"
)


def test_the_spelling_corpus_is_the_bundles_own_tests(tmp_path):
    """Spellings in a test the bundle did NOT touch do not guard its new rule.

    RED before the rework: the corpus was every ``tests/*.py`` in the
    repository, so the pre-existing file below supplied all five spellings and
    ``len(have) < 3`` never fired -- the class reported nothing for a bundle
    whose own tests spell the act zero ways.  Measured on the real repository:
    that corpus is 28,455,331 bytes with 5 of 5 spellings present, so the class
    could not fire there either.

    The control is the same bundle with the spellings moved INTO its own test,
    which must stay silent.
    """
    rule = ("import re\n"
            "_DENY = re.compile(r'^purge --force')\n\n\n"
            "def allowed(cmd):\n"
            "    return not _DENY.search(cmd)\n")

    # The bundle does NOT touch tests/test_a.py; it already carries the spellings.
    d, git, base = _tiny_repo(tmp_path / "r", {
        "delfin/x.py": "def f():\n    return 1\n",
        "tests/test_a.py": _SPELLED_ELSEWHERE,
    })
    _write_all(d, {"delfin/x.py": rule,
                   "tests/test_b.py": "def test_two():\n    assert 2\n"})
    git("add", "-A")
    git("commit", "-qm", "bundle")

    found = landcheck.text_only_decisions(d, base, "HEAD")
    assert found, ("spellings in a test the bundle never touched were counted as "
                   "guarding the rule it added: the corpus is not bundle-scoped")
    assert all(f["kind"] == "text-only" for f in found)
    assert found[0]["missing"], "the finding names no missing spelling to ask for"

    # Control: the same rule, but the spellings ship in the bundle's own test.
    d2, git2, base2 = _tiny_repo(tmp_path / "c", {
        "delfin/x.py": "def f():\n    return 1\n",
        "tests/test_a.py": "def test_one():\n    assert 1\n",
    })
    _write_all(d2, {"delfin/x.py": rule, "tests/test_b.py": _SPELLED_ELSEWHERE})
    git2("add", "-A")
    git2("commit", "-qm", "bundle")
    assert not landcheck.text_only_decisions(d2, base2, "HEAD"), (
        "a rule whose own bundle spells the act five ways was still reported")
