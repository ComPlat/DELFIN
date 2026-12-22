"""The land serve path runs the final-tier self-review before it finals.

The package lsr claim: a bundle the land duty would otherwise call clean is
resumed with the final-tier findings too -- an uncalled definition the bundle
adds, a revert no added test notices, and the catalogue floor confirming the
reachability suite is selected. The entry point under test is the STAGE's
serve path (``stages._land_test_served``), the one the duty's record reaches;
a test that called ``selfreview.serve_findings`` alone would only measure
that the function exists.

RED ON ORIGIN/MAIN, AS A FINISHED RUN: ``selfreview`` does not exist there,
so the import below is guarded and every test that needs the module raises
AssertionError naming the reason -- the suite then finishes (exit 1, red),
never a collection error (exit 4), which is a report, not a verdict.

The bundle-fixture tests build a real git repository (tmp_path) and run the
real diff/AST machinery over it, so each assertion pins the exact value a
mutant of the decisive lines would flip: the dead-code scan's path filter,
whole-new-file handling, the class and constant emit, the own-file
exclusion, the bare-name and dotted-attribute reference rules, the
unparseable-source word fallback, and the truncation flag's line.
"""
from pathlib import Path
import subprocess

try:
    from delfin.agent.swarm import selfreview
except ImportError:  # origin/main: the module does not exist there yet
    selfreview = None

from delfin.agent import pre_pr_check


RED_REASON = (
    "RED on origin/main: delfin/agent/swarm/selfreview.py does not exist "
    "there -- the land serve path cannot answer the final-tier question "
    "(no serve_findings, no dead-code scan, no catalogue floor, no revert "
    "gate). The duty's findings alone resume the lander; the four measured "
    "final-tier defect classes stay unanswered.")


def _require_selfreview():
    """Fail the test (a finished red run) when the module is absent."""
    if selfreview is None:
        raise AssertionError(RED_REASON)
    return selfreview


def _run_git(repo, *args):
    r = subprocess.run(["git", "-C", str(repo), *args],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _bundle_repo(tmp_path, base_files, bundle_files):
    """A real git repository: ``base_files`` committed, then ``bundle_files``.

    Returns ``(repo_path, base_sha)`` -- the bundle is the tip, the base is
    the commit before it, exactly the shape ``changed_delfin_names`` diffs.
    """
    repo = tmp_path / "bundle"
    repo.mkdir()
    _run_git(repo, "init", "-q")
    _run_git(repo, "config", "user.email", "fixture@example.invalid")
    _run_git(repo, "config", "user.name", "fixture")
    for rel, content in base_files.items():
        p = repo / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
    for rel in base_files:
        _run_git(repo, "add", rel)
    _run_git(repo, "commit", "-q", "-m", "base")
    base_sha = _run_git(repo, "rev-parse", "HEAD").strip()
    for rel, content in bundle_files.items():
        p = repo / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
    for rel in bundle_files:
        _run_git(repo, "add", rel)
    _run_git(repo, "commit", "-q", "-m", "bundle")
    return repo, base_sha


ORPHAN_SRC = '''"""A module the bundle adds whole: every definition is new."""


def lone_func():
    return 1


def helper():
    # A same-file caller does NOT save lone_func (the scan is over the
    # other modules only) -- and a def's own lines are excluded so a
    # self-reference cannot save a definition either.
    return lone_func() + 1


def attr_only():
    return 2


def self_only():
    return self_only()


class LoneClass:
    def method(self):
        return 3


LONE_CONST = {"a": 1}
'''

CALLER_SRC = '''"""References two of orphan.py's definitions from another module."""


def call_helper():
    # bare-name reference: helper is reachable in the product
    return helper()


def call_attr(x):
    # dotted-attribute reference: attr_only is reachable too
    return x.attr_only()
'''

STRAY_SRC = '''def stray():
    return 4
'''

BROKEN_SRC = "def broken(:\n    return lone_func\n"

BASE_FILES = {"delfin/pkg_base.py": "def existing():\n    return 0\n"}
BUNDLE_FILES = {
    "delfin/orphan.py": ORPHAN_SRC,
    "delfin/caller.py": CALLER_SRC,
    "docs/notproduct.py": STRAY_SRC,
}

MOD_BASE_FILES = {
    "delfin/pkg_base.py": "def existing():\n    return 0\n\n\n"
                          "def untouched():\n    return 7\n",
}

MOD_BUNDLE_FILES = {
    "delfin/pkg_base.py":
        "def existing():\n    return 0\n\n\n"
        "def untouched():\n    return 7\n\n\n"
        "def later_added():\n    return 8\n",
}


def test_bundle_defs_get_exact_findings(tmp_path):
    """The dead-code scan answers EXACTLY, per decisive branch.

    Red on origin/main (guard above). Kills the mutants of the scan's
    branches: the delfin-path filter, the whole-new-file keep, the class
    emit, the constant emit, the own-file exclusion, and the bare-name /
    dotted-attribute reference rules -- each assertion names the exact
    definition the finding must carry, so flipping the branch fails it.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, BASE_FILES, BUNDLE_FILES)
    uncalled = sr.uncalled_definitions(repo, base, "HEAD")
    by_name = {d["name"]: d for d in uncalled}

    # whole-new file: every definition of orphan.py is emitted, and each
    # carries its exact kind (mutants that skip the class, the constant,
    # or the whole-file keep change this list). helper and attr_only are
    # NOT in this list: caller.py references them, so they are reachable
    # and get no finding (asserted below).
    for name, kind in [("lone_func", "function"),
                       ("self_only", "function"),
                       ("LoneClass", "class"), ("method", "method"),
                       ("LONE_CONST", "constant"),
                       ("call_helper", "function"),
                       ("call_attr", "function")]:
        got = by_name.get(name)
        assert got is not None, f"{name} missing from {sorted(by_name)}"
        assert got["kind"] == kind, (name, got)
        assert got["added"] is True, got
        assert got["file"].endswith("orphan.py") or got["file"].endswith("caller.py"), got
        assert got["line"] > 0, got

    # the delfin-path filter: a definition outside delfin/ is never scanned.
    assert "stray" not in by_name, sorted(by_name)

    # the reference rules: helper (bare Name from caller.py) and attr_only
    # (dotted Attribute from caller.py) are reachable -- NO finding.
    assert "helper" not in by_name, sorted(by_name)
    assert "attr_only" not in by_name, sorted(by_name)

    # the own-file exclusion: self_only's reference is its own def line,
    # which does not count -- the finding stands.
    assert "self_only" in by_name, sorted(by_name)

    # the finding lines the lander acts on, exact shape per definition.
    result = {"uncalled": uncalled, "uncalled_measured": True,
              "reverts_measured": True, "catalogue_selected": True,
              "added_tests": ["tests/x.py::test_y"]}
    lines = sr.finding_lines(result)
    assert any(ln.startswith("no caller in delfin/: LoneClass delfin/orphan.py:")
               for ln in lines), lines
    assert any(ln.startswith("no caller in delfin/: LONE_CONST delfin/orphan.py:")
               for ln in lines), lines
    assert not any(ln.startswith("no caller in delfin/: helper ")
                   for ln in lines), lines
    assert not any(ln.startswith("no caller in delfin/: attr_only ")
                   for ln in lines), lines


def test_def_line_skip_distinguishes_self_reference_from_caller(tmp_path):
    """Kills the negate_condition mutant at selfreview.py:261.

    ``def_lines(p, name)`` returns the definition's own line numbers so
    ``referenced`` can exclude them; the guard ``if t is None: return
    set()`` separates the parseable path from the unparseable one.
    Negating that guard empties ``skip`` for a parseable module -- the
    def's own lines then count as references.

    The fixture flips exactly that branch: ``delfin/dup.py`` DEFINES
    ``lone_func`` again and self-references inside its own def. With the
    skip working, that self-reference is excluded and ``lone_func``'s
    finding STANDS; under the mutant the self-reference counts as a
    caller and the finding disappears. Red on origin/main (guard above).
    """
    sr = _require_selfreview()
    dup_src = ('def lone_func():\n'
               '    return lone_func() + 1\n')
    repo, base = _bundle_repo(tmp_path, BASE_FILES, BUNDLE_FILES)
    sources = {"delfin/orphan.py": ORPHAN_SRC,
               "delfin/caller.py": CALLER_SRC,
               "delfin/dup.py": dup_src}
    uncalled = sr.uncalled_definitions(repo, base, "HEAD", sources=sources)
    by_name = {d["name"]: d for d in uncalled}
    # the exact branch the mutant flips: the skip keeps lone_func's
    # finding despite dup.py's self-reference.
    assert "lone_func" in by_name, sorted(by_name)
    assert by_name["lone_func"]["file"].endswith("orphan.py")
    assert "helper" not in by_name, sorted(by_name)
    assert "attr_only" not in by_name, sorted(by_name)
    assert "LoneClass" in by_name, sorted(by_name)
    assert "LONE_CONST" in by_name, sorted(by_name)


def test_modified_file_reports_only_added_line_spans(tmp_path):
    """Kills the negate_condition mutant at selfreview.py:180.

    ``keep()`` in ``changed_delfin_names`` guards the whole-new-file
    branch: ``if path in whole``. Negating it reports EVERY definition of
    a modified ``delfin/*.py`` -- even one the diff never touches -- so
    the scan would name pre-existing product code as the bundle's change.

    The fixture MODIFIES ``delfin/pkg_base.py`` (the bundle appends
    ``later_added`` beside the existing ``existing`` and ``untouched``).
    Exactly two assertions pin the branch: ``untouched`` (its def span
    carries no added line) must get NO finding, ``later_added`` (the diff
    adds its def line) must get one. Under the mutant both flip: the
    scan reports ``untouched`` too. Red on origin/main (guard above).
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, MOD_BASE_FILES, MOD_BUNDLE_FILES)
    names = sr.changed_delfin_names(repo, base, "HEAD")
    by_name = {d["name"]: d for d in names}
    # the exact branch the mutant flips: the modified file is NOT whole,
    # so only the definition whose span the diff adds is reported.
    assert "untouched" not in by_name, sorted(by_name)
    assert "later_added" in by_name, sorted(by_name)
    assert by_name["later_added"]["file"].endswith("pkg_base.py")
    assert by_name["later_added"]["line"] > 0


def test_unparseable_module_is_scanned_as_words(tmp_path):
    """A module whose source does not parse still counts as a reference.

    Red on origin/main (guard above). ``delfin/broken.py`` mentions
    ``lone_func`` as a bare word; the word fallback must reach it, so
    ``lone_func`` is reachable and NO dead-code finding stands for it. A
    mutant that breaks the unparseable-tree guard or the def-line filter
    crashes here or flips the answer -- either way this test fails.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, BASE_FILES, BUNDLE_FILES)
    sources = {"delfin/orphan.py": ORPHAN_SRC,
               "delfin/caller.py": CALLER_SRC,
               "delfin/broken.py": BROKEN_SRC}
    uncalled = sr.uncalled_definitions(repo, base, "HEAD", sources=sources)
    by_name = {d["name"]: d for d in uncalled}
    assert "lone_func" not in by_name, sorted(by_name)
    # the other fixtures keep their verdicts: still exact, still fail-closed.
    assert "LoneClass" in by_name, sorted(by_name)


def test_reverts_truncated_flag_line_is_exact():
    """The truncation finding carries the exact budget number, or silence.

    Red on origin/main (guard above). Asserting both directions of the flag
    is what kills a negated condition: the line must appear with the
    measured count when the flag is True and be ABSENT when it is False.
    """
    sr = _require_selfreview()
    truncated = {"uncalled_measured": True, "reverts_measured": True,
                 "catalogue_selected": True, "reverts_truncated": True,
                 "reverts_applied": 2}
    lines = sr.finding_lines(truncated)
    assert any("ran out of budget after 2 revert(s)" in ln for ln in lines), lines
    clean = dict(truncated, reverts_truncated=False)
    assert not any("ran out of budget" in ln
                    for ln in sr.finding_lines(clean)), lines


def test_uncalled_definition_is_a_serve_finding(tmp_path):
    """A bundle adding an uncalled delfin/ function gets the finding.

    Drives the real scanner against a fixture repository (the same shape
    ``uncalled_definitions`` diffs on a real bundle), so the run is fast
    enough to finish inside the duty's per-mutant budget on a loaded host.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, BASE_FILES, BUNDLE_FILES)
    names = sr.changed_delfin_names(repo, base, "HEAD")
    uncalled = sr.uncalled_definitions(repo, base, "HEAD")
    assert isinstance(names, list) and isinstance(uncalled, list)
    # lone_func has no caller in any other module: the serve finding names
    # it, with a real file and line.
    assert any(d["name"] == "lone_func" and d["line"] > 0 for d in uncalled), uncalled
    for d in uncalled:
        assert d["file"] and d["line"] > 0, d


def test_catalogue_suite_is_on_the_floor():
    """The advertised-but-unread check rides the invariant floor."""
    sr = _require_selfreview()
    assert "tests/test_a_tool_reaches_the_function_behind_it.py" in pre_pr_check.INVARIANT_SUITES
    assert sr.CATALOGUE_REACHABILITY in sr.pre_floor()


def test_findings_fail_closed_when_flags_missing():
    """A result whose measured flags are absent is refused, never clean."""
    sr = _require_selfreview()
    lines = sr.finding_lines({})
    assert any("NOT measured" in ln for ln in lines), lines
    assert any("dead-code" in ln for ln in lines), lines
    assert any("revert check did not run" in ln for ln in lines), lines
    assert any("catalogue reachability suite" in ln for ln in lines), lines


def test_stage_serve_path_reaches_serve_findings():
    """The stage's serve path calls serve_findings: a caller, not a mention.

    The call is two hops since the budget extraction: ``_land_test_served``
    calls ``selfreview.duty_findings`` (one line, stages.py's size row),
    and ``duty_findings`` calls ``serve_findings``. Both hops asserted: a
    mention of either name without the call would fail here.
    """
    sr = _require_selfreview()
    import delfin.agent.swarm.stages as stages
    assert getattr(stages, "selfreview", None) is sr
    src = Path(stages.__file__).read_text()
    assert "selfreview.duty_findings" in src
    serve_src = src.split("def _land_test_served", 1)[1]
    assert "selfreview.duty_findings" in serve_src.split("def ", 1)[0]
    sr_src = Path(sr.__file__).read_text()
    assert "serve_findings(wt" in sr_src.split("def duty_findings", 1)[1].split("def ", 1)[0]


def test_floor_is_a_tuple_of_suite_names():
    """RED on origin/main: the floor there lacks the catalogue suite.

    The bundle's class-3 wiring adds
    ``tests/test_a_tool_reaches_the_function_behind_it.py`` to
    ``pre_pr_check.INVARIANT_SUITES``; origin/main's hand-kept tuple does
    not carry it, so this assertion fails there -- that is the change,
    measured.
    """
    sr = _require_selfreview()
    assert "tests/test_a_tool_reaches_the_function_behind_it.py" \
        in pre_pr_check.INVARIANT_SUITES
    assert sr.CATALOGUE_REACHABILITY in sr.pre_floor()


CHANGED_BASE = {
    "delfin/changed.py": (
        "def existing():\n"
        "    return 0\n"
        "\n"
        "\n"
        "def untouched():\n"
        "    return 1\n"),
    "tests/test_base.py": "def test_base():\n    assert True\n",
}

CHANGED_BUNDLE = {
    "delfin/changed.py": (
        "def existing():\n"
        "    return 0\n"
        "\n"
        "\n"
        "def touched_new():\n"
        "    return 2\n"
        "\n"
        "\n"
        "def untouched():\n"
        "    return 1\n"),
    "tests/test_base.py": "def test_base():\n    assert True\n",
    # An added test so the revert gate has something to judge: with a hunk
    # and an added test present, the zero budget in the old serve_findings
    # call reached the ``left() <= 0`` branch and set reverts_truncated.
    "tests/test_new.py": "def test_new():\n    assert True\n",
}


def test_serve_findings_reports_no_revert_line_without_a_cage(tmp_path):
    """The serve path is classes (1) and (3) only -- never a class-2 line.

    RED before the fix: ``serve_findings`` passed the class-2 gate a zero
    budget, so a changed delfin file produced a permanent "the revert check
    ran out of budget ... NOT measured" line beside the class-1 finding on
    every serve. The pure-read path has no cage and must say nothing about
    class (2); the class-1 finding and the class-3 confirmation are still
    reported.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, CHANGED_BASE, CHANGED_BUNDLE)
    lines = sr.serve_findings(repo, base)
    assert any("no caller in delfin/: touched_new" in ln for ln in lines), lines
    assert not any("revert" in ln for ln in lines), lines


def test_a_class_that_raises_keeps_the_other_classes_findings(tmp_path,
                                                     monkeypatch):
    """One class raising never discards the classes that already answered.

    RED before the fix: the class-3 confirmation read ``pre_floor()``
    unguarded, so a raise there escaped ``serve_findings`` and the stage's
    single catch replaced every class finding with one line. Each class now
    fills its own fail-closed flag, and the class-1 finding survives.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, CHANGED_BASE, CHANGED_BUNDLE)

    def boom():
        raise RuntimeError("floor unreadable")

    monkeypatch.setattr(sr, "pre_floor", boom)
    lines = sr.serve_findings(repo, base)
    assert any("no caller in delfin/: touched_new" in ln for ln in lines), lines
    assert any("catalogue reachability suite was not on the floor" in ln
               for ln in lines), lines


def test_changed_file_span_selects_only_the_touched_definition(tmp_path):
    """A CHANGED delfin file uses the added-line span, not the whole-file rule.

    RED on origin/main (guard above). The fixture changes ``delfin/changed.py``
    instead of adding a whole new one, so ``path in whole`` is False and
    ``keep()``'s span branch decides: the inserted ``touched_new`` overlaps
    the added lines and is reported with ``added`` False; ``untouched`` sits
    outside the span and is not reported.
    """
    sr = _require_selfreview()
    repo, base = _bundle_repo(tmp_path, CHANGED_BASE, CHANGED_BUNDLE)
    names = sr.changed_delfin_names(repo, base, "HEAD")
    by_name = {d["name"]: d for d in names}
    assert set(by_name) == {"touched_new"}, sorted(by_name)
    assert by_name["touched_new"]["added"] is False, by_name["touched_new"]
    assert by_name["touched_new"]["file"].endswith("changed.py")
