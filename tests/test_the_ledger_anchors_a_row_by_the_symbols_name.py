"""A ledger row is anchored by its SYMBOL'S NAME, not by a line number.

The field case (measured 2026-12-08): ``tests/fixtures/unmounted_capabilities.txt``
rows carried ``file:line`` anchors, so every insertion above an anchored
definition broke the row. Five pull requests that day (#1099, #1007, #1123,
#1125 and one more) had to repair an anchor by hand, and the repair is pure
bookkeeping -- the capability had not moved, the file had grown.

The row now names the symbol and the file it lives in, and the ledger suite
resolves that name by AST. A line number is not read at all.

What this file pins, and the input that makes each fail:

* **a deleted symbol** fails the row (RED on the base: the base's parser
  reads the row's line and never notices the name is gone -- the line still
  resolves to *something*);
* **a renamed symbol** fails the row (same reason);
* **a symbol moved to another file** fails the row (the base's parser accepts
  the old line in the old file, where the name is still defined);
* **a line shift does NOT fail the row** -- the whole point. RED on the base,
  green after: on the base, inserting lines above the definition leaves the
  row pointing at an unrelated line;
* **the old ``path:line`` spelling is accepted**, its line ignored: a stale
  line neither passes nor fails the row. This is requirement 2, and it is
  what the ~15 branches opened before the change carry.

Every case drives the ledger suite ITSELF, copied verbatim into a planted
mini tree and run with real pytest -- not a re-implementation of its rules. A
test that restated the resolution would pass with the suite still broken.

The planted trees are stdlib-only and import no product module: the ledger
suite is stdlib-only by design (its ``delfin/`` shadows the real one there),
and a suite that needed the product installed would measure the host.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

#: The suite under test, copied -- never imported -- into each planted tree.
LEDGER_SUITE = "tests/test_the_unmounted_ledger_points_at_live_code.py"

#: A product module in the planted tree. ``anchored_symbol`` is its only
#: definition, and the ledger row names it.
MODULE = "delfin/agent/widget.py"

BASE_MODULE = '''\
"""Planted product module."""


def anchored_symbol():
    """The row under test anchors on this name."""
    return 1
'''

#: Three comment lines above the definition: the definition moves from line 4
#: to line 7, and the anchored name does not change. This is the field case.
SHIFTED_MODULE = '''\
"""Planted product module."""

# a comment line a later commit added
# and another
# and a third


def anchored_symbol():
    """The row under test anchors on this name."""
    return 1
'''

RENAMED_MODULE = BASE_MODULE.replace("anchored_symbol", "renamed_symbol")

#: The same definition, in a different file: the row's path no longer holds it.
MOVED_MODULE = '"""Planted product module."""\n'
OTHER_MODULE = BASE_MODULE


def _git(*args, cwd, env=None):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True,
                       text=True, env=env)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _plant(tmp_path: Path, module_text: str = BASE_MODULE, *,
           row: str = "test-only\tanchored_symbol\tdelfin/agent/widget.py",
           extra_modules: dict[str, str] | None = None,
           commit: bool = True) -> Path:
    """A mini repository holding the real ledger suite and one ledger row.

    ``row`` is written verbatim, so a caller chooses the spelling (with or
    without ``:<line>``) and the line number it names.
    """
    wt = tmp_path / "wt"
    (wt / "delfin" / "agent").mkdir(parents=True)
    (wt / "tests" / "fixtures").mkdir(parents=True)
    (wt / "delfin" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "__init__.py").write_text("")
    (wt / MODULE).write_text(module_text)
    for path, text in (extra_modules or {}).items():
        target = wt / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)
    (wt / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
        "# Planted ledger with the real row format.\n" + row + "\n")
    shutil.copyfile(ROOT / LEDGER_SUITE, wt / LEDGER_SUITE)
    if commit:
        # Identity for the planted commit, passed to the subprocess only.
        # Mutating os.environ here leaked HOME (a tmp_path pytest later
        # removes) into every later test of the same pytest process — the
        # red-only-when-merged interaction with main's
        # test_a_local_hit_names_no_home_directory (land duty, 2026-12-19).
        env = {
            **os.environ,
            "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "p@example.org",
            "GIT_COMMITTER_NAME": "person",
            "GIT_COMMITTER_EMAIL": "p@example.org",
            "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
            "HOME": str(tmp_path),
        }
        _git("init", "-q", "-b", "main", cwd=wt, env=env)
        subprocess.run(["git", "add", "-A"], cwd=wt, check=True,
                       capture_output=True, env=env)
        subprocess.run(["git", "-c", "user.email=p@example.org", "-c",
                        "user.name=p", "commit", "-qm", "planted"],
                       cwd=wt, check=True, capture_output=True, env=env)
    return wt


def _run_ledger_suite(wt: Path) -> subprocess.CompletedProcess:
    """The planted ledger suite, run for real, in its own tree.

    ``PYTHONPATH`` is cleared: the suite must resolve everything inside the
    planted tree, and an inherited path could make it read the real checkout's
    fixture instead -- which would measure this repository, not the plant.
    """
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider",
         LEDGER_SUITE],
        cwd=str(wt), capture_output=True, text=True, env=env, timeout=300)


def _ledger_module():
    """The real ledger suite, loaded from ``tests/`` by path.

    ``tests/`` is not an importable package, so there is no import statement
    to write; the pattern is the one
    ``tests/test_the_metrics_scan_agrees_with_the_ratchet.py`` uses. Reading
    its parsers instead of restating them keeps ONE reader of the fixture's
    columns in the repository.
    """
    import importlib.util
    path = ROOT / LEDGER_SUITE
    spec = importlib.util.spec_from_file_location("_the_ledger_suite_probe",
                                                 path)
    assert spec is not None and spec.loader is not None, path
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# -- the row resolves by name ---------------------------------------------------


def test_a_row_whose_symbol_exists_passes(tmp_path):
    """Control, green on BOTH sides: the planted tree is one the suite
    accepts, so the cases below fail for the reason each names rather than
    because the plant itself is broken.

    It asserts the ROW's own test passed by name, not a total: the ledger
    suite's other tests are about the tree, and a count would break the moment
    either gained a case. The row is planted with a line so that the base,
    which reads one, evaluates the same tree the branch evaluates.
    """
    r = _run_ledger_suite(_plant(
        tmp_path, row="test-only\tanchored_symbol\tdelfin/agent/widget.py:4"))
    assert r.returncode == 0, r.stdout + r.stderr
    assert ("test_a_row_anchor_lands_on_its_definition[anchored_symbol] "
            "PASSED") in r.stdout, r.stdout


def test_a_row_whose_symbol_was_deleted_fails(tmp_path):
    """A row must not survive the deletion of its capability.

    RED on the base, for the stated reason: the base's parser demands a line
    in the third column, so a name-anchored row stops it at collection with
    ``ValueError: invalid literal for int()`` -- measured -- and the output
    never names ``anchored_symbol``. The change makes the suite reach the row
    and refuse it BY NAME, which is what this asserts.
    """
    wt = _plant(tmp_path, '"""Planted product module."""\n')
    r = _run_ledger_suite(wt)
    assert r.returncode != 0, (
        "the row's symbol is gone and the suite passed: a deleted capability "
        "stays in the ledger as if it were still there\n" + r.stdout)
    assert "anchored_symbol" in r.stdout, (
        "the row was refused, but not for the missing symbol: the output does "
        "not name it\n" + r.stdout + r.stderr)


def test_a_row_whose_symbol_was_renamed_fails(tmp_path):
    """A rename leaves the row pointing at a name nothing defines.

    RED on the base for the same reason as the deletion case: the base cannot
    evaluate a name-anchored row at all, so it neither passes nor refuses it
    by name. GREEN after: the rename is seen and reported.
    """
    wt = _plant(tmp_path, RENAMED_MODULE)
    r = _run_ledger_suite(wt)
    assert r.returncode != 0, (
        "the symbol was renamed and the row still resolved\n" + r.stdout)
    assert "anchored_symbol" in r.stdout, (
        "the row was refused, but not for the renamed symbol\n"
        + r.stdout + r.stderr)


def test_a_row_whose_symbol_moved_to_another_file_fails(tmp_path):
    """The case the anchor exists for: the row names a file that no longer
    holds the symbol, and the definition is alive and well elsewhere.

    RED on the base for the same reason as the two cases above. GREEN after:
    the row is refused because THIS file does not define the name, which is
    the message that tells the next person to re-anchor it.
    """
    wt = _plant(tmp_path, MOVED_MODULE,
                extra_modules={"delfin/agent/elsewhere.py": OTHER_MODULE})
    r = _run_ledger_suite(wt)
    assert r.returncode != 0, (
        "the symbol moved to another file and the row still resolved\n"
        + r.stdout)
    assert "anchored_symbol" in r.stdout, (
        "the row was refused, but not for the moved symbol\n"
        + r.stdout + r.stderr)


# -- the line is not the anchor any more ----------------------------------------


def test_a_line_shift_does_not_break_the_row(tmp_path):
    """The whole point of the change, and RED on the base: three comment lines
    above the definition move it from line 4 to line 7, so a row anchored at
    ``:4`` points at an unrelated line and the base's suite fails. The new
    spelling names no line and passes."""
    wt = _plant(tmp_path, SHIFTED_MODULE)
    r = _run_ledger_suite(wt)
    assert r.returncode == 0, (
        "adding a line above a definition broke its ledger row again -- the "
        "defect this package exists to remove\n" + r.stdout + r.stderr)


def test_the_old_spelling_is_accepted_and_its_line_is_ignored(tmp_path):
    """Requirement 2: the ~15 branches opened before the change still write
    ``path:line``, and they must pass even when the line has gone stale.

    The row names line 1, where no definition is, and the symbol IS defined
    in that file. RED on the base, which requires the line to be the
    definition and so refuses the row; green after, because the line is not
    read. The control below shows the same stale spelling still fails for a
    symbol that is really gone -- acceptance is not indifference.
    """
    wt = _plant(tmp_path, BASE_MODULE,
                row="test-only\tanchored_symbol\tdelfin/agent/widget.py:1")
    r = _run_ledger_suite(wt)
    assert r.returncode == 0, (
        "a row in the pre-change spelling was refused; branches opened "
        "before the change carry that spelling\n" + r.stdout + r.stderr)


def test_the_old_spelling_still_fails_for_a_symbol_that_is_gone(tmp_path):
    """Control for the case above: accepting the old spelling must not turn
    the name check off. Failing input: a stale ``path:line`` row whose symbol
    no longer exists."""
    wt = _plant(tmp_path, '"""Planted product module."""\n',
                row="test-only\tanchored_symbol\tdelfin/agent/widget.py:1")
    r = _run_ledger_suite(wt)
    assert r.returncode != 0, (
        "a stale-line row passed for a symbol that does not exist\n"
        + r.stdout)
    assert "anchored_symbol" in r.stdout, r.stdout


# -- the real ledger ------------------------------------------------------------


def test_the_real_ledger_spells_no_line_anchor():
    """The migration is complete in this tree, not only on the rows the suite
    happens to check: every data row names a file and nothing else.

    RED on the base, where every data row carried ``:line`` (13 rows at the
    merge of 2026-12-19; 12 at the wave's base). On a plain base archive this
    case dies at the missing ``_raw_anchors``; on a base tree that ships the
    new parser it fails for the rows -- the tree-level proof is the mixture
    run. Deleting the line is the point of the package, so a row that kept
    one would leave the next person maintaining a number nobody reads. It
    reads the raw anchor through the ledger suite's own ``_raw_anchors``, so
    this file holds no second parser of the fixture's columns either.
    """
    stale = [name for name, where in _ledger_module()._raw_anchors()
             if ":" in where]
    assert not stale, (
        "these ledger rows still carry a line anchor: " + repr(stale))


def _census_module():
    """The reachability ratchet, loaded from ``tests/`` by path.

    ``tests/`` is not a package, so the same importlib route the ratchet's
    own reader uses.
    """
    import importlib.util
    path = ROOT / "tests" / "test_every_capability_has_a_caller.py"
    spec = importlib.util.spec_from_file_location("_the_census_probe", path)
    assert spec is not None and spec.loader is not None, path
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_row_parser_is_shared_rather_than_copied(tmp_path):
    """Requirement 4, at the layer that runs: the census does not split the
    ledger's columns itself.

    Failing input: ``test_every_capability_has_a_caller.py`` goes back to
    reading the fixture with its own ``line.split("\\t")``, which is how the
    format came to have two parsers that could disagree. The behavioural
    pair below is red for any second parser whatever its spelling: a copy
    that skips a malformed row does not raise as the ledger suite's does.
    """
    source = (ROOT / "tests" / "test_every_capability_has_a_caller.py"
              ).read_text()
    assert "_ledger_rows()" in source, (
        "the census no longer asks the ledger suite for its rows")
    assert 'line.split("\\t")' not in source, (
        "the census has grown its own copy of the ledger row parser again")
    # And the property itself, not only its spelling: the census's
    # ``_baseline`` must answer exactly what the ledger suite's parser
    # answers, on the real fixture and on a malformed one -- a second parser
    # written any other way disagrees on the malformed row (it skips it) or
    # cannot refuse it as ``_rows`` does.
    census = _census_module()
    ledger = _ledger_module()
    assert census._baseline() == {
        name: tier for tier, name, _ in ledger._rows()}, (
        "the census and the ledger suite parse the same fixture two ways")
    bad = tmp_path / "malformed_ledger.txt"
    bad.write_text("test-only\tonly_two_columns\n")
    saved = census.BASELINE
    census.BASELINE = bad
    try:
        with pytest.raises(ValueError, match="only_two_columns"):
            census._baseline()
    finally:
        census.BASELINE = saved


#: A module-level ``NAME = ...`` binding. The row may anchor on it, and the
#: resolver must answer with the BINDING's line: a set of line numbers cannot
#: hold the name itself. Found by a real run, not by the base suite: no ledger
#: row binds an ``Assign`` today, so the defect was latent.
ASSIGNED_MODULE = '''\
"""Planted product module."""


ASSIGNED_SYMBOL = 1


def other_symbol():
    return 1
'''


def test_a_row_anchored_on_a_module_level_assign_passes(tmp_path):
    """RED on the base, and the defect a real run reported: ``_definition_lines``
    put ``t.id`` -- the NAME as a string -- into a set of LINE NUMBERS, so this
    row failed at any line, however correct the anchor was.

    The anchor here is right and the row must pass. The control below shows the
    fix is not indifference: the same shape with the symbol gone still fails.
    """
    # The old spelling on purpose: the base parses ``path:line``, so what fails
    # there is the RESOLVER and nothing else. A line-free row would fail on the
    # base one step earlier, at parsing, and would measure the spelling change
    # instead of this defect.
    wt = _plant(tmp_path, ASSIGNED_MODULE,
                row="test-only\tASSIGNED_SYMBOL\tdelfin/agent/widget.py:4")
    r = _run_ledger_suite(wt)
    assert r.returncode == 0, (
        "a row anchored on a module-level assignment was refused even though "
        "the name is bound in that file -- the resolver answers with the name "
        "instead of its line\n" + r.stdout + r.stderr)


def test_definition_lines_answers_the_assignments_line_not_its_name(tmp_path):
    """Pin the ``Assign`` branch at the resolver itself: ``_definition_lines``
    returns LINE NUMBERS, so a module-level assignment contributes its own
    ``node.lineno`` (4 here), never ``t.id`` -- the bound name as a string.

    RED when ``found.update(t.id ...)`` is restored on a HEAD copy: the set
    then holds 'ASSIGNED_SYMBOL' and does not contain 4.
    """
    mod = tmp_path / "assigned_module.py"
    mod.write_text(ASSIGNED_MODULE)
    got = _ledger_module()._definition_lines(mod, "ASSIGNED_SYMBOL")
    assert got == {4}, (
        "expected the assignment's own line (4), got " + repr(got))


def test_a_malformed_row_is_refused_rather_than_skipped(tmp_path):
    """The fail-closed guard in ``_rows``: a row that does not have three
    tab-separated columns raises instead of silently dropping a name.

    Failing input: a 2-column row; a parser that skips it runs the planted
    suite green with the name gone from the ledger. The error names the row
    and the column count -- the branch's guard message; the base has no
    such guard (its unpack fails without naming the row).
    """
    wt = _plant(tmp_path, BASE_MODULE, row="test-only\tonly_two_columns")
    r = _run_ledger_suite(wt)
    out = r.stdout + r.stderr
    assert r.returncode != 0, (
        "a malformed ledger row was silently skipped: the suite passed\n"
        + out)
    assert "only_two_columns" in out, out
    assert "tab-separated column" in out, out


def test_a_row_anchored_on_a_module_level_assign_still_fails_when_gone(tmp_path):
    """The control: acceptance of an ``Assign`` anchor is not acceptance of any
    row. The symbol is absent from the module, so the row must fail."""
    wt = _plant(tmp_path, OTHER_MODULE,
                row="test-only\tASSIGNED_SYMBOL\tdelfin/agent/widget.py")
    r = _run_ledger_suite(wt)
    assert r.returncode != 0, (
        "a row naming a symbol this module does not bind passed\n"
        + r.stdout + r.stderr)
