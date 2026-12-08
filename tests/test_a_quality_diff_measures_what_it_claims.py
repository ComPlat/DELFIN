"""The quality report's own leaks, revisions and "not measured" answers.

A review reproduced each of these against the report as first written; each
test below is one of those findings, driven through the PRODUCT entry point
(``cli.main`` for the command, ``land.main`` for the attachment) so what is
proven is that the command does it, not that a helper exists.

The fixture is a git repository that IS the population the scan is defined
on: its ``delfin/agent`` tree carries more module-level callables than
``commit_metrics._MIN_DEFINITIONS``, planted around the few names a test
asserts. A fixture smaller than that floor is refused by the instrument --
that is its own finding, tested separately at the bottom.

Red on the branch as the review found it, green after the fix:

1. ``test_a_diff_leaves_no_temp_tree_behind`` -- ``export_rev`` used
   ``mkdtemp`` and never removed it; one diff left two 118 MB trees in the
   shared temp directory, and the lander runs a diff after every push.
2. ``test_the_bench_half_finds_rounds_behind_symbolic_revisions`` and
   ``test_a_hex_looking_branch_name_does_not_match_another_round`` --
   symbolic revisions reached ``compare_quality`` unresolved, whose round
   matching is by commit PREFIX.
3. ``test_a_tree_the_scan_cannot_read_is_not_a_clean_diff`` -- a repository
   with no ``delfin/agent`` printed a zero diff and exited 0.
4. ``test_the_diff_compares_against_the_merge_base`` -- the base TIP, not
   the merge base, so every callable main gained since the fork read as
   this branch's removal.
6. ``test_an_unreadable_coverage_file_is_not_measured`` -- ``--coverage
   missing.json`` printed "measured 0.0%" and exited 0.
7. ``test_a_root_the_scan_refused_exits_non_zero`` -- a nonexistent root
   exited 0.
8. ``test_the_coverage_half_reads_the_nightly_artifact`` -- the nightly
   CI's ``coverage.xml`` (Cobertura) is now read, so that half is fed by
   the real artifact instead of only by a JSON nobody produces.
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent import commit_metrics

# ---------------------------------------------------------------------------
# Fixture: a repository that clears the instrument's own floor
# ---------------------------------------------------------------------------

APP = '''"""fixture app module"""


def product_entry():
    return 1


def never_reached_entry():
    return 2


def _dead_helper():
    return 3
'''

ENTRY = '''"""fixture entry module -- the only product caller in the fixture"""
from delfin.agent.app import product_entry


def run():
    return product_entry()
'''

ENTRY_CONNECTED = '''"""fixture entry module -- the only product caller in the fixture"""
from delfin.agent.app import product_entry, never_reached_entry, _dead_helper


def run():
    product_entry()
    never_reached_entry()
    return _dead_helper()
'''

SUITE = '''"""fixture suite"""
from delfin.agent.app import never_reached_entry
from delfin.agent.entry import run


def test_run():
    assert run() == 1


def test_orphan_exists():
    assert never_reached_entry() == 2
'''

#: Accepts `run` (unreached, test-only) so the ledger split is exercised and
#: the fixture's floor is not the only thing under 300.
LEDGER = "test-only\trun\tdelfin/agent/entry.py:4\n"

#: Filler definitions. The instrument refuses a root below its floor, so a
#: fixture that wants to be measured has to BE the population: these are
#: named by the fixture entry module through a single dispatch dict, which
#: is what makes them reached -- the same way the product names its own.
FILLER_N = 320


def _filler_source() -> str:
    lines = ['"""fixture filler: reached through one dispatch dict"""', ""]
    for i in range(FILLER_N):
        lines.append(f"def reached_{i}():")
        lines.append(f"    return {i}")
        lines.append("")
    lines.append("DISPATCH = {")
    for i in range(FILLER_N):
        lines.append(f'    "reached_{i}": reached_{i},')
    lines.append("}")
    lines.append("")
    return "\n".join(lines)


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", "-c", "user.name=Test User", "-c",
         "user.email=test@example.invalid", *args],
        cwd=repo, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def _write_tree(repo: Path, entry_text: str = ENTRY) -> None:
    (repo / "delfin" / "agent").mkdir(parents=True, exist_ok=True)
    (repo / "tests" / "fixtures").mkdir(parents=True, exist_ok=True)
    (repo / "delfin" / "__init__.py").write_text("")
    (repo / "delfin" / "agent" / "__init__.py").write_text("")
    (repo / "delfin" / "agent" / "app.py").write_text(APP)
    (repo / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    (repo / "delfin" / "agent" / "entry.py").write_text(entry_text)
    (repo / "tests" / "test_app.py").write_text(SUITE)
    (repo / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
        LEDGER)
    (repo / "pyproject.toml").write_text("[build-system]\nrequires = []\n")


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    """Two commits on ``main``; the branch then connects the planted orphan
    and the dead helper in ``entry.py`` only."""
    root = tmp_path / "fixtureproj"
    _write_tree(root)
    _git(root, "init", "-q", "-b", "main")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "A: one orphan, one dead helper")
    _git(root, "checkout", "-q", "-b", "topic")
    (root / "delfin" / "agent" / "entry.py").write_text(ENTRY_CONNECTED)
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "B: the orphan and the dead helper gain callers")
    return root


def _sha(repo: Path, rev: str) -> str:
    return _git(repo, "rev-parse", rev)


def _main(argv, capsys):
    rc = cli.main(argv)
    out = capsys.readouterr()
    return rc, out.out, out.err


def _keep_round(history: Path, round_id: str, commit: str,
                successes: int, total: int) -> None:
    """One round through ``bench_history``'s own writers."""
    from delfin.agent import bench_history

    bench_history.write_round(
        {"round_id": round_id, "commit": commit, "model": "m",
         "seed_mode": "practice", "task_set_version": "v1",
         "started_at": 1.0},
        history_root=history)
    bench_history.write_instances(
        round_id,
        [{"task_id": f"t{i}", "task_class": "code", "ran": True,
          "unmeasured": False, "success": i < successes}
         for i in range(total)],
        history_root=history, started_at=1.0)


# ---------------------------------------------------------------------------
# 1. the temp trees
# ---------------------------------------------------------------------------

def test_a_diff_leaves_no_temp_tree_behind(repo, tmp_path, capsys, monkeypatch):
    """One ``metrics diff`` owns both extractions and removes them.

    The temp root is pointed at a directory this test owns and reads AFTER
    the command: the leak was invisible because the suite redirects
    ``tempfile.tempdir`` into pytest's base directory, where leftovers sit
    among every other test's. Input that fails it: a bare ``mkdtemp`` per
    side -- two ``delfin-quality-*`` entries stay behind, measured on the
    branch this reworks.
    """
    room = tmp_path / "tempwatch"
    room.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(room))
    rc, out, err = _main(["metrics", "diff", "main", "topic",
                          "--root", str(repo),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc == 0, err
    left = sorted(p.name for p in room.iterdir())
    assert left == [], f"the diff left temp trees behind: {left}"


# ---------------------------------------------------------------------------
# 2. revisions are resolved before they are compared
# ---------------------------------------------------------------------------

def test_the_bench_half_finds_rounds_behind_symbolic_revisions(
        repo, tmp_path, capsys):
    """``main`` and ``topic`` -- not SHAs -- still find the kept rounds.

    ``commit_metrics`` matches a round by commit PREFIX, so the symbolic
    revisions reached it unresolved and the bench half said "kept rounds: 0
    for the old commit, 0 for the new one" while both rounds existed. Both
    revisions are now resolved to commits before the comparison, so the
    same call names a verdict.

    Input that fails it: passing the revisions through unresolved.
    """
    history = tmp_path / "benchhist"
    history.mkdir()
    _keep_round(history, "r-base", _sha(repo, "main"), successes=2, total=10)
    _keep_round(history, "r-head", _sha(repo, "topic"), successes=9, total=10)
    rc, out, err = _main(["metrics", "diff", "main", "topic",
                          "--root", str(repo),
                          "--bench-history", str(history)], capsys)
    bench = out.split("## benchmark delta", 1)[1]
    assert "quality.all: better" in bench, bench
    assert "kept rounds: 0" not in bench, bench


def test_a_hex_looking_branch_name_does_not_match_another_round(
        repo, tmp_path, capsys):
    """A branch called ``deadcafe`` must not prefix-match an unrelated round.

    The review's second half: a symbolic revision that LOOKS like hex
    prefix-matched whatever round's commit started with the same letters,
    so the bench half compared this branch against another commit's
    numbers. Resolved to commits, the decoy round is not this branch's.

    Input that fails it: prefix matching on the unresolved name.
    """
    _git(repo, "branch", "deadcafe")
    history = tmp_path / "benchhist"
    history.mkdir()
    # The real rounds, keyed by the real commits, indistinguishable.
    _keep_round(history, "r-base", _sha(repo, "main"), successes=5, total=10)
    _keep_round(history, "r-head", _sha(repo, "topic"), successes=5, total=10)
    # A decoy whose commit merely STARTS with the branch's letters.
    _keep_round(history, "r-decoy", "deadcafe" + "0" * 32, successes=0,
                total=10)
    rc, out, err = _main(["metrics", "diff", "main", "deadcafe",
                          "--root", str(repo),
                          "--bench-history", str(history)], capsys)
    bench = out.split("## benchmark delta", 1)[1]
    # The real rounds are 5/10 and 5/10: within noise. A prefix match would
    # also have pulled in the decoy's 0/10 and called the branch WORSE.
    assert "quality.all: within noise" in bench, bench
    assert "worse" not in bench, bench
    assert "r-decoy" not in out, out


# ---------------------------------------------------------------------------
# 3. an unmeasured tree is not a clean diff
# ---------------------------------------------------------------------------

def test_a_tree_the_scan_cannot_read_is_not_a_clean_diff(tmp_path, capsys):
    """A repository with no ``delfin/agent`` says so, prints no counts, and
    exits non-zero.

    The review measured a full "all zeros, rc 0" for such a tree: the scan
    read nothing and the diff reported that nothing had changed, which is
    a clean bill of health for a tree it never opened.

    Input that fails it: rendering the counts unconditionally.
    """
    root = tmp_path / "docsproj"
    (root / "docs").mkdir(parents=True)
    (root / "docs" / "readme.md").write_text("# just prose\n")
    _git(root, "init", "-q", "-b", "main")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "docs only")
    (root / "docs" / "readme.md").write_text("# just prose, edited\n")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "docs edited")
    rc, out, err = _main(["metrics", "diff", "HEAD~1", "HEAD",
                          "--root", str(root),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc != 0, f"an unmeasured tree exited 0:\n{out}"
    assert "not measured: no module-level callables under delfin/agent" in out
    assert "callables removed:" not in out, out
    assert "improved (unreached -> reached):" not in out, out


# ---------------------------------------------------------------------------
# 4. the merge base, not the base tip
# ---------------------------------------------------------------------------

def test_the_diff_compares_against_the_merge_base(repo, tmp_path, capsys):
    """Callables the base TIP gained after the fork are not this branch's
    removals.

    ``main`` gains two callables the branch never had; comparing against
    the tip reads them as "callables removed: 2" -- the review measured
    136 on a real branch, 0 against its merge base.

    Input that fails it: exporting the base TIP as the BASE side.
    """
    _git(repo, "checkout", "-q", "main")
    (repo / "delfin" / "agent" / "later.py").write_text(
        '"""later product module"""\n\n\ndef later_one():\n    return 1\n\n\n'
        "def later_two():\n    return 2\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "main moves on: two callables the fork lacks")
    rc, out, err = _main(["metrics", "diff", "main", "topic",
                          "--root", str(repo),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc == 0, err
    removed_line = [ln for ln in out.splitlines()
                    if ln.startswith("callables removed:")]
    assert removed_line, out
    assert removed_line[0].startswith("callables removed: 0"), out
    # The merge base is named, so a reader can see what was compared.
    assert "merge base" in out.splitlines()[0], out.splitlines()[0]
    assert "later_one" not in out, out


# ---------------------------------------------------------------------------
# 6. an unreadable coverage file is not 0.0 %
# ---------------------------------------------------------------------------

def test_an_unreadable_coverage_file_is_not_measured(repo, tmp_path, capsys):
    """``--coverage missing.json`` says so and exits non-zero.

    Measured on the branch this reworks: "mean per-file: 0.0% over 0 files
    (measured)" and rc 0 -- a number nobody read, presented as a
    measurement of zero.

    Input that fails it: returning an empty dict for an unreadable file.
    """
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--coverage", str(tmp_path / "missing.json"),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc != 0, f"an unreadable coverage file exited 0:\n{out}"
    assert "0.0% over 0 files" not in out, out
    assert "not measured" in out, out
    assert "unreadable" in (out + err), (out, err)


# ---------------------------------------------------------------------------
# 7. a root the scan refused exits non-zero
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["nonexistent", "empty"])
def test_a_root_the_scan_refused_exits_non_zero(tmp_path, capsys, kind):
    """A nonexistent or empty root is NOT a tree with nothing unreachable.

    The test this replaces asserted ``rc == 0`` for exactly this case: the
    review found the command reporting a clean scan for a directory it
    never opened.

    Input that fails it: exiting 0 whatever the scan found.
    """
    root = tmp_path / ("gone" if kind == "nonexistent" else "herebutempty")
    if kind == "empty":
        root.mkdir()
    rc, out, err = _main(["metrics", "report", "--root", str(root),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc != 0, f"a {kind} root exited 0"
    assert "not measured" in out, out
    # And no count that reads as a clean bill of health.
    assert "unreached by product code: 0" not in out, out


# ---------------------------------------------------------------------------
# controls: green on the base as well as here
# ---------------------------------------------------------------------------

def test_the_report_counts_agree_with_the_one_instrument(repo, capsys):
    """CONTROL, green on both sides: the report's numbers are
    ``commit_metrics.reachability``'s numbers, so a later rewrite that
    composes its own classification fails here even while the fixture is
    healthy enough for both readings to agree."""
    row = commit_metrics.reachability(repo)
    assert row["unmounted"] is not None, row
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--bench-history", str("/nonexistent-history")],
                         capsys)
    assert rc == 0, err
    assert f"module-level callables defined: {row['callables_defined']}" in out
    assert (f"unreached by product code: {row['unmounted']} " in out), out
    assert (f"new/orphan {len(row['newly_unreachable'])}" in out), out


# ---------------------------------------------------------------------------
# 8. the nightly CI's artifact feeds the coverage half
# ---------------------------------------------------------------------------

COBERTURA = """<?xml version="1.0" ?>
<coverage version="7.4.0" line-rate="0.5" branch-rate="0.5">
  <packages>
    <package name="delfin.agent" line-rate="0.5">
      <classes>
        <class name="app.py" filename="delfin/agent/app.py" line-rate="1.0">
          <methods/>
        </class>
        <class name="entry.py" filename="delfin/agent/entry.py"
               line-rate="0.0">
          <methods/>
        </class>
      </classes>
    </package>
  </packages>
</coverage>
"""


def test_the_coverage_half_reads_the_nightly_artifact(repo, tmp_path, capsys):
    """``coverage.xml`` is what CI actually keeps -- so it is read.

    ``.github/workflows/ci.yml`` writes ``coverage xml -o coverage.xml`` and
    uploads it as the ``coverage`` artifact; the report only understood
    coverage.py's JSON, so the measured half had no real artifact to be fed
    by.

    Input that fails it: a reader that only parses JSON.
    """
    cov = tmp_path / "coverage.xml"
    cov.write_text(COBERTURA)
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--coverage", str(cov),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc == 0, err
    assert "mean per-file: 50.0% over 2 files (measured)" in out, out
    assert "delfin/agent/entry.py" in out, out


# ---------------------------------------------------------------------------
# MINOR: a dead name that gained a reference counts as removed
# ---------------------------------------------------------------------------

def test_a_dead_name_that_gained_a_reference_counts_as_removed(repo, tmp_path,
                                                               capsys):
    """``_dead_helper`` is dead at the base and named at HEAD: one fewer
    dead name, not merely one improvement.

    It stays unreached by the PRODUCT half (its new reference is in the
    same module's dispatch), so a diff that only counted deletions reported
    nothing while a dead candidate had gone.

    Input that fails it: counting ``dead_removed`` only for names whose
    definition disappeared.
    """
    _git(repo, "checkout", "-q", "topic")
    (repo / "tests" / "test_app.py").write_text(
        SUITE + "\n\ndef test_dead_is_named():\n"
                "    from delfin.agent.app import _dead_helper\n"
                "    assert _dead_helper() == 3\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "the suite names the dead helper")
    rc, out, err = _main(["metrics", "diff", "topic~2", "topic",
                          "--root", str(repo),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc == 0, err
    line = [ln for ln in out.splitlines()
            if ln.startswith("dead names removed:")]
    assert line and line[0].startswith("dead names removed: 1"), out


# ---------------------------------------------------------------------------
# MINOR: a missing history directory says so
# ---------------------------------------------------------------------------

def test_a_missing_history_directory_is_not_measured(repo, tmp_path, capsys):
    """No history at a named path is a fact to print, not an empty store.

    Input that fails it: reporting "no graded rounds kept" for a path that
    does not exist -- the reader cannot tell an empty history from a wrong
    one.
    """
    missing = tmp_path / "nohistory"
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--bench-history", str(missing)], capsys)
    assert rc == 0, err
    assert f"not measured: no history at {missing}" in out, out


def test_the_coverage_section_says_not_measured_in_its_own_words(
        repo, tmp_path, capsys):
    """The COVERAGE section itself carries the "not measured" the module promises.

    Measured on the branch before this fix: with an unreadable ``--coverage``
    the section printed ``coverage file unreadable (...)`` with no
    ``not measured`` prefix, and the existing assertion passed only because
    the BENCHMARK section happened to say ``not measured: no history at ...``
    -- a different section, a different measurement. A reader skimming the
    coverage half was told nothing was measured only by a line in the next
    block. A Cobertura file that lists no ``class`` elements had the worse
    variant of the same defect: ``{}`` went to the renderer, which printed
    ``mean per-file: 0.0% over 0 files (measured)`` for a file it read but
    could measure nothing from.

    Input that fails it: a note without the prefix, or an empty dict returned
    where ``None`` is meant -- either makes the section print a number.
    """
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--coverage", str(tmp_path / "missing.json"),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    section = out.split("## coverage (fast suite)", 1)[1].split("## benchmark", 1)[0]
    assert rc != 0, out
    assert "not measured" in section, section
    assert "unreadable" in section, section
    assert "0.0% over 0 files" not in section, section

    empty_xml = tmp_path / "empty-coverage.xml"
    empty_xml.write_text('<?xml version="1.0" ?><coverage></coverage>')
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--coverage", str(empty_xml),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    section = out.split("## coverage (fast suite)", 1)[1].split("## benchmark", 1)[0]
    assert "not measured" in section, section
    assert "0.0% over 0 files" not in section, section
    assert "(measured)" not in section, section


# ---------------------------------------------------------------------------
# control that passes on both sides
# ---------------------------------------------------------------------------

def test_the_scan_floor_refusal_also_exits_non_zero(tmp_path, capsys):
    """A root below the instrument's floor is refused AND exits non-zero.

    The base prints the refusal and still exits 0 (measured: `rc != 0` failed
    with 0), so a script driving this command cannot tell a measured tree
    from one the scan refused. Input that fails it: returning 0 whatever
    the instrument said.
    """
    root = tmp_path / "tiny"
    (root / "delfin" / "agent").mkdir(parents=True)
    (root / "delfin" / "agent" / "m.py").write_text(
        "def one():\n    return 1\n")
    rc, out, err = _main(["metrics", "report", "--root", str(root),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc != 0
    assert "not measured" in out, out
    # The instrument's own words for a root below its floor. The report
    # renders that row's error -- it does not compose a second sentence for
    # the same condition.
    assert "was not measured" in out, out


def test_an_unknown_metrics_action_is_still_refused(capsys):
    """CONTROL, green on both sides: folding the report under ``metrics``
    did not turn the parser into one that accepts anything."""
    with pytest.raises(SystemExit) as exc:
        cli.main(["metrics", "no-such-action-xyz"])
    assert exc.value.code == 2


# ---------------------------------------------------------------------------
# the branch cannot edit the measurement of itself
# ---------------------------------------------------------------------------

def test_export_ignore_in_the_branch_does_not_hide_its_own_change(
        repo, tmp_path, capsys):
    """A committed ``.gitattributes`` line ``<file> export-ignore`` made
    ``git archive`` drop that file from the exported HEAD side, so a branch
    could remove its own new callables (and dead names) from the diff its
    PR carries, still reported as measured (review of #1006).

    Input that fails it: exporting a revision with ``git archive``.
    """
    (repo / "delfin" / "agent" / "hidden.py").write_text(
        '"""a new module"""\n\n\ndef hidden_new_one():\n    return 1\n')
    (repo / ".gitattributes").write_text(
        "delfin/agent/hidden.py export-ignore\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "C: a new callable, hidden from git archive")
    rc, out, err = _main(["metrics", "diff", "main", "topic",
                          "--root", str(repo),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc == 0, err
    import re as _re
    added = _re.search(r"callables removed: \d+\s+\|\s+added: (\d+)", out)
    assert added and int(added.group(1)) >= 1, out


def test_an_unreadable_coverage_file_is_named_when_no_python_changed(
        repo, tmp_path, capsys):
    """``metrics diff`` with an unreadable ``--coverage`` exits "a side was
    not measured (see above)"; when no Python file changed, the coverage
    line used to say only "no Python file changed", so nothing above named
    the cause (review of #1006)."""
    _git(repo, "checkout", "-q", "topic")
    (repo / "notes.txt").write_text("not python\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "D: no python")
    rc, out, err = _main(["metrics", "diff", "topic~1", "topic",
                          "--root", str(repo),
                          "--coverage", str(tmp_path / "missing.json"),
                          "--bench-history", str(tmp_path / "nohistory")],
                         capsys)
    assert rc != 0, out
    lines = out.splitlines()
    at = next(i for i, ln in enumerate(lines) if "coverage of touched files" in ln)
    section = "\n".join(lines[at:at + 3])
    assert "no Python file changed" not in section, out
    assert "unreadable" in section or "not measured" in section, out
