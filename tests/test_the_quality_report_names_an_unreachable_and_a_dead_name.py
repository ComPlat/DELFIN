"""``delfin-agent quality report`` must name a planted orphan and a planted
dead helper -- in a fixture repo whose true answer is known.

The ratchet (``test_every_capability_has_a_caller.py``) answers the
reachability question for THIS tree only: its population is this checkout
and a wrong scan on a foreign tree is invisible to it. The new
``quality`` subcommand claims to answer the same question for any tree,
including the BASE and HEAD of a ``quality diff``, so the claim is tested
where truth is written down: a fixture repository mirroring the product
layout, with exactly one function nothing in ``delfin/`` reaches
(``never_reached_entry``, named only by the suite) and one helper nothing
anywhere names (``_dead_helper``). Both must appear in the report, and the
counts must be the fixture's known numbers -- 3 unreached, 2 of them new
against the fixture's ledger, 1 dead -- not merely "something printed".

``quality diff A B`` is then run over two fixture commits where B connects
``never_reached_entry`` to product code: the diff must name exactly one
improvement and no regression. On origin/main BOTH calls die in argparse
(unknown subcommand ``quality``), which is the red this file's green
measures against.

Every assertion goes through ``cli.main`` -- parser, dispatch, exit code,
stdout -- never the module's helpers, so what is proven is that the
product command does it, not that a function could.

Control included: an unknown subcommand is still refused (green on both
sides), and an empty root is reported as NOT measured rather than as
"zero unreachable" -- the ratchet's own instrument lesson.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli

# ---------------------------------------------------------------------------
# The fixture: a miniature product tree with known ground truth
# ---------------------------------------------------------------------------

APP_A = '''"""fixture app module"""


def product_entry():
    return 1


def never_reached_entry():
    return 2


def _dead_helper():
    return 3
'''

ENTRY_A = '''"""fixture entry module -- the only product caller in the fixture"""
from delfin.agent.app import product_entry


def run():
    return product_entry()
'''

# B connects never_reached_entry: the only change between the commits.
ENTRY_B = '''"""fixture entry module -- the only product caller in the fixture"""
from delfin.agent.app import product_entry, never_reached_entry


def run():
    product_entry()
    return never_reached_entry()
'''

SUITE = '''"""fixture suite: names run and never_reached_entry, nothing else"""
from delfin.agent.app import never_reached_entry
from delfin.agent.entry import run


def test_run():
    assert run() == 1


def test_orphan_exists():
    assert never_reached_entry() == 2
'''

# The fixture ledger accepts exactly `run` (unreached, test-only) so the
# report's split between new orphans and accepted names is exercised too.
LEDGER = "test-only\trun\tdelfin/agent/entry.py:4\n"

PACKING = "[build-system]\nrequires = []\n"

#: The instrument's floor is part of it: a root with fewer module-level
#: callables than this is refused rather than measured. The fixture has to
#: clear it to be the population the report is defined on.
FILLER_N = 320


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", "-c", "user.name=Test User", "-c",
         "user.email=test@example.invalid", *args],
        cwd=repo, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


def _filler_source(n: int = FILLER_N) -> str:
    """Module-level callables that reach each other through one dispatch
    dict -- the population the instrument is defined on."""
    out = ['"""fixture filler: reached through one dispatch dict"""', ""]
    for i in range(n):
        out.append(f"def reached_{i}():")
        out.append(f"    return {i}")
        out.append("")
    out.append("DISPATCH = {")
    for i in range(n):
        out.append(f'    "reached_{i}": reached_{i},')
    out.append("}")
    out.append("")
    return "\n".join(out)


@pytest.fixture()
def fixture_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "fixtureproj"
    (repo / "delfin" / "agent").mkdir(parents=True)
    (repo / "tests" / "fixtures").mkdir(parents=True)
    (repo / "delfin" / "__init__.py").write_text("")
    (repo / "delfin" / "agent" / "__init__.py").write_text("")
    (repo / "delfin" / "agent" / "app.py").write_text(APP_A)
    (repo / "delfin" / "agent" / "entry.py").write_text(ENTRY_A)
    # The instrument refuses a root below `commit_metrics._MIN_DEFINITIONS`,
    # and that floor is part of what the report must keep (a root too small
    # to be the population is NOT measured, never "zero unreachable"). So
    # the fixture is the population: the filler's callables are reached
    # through one dispatch dict, exactly as the product names its own.
    (repo / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    (repo / "tests" / "test_app.py").write_text(SUITE)
    (repo / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
        LEDGER)
    (repo / "pyproject.toml").write_text(PACKING)
    _git(repo, "init", "-q")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "A: one orphan, one dead helper")
    _git(repo, "rev-parse", "HEAD")          # sanity: HEAD resolves
    # commit B: connect the orphan
    (repo / "delfin" / "agent" / "entry.py").write_text(ENTRY_B)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "B: the orphan gains a caller")
    return repo


def _head(repo: Path) -> str:
    return _git(repo, "rev-parse", "HEAD")


def _base(repo: Path) -> str:
    return _git(repo, "rev-parse", "HEAD~1")


def _main(argv, capsys):
    rc = cli.main(argv)
    out = capsys.readouterr()
    return rc, out.out, out.err


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def test_report_names_the_planted_orphan_and_the_planted_dead_name(
        fixture_repo, tmp_path, capsys):
    """Ground truth of the fixture: 4 callables; product reaches
    product_entry only; unreached = {never_reached_entry (test-only, NEW),
    _dead_helper (nowhere, NEW), run (test-only, in the ledger)}; dead =
    {_dead_helper}. Every one of those numbers is asserted, not just that
    a name appeared."""
    bh = tmp_path / "emptybench"
    bh.mkdir()
    # The fixture ends at commit B (orphan connected); the report scans
    # the WORKING tree, so restore commit A's entry file first -- that is
    # the state whose ground truth this test asserts.
    _git(fixture_repo, "checkout", _base(fixture_repo), "--",
         "delfin/agent/entry.py")
    rc, out, err = _main(["metrics", "report", "--root", str(fixture_repo),
                          "--bench-history", str(bh)], capsys)
    assert rc == 0, err
    # The 4 the fixture plants plus the filler: the population the
    # instrument is defined on, so these are read as counts, not refused.
    assert f"module-level callables defined: {FILLER_N + 4}" in out, out
    assert "unreached by product code: 3 " in out, out
    assert "new/orphan 2, accepted in ledger 1" in out, out
    assert "dead-code candidates (nothing anywhere names them): 1" in out, out
    # The orphan row, with its file:line and its measured tier.
    assert "never_reached_entry" in out and "delfin/agent/app.py" in out
    assert "[test-only]" in out, out
    # The dead helper is named AND tagged dead, and appears in the
    # dead-candidates line.
    assert "_dead_helper" in out
    assert "[dead (nothing names it)]" in out, out
    # `run` is unreached but ledger-accepted, so it must NOT be listed as
    # a new orphan (the section would be a false alarm about an accepted
    # name): it is not in the def-lines block of the new-orphan section.
    new_section = out.split("## unreached, NOT in the ledger", 1)[1] \
        .split("##", 1)[0]
    assert "never_reached_entry" in new_section
    assert "_dead_helper" in new_section
    assert "run " not in new_section, out
    # Coverage: nothing was measured -> the report must say so, no number.
    assert "not measured" in out, out
    # Benchmark: an empty store -> no fake rate.
    assert "no graded rounds kept" in out, out


def test_report_reads_a_coverage_json_it_is_given(tmp_path, capsys):
    """--coverage turns the coverage line into measured per-file numbers,
    naming the files at 0% -- the fast-suite blind spot made visible."""
    repo = tmp_path / "covproj"
    (repo / "delfin" / "agent").mkdir(parents=True)
    (repo / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    (repo / "delfin" / "agent" / "m.py").write_text(
        "def used():\n    return 1\n\n\ndef other():\n    return 2\n")
    (repo / "delfin" / "agent" / "never_tested.py").write_text(
        "def live():\n    return used_x()\n\n\n"
        "def used_x():\n    return 1\n")
    cov = tmp_path / "coverage.json"
    cov.write_text(json.dumps({"files": {
        "delfin/agent/m.py": {"summary": {"percent_covered": 100.0}},
        "delfin/agent/never_tested.py":
            {"summary": {"percent_covered": 0.0}},
    }}))
    bh = tmp_path / "emptybench"
    bh.mkdir()
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--coverage", str(cov),
                          "--bench-history", str(bh)], capsys)
    assert rc == 0, err
    assert "mean per-file: 50.0% over 2 files (measured)" in out, out
    assert "delfin/agent/never_tested.py" in out, out


def test_report_on_an_empty_root_says_not_measured(tmp_path, capsys):
    """Control for the instrument's own failure mode: an empty directory
    has zero definitions, and reporting '0 unreachable' for it would be
    the ratchet's documented trap. The line must say NOT MEASURED."""
    empty = tmp_path / "nothinghere"
    empty.mkdir()
    bh = tmp_path / "emptybench"
    bh.mkdir()
    rc, out, err = _main(["metrics", "report", "--root", str(empty),
                          "--bench-history", str(bh)], capsys)
    # A root that was never opened exits NON-ZERO: zero would read as a
    # measured tree with nothing to report.
    assert rc != 0, out
    assert "not measured" in out, out
    assert "reached from product code" not in out, out


def test_more_rows_than_the_display_cap_still_report_the_true_count(
        tmp_path, capsys):
    """A count shown to a person must not shrink with the screen: 45 dead
    functions, cap 40 -- the header keeps 45 and the overflow says
    (+5 more)."""
    repo = tmp_path / "many"
    (repo / "delfin" / "agent").mkdir(parents=True)
    (repo / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    body = "\n".join(f"def orphan_{i}():\n    return {i}\n"
                     for i in range(45))
    (repo / "delfin" / "agent" / "many.py").write_text(body)
    bh = tmp_path / "emptybench"
    bh.mkdir()
    rc, out, err = _main(["metrics", "report", "--root", str(repo),
                          "--bench-history", str(bh)], capsys)
    assert rc == 0, err
    assert "unreached by product code: 45" in out, out
    assert "(+5 more)" in out, out


# ---------------------------------------------------------------------------
# diff
# ---------------------------------------------------------------------------

def test_diff_over_two_commits_names_the_improvement(fixture_repo,
                                                     tmp_path, capsys):
    """B gives never_reached_entry a product caller: the diff must name
    exactly that improvement, claim no regression, and refuse to invent a
    benchmark delta from thin air."""
    bh = tmp_path / "emptybench"
    bh.mkdir()
    rc, out, err = _main(["metrics", "diff", _base(fixture_repo),
                          _head(fixture_repo), "--root", str(fixture_repo),
                          "--bench-history", str(bh)], capsys)
    assert rc == 0, err
    assert "improved (unreached -> reached): 1" in out, out
    assert "never_reached_entry" in out, out
    assert "regressed (reached -> unreached): 0" in out, out
    assert "not measured" in out.split("## benchmark delta")[1], out
    # The BASE side came from git archive of BASE: the improvement is
    # visible, so the working tree (which only holds B) cannot have been
    # scanned for both sides.


def test_diff_with_no_change_between_commits_names_nothing(fixture_repo,
                                                           tmp_path, capsys):
    """Second control: diff HEAD HEAD -- no improvement, no regression.
    An assertion that cannot fail is not a test: if diff always printed
    'improved: 1', this row catches it."""
    bh = tmp_path / "emptybench"
    bh.mkdir()
    h = _head(fixture_repo)
    rc, out, err = _main(["metrics", "diff", h, h,
                          "--root", str(fixture_repo),
                          "--bench-history", str(bh)], capsys)
    assert rc == 0, err
    assert "improved (unreached -> reached): 0" in out, out
    assert "regressed (reached -> unreached): 0" in out, out


# ---------------------------------------------------------------------------
# control that passes on BOTH sides (origin/main and the branch)
# ---------------------------------------------------------------------------

def test_unknown_subcommand_is_still_refused(capsys):
    """Control for rule 4: green on both sides. The parser still rejects a
    command that does not exist -- so the report test's SystemExit on the
    base is specifically 'quality is not a command', not a broken CLI."""
    with pytest.raises(SystemExit) as exc:
        cli.main(["no-such-subcommand-xyz"])
    assert exc.value.code == 2
