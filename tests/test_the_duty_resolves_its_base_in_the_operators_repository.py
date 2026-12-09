"""The test duty resolves its base in the OPERATOR's repository, once.

The field case (2026-12-06): ``land.test_duty`` handed the NAME
``origin/main`` to git, and git resolved it in the MEMBER's worktree. A
member may write its own ``config.worktree`` (``wave._launch`` turns on
``extensions.worktreeConfig``), so the name a bundle is measured against was
the member's to choose -- ``landcheck.refresh_base`` had already been fixed
for the self-check, and the duty beside it still carried the defect.

What the branch does: the name is resolved to ONE SHA in the operator's
repository (``landcheck.operator_repo`` + ``landcheck.refresh_base``), the
ref is validated first (``landcheck.check_base``), and that SHA is what
every later call is handed. A base that cannot be resolved REFUSES the duty
before any test runs.

The two ways the base can be unusable, each measured on the base tree
(``git archive origin/main``, the test file copied in):

* a ref no repository has -- ``git diff <base>...HEAD`` fails, its empty
  stdout is read as an empty diff, and the duty answers ``ok: False`` with
  "the branch changes nothing beyond its base". A base nobody resolved reads
  as a bundle that changed nothing: fail-open, and the lander has no way to
  tell the two apart;
* an option-shaped value (``--output=<file>``) -- it reaches git's ARGV as
  an option on the base. :data:`landcheck.BASE_REF` is what stops it.

Both tests drive the product entry point the lander runs --
``cli_swarm.run_args`` over ``build_parser``, the route
``delfin-agent swarm wave land-test RUN MEMBER`` takes -- with a fake cage
runner (this host cannot build the cage, and the subject here is the base,
not the run). ``tests/test_the_lander_runs_the_tests_that_consume_the_change
.py`` owns the planted repository and the caged-runner fake, and is imported
rather than copied so the two suites cannot drift apart.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot

from test_the_lander_runs_the_tests_that_consume_the_change import (
    _junit, wave_tree as _owner_wave_tree)


@pytest.fixture
def wave_tree(tmp_path, monkeypatch):
    """The planted member repository, from the suite that owns it.

    Imported rather than copied so the two suites cannot drift apart, and
    declared here as a fixture of THIS module -- pytest injects a fixture by
    the name in the test's signature, and a bare import shadows it (F811).
    """
    return _owner_wave_tree.__wrapped__(tmp_path, monkeypatch)


def _duty(wave_tree, capsys, base: str) -> tuple[int, str]:
    """`delfin-agent swarm wave land-test RUN MEMBER --base=<base>`.

    The value is attached with ``=`` on purpose: an option-shaped base
    (``--output=...``) has to reach the product as the VALUE of ``--base``,
    which is the only way a caller can hand one to it -- passed as a separate
    argv word, argparse would read it as an option and refuse it itself, and
    the test would measure argparse instead of the product.
    """
    ns = build_parser().parse_args(
        ["swarm", "wave", "land-test", wave_tree["run"], wave_tree["tid"],
         f"--base={base}", "--no-selfcheck"])
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr()
    return code, out.out + out.err


@pytest.fixture
def recorder(monkeypatch):
    """The caged runner, replaced by one that records and writes a report.

    It records the TREE it was handed: that is the side of the comparison the
    base resolution decides, and it is the product's own argument, not a
    value this test constructs.
    """
    seen: list[str] = []

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        seen.append(str(tree))
        xml = Path(next(c for c in cmd if c.startswith("--junitxml="))
                   .split("=", 1)[1])
        _junit(xml, [("tests.test_new", "test_the_change")])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    return seen


def test_a_base_that_does_not_resolve_refuses_the_duty_and_runs_nothing(
        wave_tree, capsys, recorder):
    """RED on the base: an unresolvable base reads as a bundle that changed
    NOTHING.

    Failing input: ``--base origin/does-not-exist`` (the wave_tree fixture has
    no such ref and no remote that would answer for it). Measured on the base
    tree: ``git diff <base>...HEAD`` fails, its empty stdout is taken for an
    empty diff, and ``test_duty`` answers "the branch changes nothing beyond
    its base" -- so a base nobody resolved and a branch with no changes are
    the same answer to a lander who cannot then tell them apart. After: the
    duty refuses, names the base, and runs NOTHING.
    """
    code, out = _duty(wave_tree, capsys, "origin/does-not-exist")
    assert code == 1, out
    assert "does-not-exist" in out, out
    assert recorder == [], (
        "a test run was measured against a base that does not resolve: "
        f"{recorder}")


def test_an_option_shaped_base_never_reaches_git(wave_tree, capsys, recorder,
                                                tmp_path):
    """RED on the base: ``base`` is handed to git's ARGV unvalidated.

    Failing input: a base that starts with ``-``. Git reads it as an OPTION
    (``--output=<file>`` writes the diff there and stops), so a value that
    came from a shell or a record is a write primitive. ``landcheck.check_base``
    refuses it as "not a git ref" before any git call, and the duty says so.
    Measured on the base tree: the value reached git and the duty answered the
    same "changes nothing" sentence as above.
    """
    target = tmp_path / "written-by-git"
    code, out = _duty(wave_tree, capsys, f"--output={target}")
    assert code == 1, out
    assert not target.exists(), (
        f"git wrote {target}: an option-shaped base reached its argv")
    assert "not a git ref" in out, out


def test_a_resolving_base_runs_both_sides(recorder, wave_tree, capsys):
    """CONTROL, green on both sides: the refusal above is not a blanket.

    A base that resolves normally reaches the caged runner twice -- the
    branch and the control -- so the two tests above are about the value of
    the base, not about the duty refusing every base.
    """
    code, out = _duty(wave_tree, capsys, "origin/main")
    assert code == 0, out
    assert len(recorder) == 2, recorder
