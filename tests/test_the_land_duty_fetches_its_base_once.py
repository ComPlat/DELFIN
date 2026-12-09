"""The land duty resolves its base ONCE, and both halves measure that commit.

The field case (2026-12-07, the rework of PR #1109): ``land.test_duty`` and
``land.land_check`` each fetched the base ref in the operator's repository and
each resolved it to its own SHA -- two fetches of ``origin/main`` seconds apart
in one landing, and with them two chances for the two halves of a single verdict
to be about different commits. A bundle could be green in the duty and measured
against a newer main in the self-check, and the report would not say which.

What the branch does: ``land._resolved_base`` is the ONE place a duty's base is
validated and resolved (it calls ``landcheck.resolve_base``, which calls
``check_base`` + ``refresh_base`` in ``operator_repo``), and it is handed to both
halves. ``land_check`` takes the answer the command already has.

Both tests drive the product entry point the lander runs --
``cli_swarm.run_args`` over ``build_parser``, the route
``delfin-agent swarm wave land-test RUN MEMBER`` takes -- on a planted mini repo
whose branch changes a module and adds a test. The self-check's own measurements
are stubbed at the cage: this file is about how many times the BASE is resolved,
not about what the tests in the tree assert.

RED on the base: ``land_check`` has no ``resolved`` parameter and resolves the
base itself, so the entry resolves it twice and the second SHA is a different
resolution of the same ref.
"""

from __future__ import annotations

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import landcheck, wave
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git)

BASE_PRODUCT = "LIMIT = 1\n\n\ndef doubled(value):\n    return value * 2\n"


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _state(repo, monkeypatch):
    monkeypatch.setattr(wave, "load_state", lambda run: {
        "repo": str(repo.wt),
        "agents": {TID: {"worktree": str(repo.wt)}},
    })


def _duty(repo, monkeypatch):
    _state(repo, monkeypatch)
    args = build_parser().parse_args(
        ["swarm", "wave", "land-test", RUN, TID, "--base", "origin/main"])
    return cli_swarm.run_args(args)


def test_the_base_is_resolved_once_for_both_halves(repo, monkeypatch):
    """Failing input: a branch that changes a module and adds a test.

    Counts the calls to the ONE resolver while the product entry runs. On the
    base the count is 2 (the duty's and the self-check's); after the change it is
    1, and the SHA the self-check was handed is the SHA the duty measured --
    which is the whole point: one landing, one base.
    """
    calls: list[str] = []
    real = landcheck.refresh_base

    def counting(repo, base="origin/main", **kw):
        got = real(repo, base, **kw)
        calls.append(str(got.get("sha") or ""))
        return got

    # ``refresh_base`` is the FETCH, and it exists on both trees: counting it
    # rather than the new helper is what makes this test's red the stated one
    # (two resolutions) and not merely "the helper does not exist yet".
    monkeypatch.setattr(landcheck, "refresh_base", counting)
    # The self-check's four measurements are not this test's question: the
    # cage cannot be built here, and the duty's answer is what the entry needs.
    monkeypatch.setattr(pr_bot, "run_branch_code", _fake_cage)
    repo.change("delfin/mod.py",
                BASE_PRODUCT.replace("return value * 2", "return value + value"))
    repo.change("tests/test_new.py",
                "from delfin.mod import doubled\n\n\n"
                "def test_the_new_module_doubles():\n"
                "    assert doubled(2) == 4\n")
    repo.commit()
    _duty(repo, monkeypatch)
    assert len(calls) == 1, (
        f"the base was resolved {len(calls)} times for one landing "
        f"({calls}): the two halves measured two different resolutions of the "
        f"same ref")


def _fake_cage(cmd, tree, *, env=None, timeout=1800, write=()):
    """A caged run that answers "the selection passed" -- no pytest here."""
    from pathlib import Path

    class R:
        returncode = 0
        stdout = ""
        stderr = ""

    xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
    xml.parent.mkdir(parents=True, exist_ok=True)
    xml.write_text(
        '<?xml version="1.0"?><testsuites><testsuite name="p" tests="1">'
        '<testcase classname="tests.test_new" name="test_the_new_module_doubles"/>'
        '</testsuite></testsuites>\n')
    return R()
