"""A bad run name answers ``ERROR:`` with exit 1, not a traceback.

Follow-up to #1293 (item 2 of its final review): ``wave.land_closed(args.run)``
stands BEFORE ``_cmd_land_test``'s try/except (``cli_swarm.py`` line 969), and
``land_closed`` builds the marker path through ``wave.run_dir``, which raises
``WaveError`` for a name that cannot name a directory. So the operator's one
typo-shaped input -- ``delfin-agent swarm wave land-test ../x zz-land`` --
bypasses every handler the verb otherwise has and prints a raw traceback,
where every other bad input answers ``ERROR: ...`` and exits 1. The fix moves
the closed-check INSIDE the existing try/except; the refusal itself must not
change, which the control below pins on both sides.
"""
from __future__ import annotations

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import wave

# The planted repository and run/member names are the published fixtures of
# the harness's own suite (same import the closed-run suite uses); the Repo
# fixture is re-declared, not imported, to stay clear of F811.
from test_the_harness_runs_the_landers_self_check import RUN, TID, Repo  # noqa: F401


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def test_a_bad_run_name_answers_error_with_exit_one(repo, capsys):
    """RED on main: the WaveError escapes ``cli_swarm.main`` -- the test
    ERRORS with a traceback instead of seeing the answer. On the branch the
    moved check answers the one ERROR line and exit 1, naming the run name
    the operator typed."""
    code = cli_swarm.main(["wave", "land-test", "../x", TID])
    err = capsys.readouterr().err
    assert code == 1, (code, err)
    assert "Traceback" not in err, err
    assert err.startswith("ERROR:"), err
    assert "../x" in err, err


def test_the_closed_run_refusal_is_unchanged(repo, capsys):
    """CONTROL (green on main AND on the branch): moving the check inside the
    try/except must not weaken it -- a closed run still answers ERROR naming
    the marker, exit 1. Without this the bad-name test could pass by the
    closed-check being dropped outright."""
    (repo.root / RUN).mkdir(parents=True, exist_ok=True)
    (repo.root / RUN / "zz-land.closed").write_text("closed by hand\n")
    code = cli_swarm.main(["wave", "land-test", RUN, TID])
    err = capsys.readouterr().err
    assert code == 1 and "closed" in err, (code, err)
    assert wave.land_closed(RUN) is True
