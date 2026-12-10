"""The tick's intake takes each member's pending request exactly once, through
the product entry point, and skips a member already held on one.

Every case is RED on the base tree because ``delfin.agent.swarm.proposal``
does not exist there, so nothing in ``guard._take_requests`` could run at all.

The entry point is the verb a person runs -- ``delfin-agent swarm wave tick``
-- not ``guard._take_requests()``: a test that calls the helper measures that
the helper exists, and the intake's three decision lines (is the member already
held? does it have a request file? did taking it return an error?) are what a
mutant of this bundle survived on when only the helper was covered.

The waves root is a temporary directory and each member is a real git
worktree under it, so nothing here reads the operator's swarm.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import wave


def _proposal():
    """The module this bundle adds, imported HERE and not at module level.

    On the base tree ``delfin.agent.swarm.proposal`` does not exist. Imported at
    module level it makes the whole FILE uncollectable: pytest exits 4, no case
    is written, and the land duty can only record "not measured" -- an absence
    of cases, which is not the red result this file exists to give. Imported
    inside the test, each case FAILS on the base for the reason it names.
    """
    from delfin.agent.swarm import proposal
    return proposal


@pytest.fixture
def world(tmp_path, monkeypatch):
    """A waves root, a git repo, and two ended members -- one with a request
    in its worktree, one without."""
    root = tmp_path / "waves"
    root.mkdir()
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.email", "m@example.invalid"],
                   check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.name", "m"], check=True)
    (repo / "pkg").mkdir()
    (repo / "pkg" / "core.py").write_text("x = 1\n")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", "base"], check=True)

    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))

    agents = {}
    for tid in ("m1", "m2"):
        wt = wave.run_dir("r1") / tid
        wt.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "-C", str(repo), "worktree", "add", "-q", "-b",
                        f"wave/r1/{tid}", str(wt)], check=True)
        agents[tid] = {"pid": 0, "worktree": str(wt), "log": str(wt / "log.txt"),
                       "branch": f"wave/r1/{tid}",
                       "task": {"id": tid, "base": "HEAD"}}
    wave._save_state("r1", {"repo": str(repo), "agents": agents, "tasks": []})
    return {"root": root, "repo": repo,
            "wt1": Path(agents["m1"]["worktree"]),
            "wt2": Path(agents["m2"]["worktree"])}


def _write_request(wt: Path, **over) -> Path:
    rec = {"kind": "capability", "question": "which of the two models?",
           "options": ["model-a", "model-b"], "recommendation": "model-a",
           "evidence": ["pkg/core.py:1"]}
    rec.update(over)
    p = wt / _proposal().REQUEST_REL
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec))
    return p


def _tick(capsys) -> dict:
    """ONE pass through the verb a person runs -- not the helper.

    The verb prints the pass's own report; reading it back is what keeps this
    to one tick. Calling the handler a second time was a second pass, and the
    intake's "already held" line then answered the second call, not this one.
    """
    from delfin.agent import cli_swarm

    assert cli_swarm.main(["wave", "tick"]) == 0
    return json.loads(capsys.readouterr().out)


def test_the_tick_takes_a_members_request_through_the_command_line(world, capsys):
    """`swarm wave tick` stores the request it finds, and reports which."""
    proposal = _proposal()
    _write_request(world["wt1"])
    got = _tick(capsys)

    took = got["proposals"]
    assert len(took) == 1, took
    assert took[0]["id"] == "m1" and took[0]["request"], took
    assert len(proposal.open_requests()) == 1
    assert proposal.held("r1", "m1") == took[0]["request"]


def test_a_member_without_a_request_file_is_passed_over(world, capsys):
    """No ``scratch/decision.json`` in its worktree: it is not taken, and the
    tick does not fail on its absence."""
    proposal = _proposal()
    _, _ = world["wt1"], world["wt2"]          # neither member wrote one
    got = _tick(capsys)

    assert got["proposals"] == []
    assert proposal.open_requests() == []


def test_a_member_already_held_is_not_read_again(world, capsys):
    """The second tick takes nothing: the question is open and only a person
    moves it. The request file is still there; re-reading it must add no row."""
    proposal = _proposal()
    _write_request(world["wt1"])
    first = _tick(capsys)["proposals"]
    assert len(first) == 1

    second = _tick(capsys)["proposals"]
    assert second == [], second
    assert len(proposal.open_requests()) == 1


def test_a_request_the_tick_cannot_use_is_reported_not_silently_dropped(world, capsys):
    """A file that is not a usable request names its error in the tick's
    report instead of leaving the member looking unanswered."""
    proposal = _proposal()
    _write_request(world["wt1"], question="", kind="capability")
    got = _tick(capsys)

    took = got["proposals"]
    assert len(took) == 1, took
    assert "error" in took[0], took
    assert "question" in took[0]["error"], took
    assert proposal.open_requests() == []
