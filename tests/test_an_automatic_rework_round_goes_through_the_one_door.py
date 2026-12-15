"""An automatic rework round goes through the ONE repair door.

Before this bundle ``rework.start_from_record`` started a rework wave without
consulting ``proposal.offer_repair`` -- the door had no caller in ``delfin/``,
so the binding rule (only a narrow repair of a package's OWN findings runs by
itself; everything else waits for a person's ``swarm wave decide <id> yes``)
existed only in the door's own tests.

Every case here drives the REAL tick path -- ``guard.tick()``, the function the
``delfin-agent swarm wave tick`` verb runs -- and reads only what reached the
product: the wave that was (or was not) started, and the proposal row a person
would answer. Each is RED on the base tree because the door has no caller
there, so an automatic round starts whatever the findings are.

The waves root is a temporary directory, the repository is a real git repo in
it with a real PR branch at ``origin/<record branch>``, and ``wave.start`` is a
stand-in: no member is launched and nothing reaches a forge.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, rework, wave

#: The module this bundle adds. On the base tree it does not exist, and an
#: unguarded import here makes the whole FILE uncollectable: pytest exits 4, no
#: case is written, and the land duty can only record "not measured" -- an
#: absence of cases, which is not the red result this file exists to give.
#: Guarded, each case FAILS on the base through the autouse fixture below, for
#: the reason it names. On the branch this is the REAL module object, so
#: ``monkeypatch.setattr(proposal, ...)`` patches what the code under test reads.
try:
    from delfin.agent.swarm import proposal
except ImportError:                      # the base tree
    proposal = None


@pytest.fixture(autouse=True)
def _the_bundle_s_module():
    """Every case here is about ``delfin.agent.swarm.proposal``."""
    if proposal is None:
        pytest.fail("delfin.agent.swarm.proposal does not exist on this tree, "
                    "so there is nothing for this case to measure")

_ROSTER = {
    "arms": [{"provider": "prov-a", "model": "model-a-flash"},
             {"provider": "prov-a", "model": "model-a-2-flash"}],
    "integrator": {"provider": "prov-a", "model": "model-a-glm"},
    "lander": {"provider": "prov-b", "model": "model-b-large"},
    "reviewer": {"provider": "prov-b", "model": "model-b-mistral"},
    "fixer": {"provider": "prov-a", "model": "model-a-glm"},
}
_FAMILIES = {"model-a-flash": "fam-a", "model-a-2-flash": "fam-a",
             "model-a-glm": "fam-a", "model-b-large": "fam-c",
             "model-b-mistral": "fam-b"}

#: The PR branch, named by the record: the wave's base.
_BRANCH = "wave/w163/ar-a1"

#: What the PR branch changed -- the package's OWN task. A repair round may
#: touch these and their tests, and nothing else.
_OWN_FILES = ("delfin/agent/cli_swarm.py", "delfin/agent/swarm/rework.py")


def _finding(fid: str, path: str, line: int) -> dict:
    return {"id": fid, "severity": "should fix", "verdict": "REWORK",
            "file": path, "line": line,
            "failure": f"the {path} helper drops its argument",
            "fix": "pass it through"}


def _record(findings=None, verdicts=("REWORK",)) -> dict:
    return {"run": "rework-1042", "pr": 1042, "branch": _BRANCH,
            "base": f"origin/{_BRANCH}", "priority": 12,
            "verdicts": list(verdicts),
            "findings": list(findings if findings is not None
                             else [_finding("f1", _OWN_FILES[0], 12),
                                   _finding("f2", _OWN_FILES[1], 7)])}


@pytest.fixture
def world(tmp_path, monkeypatch):
    """A waves root, an operator's repository with a real PR branch, and a
    ``wave.start`` that records instead of launching."""
    root = tmp_path / "waves"
    (root / "reviews").mkdir(parents=True)
    repo = tmp_path / "repo"
    repo.mkdir()
    git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], check=True,
                                    capture_output=True)
    git("init", "-q")
    git("config", "user.email", "m@example.invalid")
    git("config", "user.name", "m")
    (repo / "README").write_text("main\n")
    git("add", "-A")
    git("commit", "-qm", "base")
    git("branch", "-m", "main")
    git("checkout", "-q", "-b", _BRANCH)
    for i, f in enumerate(_OWN_FILES):
        p = repo / f
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"# the package's own work {i}\n")
    git("add", "-A")
    git("commit", "-qm", "the package's own task")
    git("update-ref", f"refs/remotes/origin/{_BRANCH}", f"refs/heads/{_BRANCH}")
    git("update-ref", "refs/remotes/origin/main", "refs/heads/main")

    def settings():
        return dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                    max_load_per_core=1e9, max_parallel=1,
                    rework_roster=_ROSTER, rework_repo=str(repo),
                    slice=f"delfin-test-{os.getpid()}.slice")

    monkeypatch.setattr(wave, "settings", settings)
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    monkeypatch.setattr(rework.land, "_forge_repo", lambda r: "owner/repo")
    starts: list[dict] = []

    def fake_start(run, tasks, repo_arg, parallel=None, wait=True):
        starts.append({"run": run, "repo": str(repo_arg), "tasks": len(tasks)})
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        wave._save_state(run, {"agents": {}, "repo": str(repo_arg)})
        return {"run": run, "started": []}

    monkeypatch.setattr(wave, "start", fake_start)
    monkeypatch.setattr(rework.land, "sh",
                        lambda cmd, repo=None, timeout=1800:
                        subprocess.CompletedProcess(cmd, 0, "", ""))
    return {"root": root, "repo": repo, "starts": starts}


def _write(world, rec: dict) -> None:
    p = world["root"] / "reviews" / f"{rec['pr']}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec))


def _round_commits(world, n: int, task: str = "rw-1") -> None:
    """Record ``n`` earlier repair rounds of ``task`` the way the product does:
    as commit subjects on its branch. The round count is read back from them,
    so a lost state file cannot hand out a third round."""
    run = rework._rework_run(1042)
    wt = wave.run_dir(run) / task
    wt.mkdir(parents=True, exist_ok=True)
    git = lambda *a: subprocess.run(["git", "-C", str(wt), *a], check=True,
                                    capture_output=True)
    git("init", "-q")
    git("config", "user.email", "m@example.invalid")
    git("config", "user.name", "m")
    (wt / "x").write_text("1\n")
    git("add", "-A")
    git("commit", "-qm", "initial")
    for i in range(n):
        git("commit", "-q", "--allow-empty", "-m",
            f"Repair round {i + 1}/2 of {task}: prior")
    wave._save_state(run, {"agents": {task: {"worktree": str(wt),
                                             "task": {"base": f"origin/{_BRANCH}"}}},
                           "repo": str(world["repo"])})


def _run(world) -> str:
    return rework._rework_run(1042)


# -- 1. a narrow round starts by itself, once --------------------------------------

def test_a_narrow_round_within_the_limits_starts_once(world):
    """A repair of the package's OWN task -- concrete findings on files the PR
    branch changed -- starts by itself. On the base it starts too, for the
    wrong reason (the door is never consulted); after the change it starts
    through the door and still starts exactly once."""
    _write(world, _record())
    out = guard._rework_wave_starts()
    assert [o for o in out if o.get("started")], out
    assert len(world["starts"]) == 1, world["starts"]

    # And a second tick starts nothing more: the attempt is recorded.
    guard._rework_wave_starts()
    assert len(world["starts"]) == 1, world["starts"]


# -- 2. the widening cases become proposals ---------------------------------------

def test_a_third_round_becomes_a_proposal_and_starts_nothing(world):
    """Two rounds already ran. A third is a person's: the package has spent its
    budget, and a third round is evidence its task or its review is wrong."""
    _write(world, _record())
    _round_commits(world, 2)
    out = guard._rework_wave_starts()
    assert world["starts"] == [], f"a third round started: {world['starts']}"
    row = [o for o in out if o.get("proposed")]
    assert row, f"the third round was neither started nor proposed: {out}"
    assert "past the 2" in str(row[0].get("why") or ""), row[0]


def test_a_round_touching_a_new_file_becomes_a_proposal(world):
    """A finding on a file the PR branch never changed is wider than the
    package's own task: repairing it is new work, and new work is a person's."""
    _write(world, _record(findings=[_finding("f1", _OWN_FILES[0], 12),
                                    _finding("f2", "delfin/agent/brand_new.py", 3)]))
    out = guard._rework_wave_starts()
    assert world["starts"] == [], f"a round on a new file started: {world['starts']}"
    row = [o for o in out if o.get("proposed")]
    assert row, out
    assert "has not changed" in str(row[0].get("why") or ""), row[0]


def test_a_round_touching_a_security_path_becomes_a_proposal(world):
    """Containment code is never repaired automatically, even when the package
    itself changed it. The refusal says WHAT it would touch, because that is
    the reason a person needs."""
    _write(world, _record(findings=[_finding("f1", "delfin/agent/swarm/branch_cage.py", 40)]))
    out = guard._rework_wave_starts()
    assert world["starts"] == [], f"a containment round started: {world['starts']}"
    row = [o for o in out if o.get("proposed")]
    assert row, out
    assert "containment code" in str(row[0].get("why") or ""), row[0]


def test_repeated_identical_findings_become_a_proposal(world):
    """The same finding twice is a task or a review that is wrong, not a defect
    a further round fixes -- so the second automatic round on it is a person's."""
    _write(world, _record())
    _round_commits(world, 1)
    out = guard._rework_wave_starts()
    assert world["starts"] == [], f"repeated findings started a round: {world['starts']}"
    row = [o for o in out if o.get("proposed")]
    assert row, out
    assert "once already" in str(row[0].get("why") or ""), row[0]


# -- 3. a person's yes starts exactly one round -----------------------------------

def _propose_a_third_round(world) -> str:
    _write(world, _record())
    _round_commits(world, 2)
    guard._rework_wave_starts()
    rows = [r for r in proposal.open_requests() if r.get("state") == "open"]
    assert rows, "no proposal was filed for the third round"
    return str(rows[0]["id"])


def test_decide_yes_on_a_proposal_starts_exactly_one_round(world):
    """A person's ``yes`` -- the ``swarm wave decide <id> yes --by`` verb -- is
    the only thing that starts the round the door refused. It starts it ONCE:
    a second yes starts nothing, because the row is consumed."""
    rid = _propose_a_third_round(world)
    assert world["starts"] == []

    rc = __import__("delfin.agent.cli", fromlist=["main"]).main(
        ["swarm", "wave", "decide", rid, "yes", "--by", "a-person"])
    assert rc == 0, "deciding a proposal failed"
    assert len(world["starts"]) == 1, f"the yes started {len(world['starts'])} waves"

    assert world["starts"], "the yes started nothing"


def test_a_person_s_yes_cannot_start_a_second_round(world):
    """One yes, one round. A second answer to the same request is refused by
    name rather than starting a second wave."""
    rid = _propose_a_third_round(world)
    cli = __import__("delfin.agent.cli", fromlist=["main"])
    assert cli.main(["swarm", "wave", "decide", rid, "yes", "--by", "a-person"]) == 0
    assert len(world["starts"]) == 1
    assert cli.main(["swarm", "wave", "decide", rid, "yes", "--by", "a-person"]) != 0
    assert len(world["starts"]) == 1, f"a second yes started another wave: {world['starts']}"
