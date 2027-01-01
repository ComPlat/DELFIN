"""The tick stages the operator's rework wave; a person's approval starts it.
The tick runs on the operator's
repository, never while the swarm is stopped -- and no record, however
malformed, stops the tick. Closing stays a person's act and posts its text.

Each case was measured on the branch's first form (second review of #1058):

* the tick started the wave with ``wave.start`` alone, so the run was not
  driven and no stage after the arms would ever start, and it started it in
  the tick's working directory, while the swarm's stop flag was set;
* a record without ``pr``, or with ``verdicts: 5`` or ``findings: 7``,
  raised out of the tick before it saved its state;
* ``--close`` posted the path of a temporary file as the public comment, and
  an unreadable forge fell back to a guessed repository;
* a reviewer of the same family as the integrator or the arms, or of an
  unknown family, composed;
* a second REWORK recorded after the first wave had started was never
  announced in the run's log.

The waves root is a temporary directory, ``wave.start`` and ``gh`` are
stand-ins: no member is launched and nothing reaches a forge.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import guard, rework, wave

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
_RECORD = json.loads(
    (Path(__file__).parent / "fixtures/rework/record-1042.json").read_text())


@pytest.fixture
def world(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    (root / "reviews").mkdir(parents=True)
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    cfg = {"roster": _ROSTER, "repo": str(repo)}

    def settings():
        return dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                    max_load_per_core=1e9, max_parallel=1,
                    rework_roster=cfg["roster"], rework_repo=cfg["repo"],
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
    gh: list[list[str]] = []

    def fake_sh(cmd, repo=None, timeout=1800):
        gh.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(rework.land, "sh", fake_sh)
    return {"root": root, "repo": repo, "cfg": cfg, "starts": starts, "gh": gh}


def _record(world, **over) -> dict:
    rec = dict(_RECORD, **over)
    (world["root"] / "reviews" / f"{rec['pr']}.json").write_text(json.dumps(rec))
    return rec


def _events(run: str) -> list[dict]:
    p = wave.run_dir(run) / "events.jsonl"
    if not p.exists():
        return []
    return [json.loads(l) for l in p.read_text().splitlines() if l.strip()]


def test_the_tick_stages_a_wave_for_the_operators_repository(world):
    """Fails if the tick STARTS the staged rework wave (it must not: the
    person approves first), if the staged wave is not the composed one, or
    if it is staged for a repository other than ``agent.swarm.rework_repo``.
    The driving of the started wave (driven, stages, priority) is asserted
    where the person's approval is in play, below."""
    from delfin.agent.swarm import approval
    rec = _record(world, verdicts=["REWORK"])
    out = guard._rework_wave_stagings()
    assert out and out[0].get("staged") is True and out[0]["started"] is False, out
    assert world["starts"] == [], "the tick started the wave itself"
    run = rework._rework_run(rec["pr"])
    staged = json.loads((wave.run_dir(run) / "staged.json").read_text())
    assert staged["repo"] == str(world["repo"])
    assert approval.hold_reason(run), "an unapproved staged run must be held"
    # The person's own command, at a terminal, starts it and drives it.
    approval.approve(run, tty=True)
    started = rework.start_approved(run)
    assert started["started"] is True
    assert world["starts"][0]["repo"] == str(world["repo"])
    st = wave.load_state(run)
    assert st["driven"] is True and st["stages"] is True
    assert st["priority"] == rework.priority_for(rec)


def test_a_stopped_swarm_starts_no_rework_wave(world, monkeypatch, capsys):
    """Fails if a rework wave starts while EMERGENCY_STOPPED is set -- even
    through the person's approve verb at a terminal (staging is inert, so it
    may still happen; starting may not)."""
    import sys
    _record(world, verdicts=["REWORK"])
    guard._rework_wave_stagings()
    guard._flag().write_text("stopped\n")

    class _TTY:
        @staticmethod
        def isatty():
            return True

    monkeypatch.setattr(sys, "stdin", _TTY())
    rc = cli.main(["swarm", "wave", "approve", str(_RECORD["pr"]),
                   "--repo", str(world["repo"])])
    out = capsys.readouterr().out
    assert rc != 0 and world["starts"] == []
    assert "EMERGENCY_STOPPED" in out, out


def test_no_operator_repository_starts_nothing_and_says_which_key(world):
    world["cfg"]["repo"] = ""
    _record(world, verdicts=["REWORK"])
    out = guard._rework_wave_stagings()
    assert world["starts"] == []
    assert "agent.swarm.rework_repo" in out[0]["error"]


def test_an_empty_dot_git_is_not_the_operators_repository(world, tmp_path):
    """An empty ``.git`` directory passes ``exists()``; git cannot work
    there, so no wave is started in it."""
    fake = tmp_path / "not-a-repo"
    (fake / ".git").mkdir(parents=True)
    world["cfg"]["repo"] = str(fake)
    _record(world, verdicts=["REWORK"])
    out = guard._rework_wave_stagings()
    assert world["starts"] == []
    assert "is not a git repository" in out[0]["error"]


@pytest.mark.parametrize("bad", [
    {"verdicts": ["REWORK"], "branch": "x", "findings": []},          # no pr
    dict(_RECORD, pr=9001, verdicts=5),
    dict(_RECORD, pr=9002, findings=7),
    dict(_RECORD, pr=9003, findings=[{"id": ["x"], "severity": {}, "file": "f",
                                      "failure": "f", "fix": "f"}]),
    ["not", "an", "object"],
])
def test_a_malformed_record_never_stops_the_tick(world, bad):
    """Fails if one malformed record raises out of the tick, or keeps the
    valid record beside it from being staged (and nothing is ever STARTED
    by the tick, malformed records or not)."""
    (world["root"] / "reviews" / "0bad.json").write_text(json.dumps(bad))
    _record(world, verdicts=["REWORK"])
    out = guard._rework_wave_stagings()
    assert [o for o in out if o.get("staged")], out
    assert world["starts"] == []


def test_the_close_comment_is_the_text_and_the_forge_is_never_guessed(
        world, monkeypatch):
    """Fails if ``--comment`` carries a file path (it was posted verbatim), or
    if an unreadable forge closes on a guessed repository."""
    _record(world, verdicts=["REWORK", "REWORK"])
    rc = cli.main(["swarm", "wave", "rework", str(_RECORD["pr"]), "--close",
                   "--repo", str(world["repo"])])
    assert rc == 0
    close = [c for c in world["gh"] if c[:3] == ["gh", "pr", "close"]][0]
    comment = close[close.index("--comment") + 1]
    assert "A person closed this pull request" in comment
    assert not comment.startswith("/")
    assert close[close.index("-R") + 1] == "owner/repo"

    world["gh"].clear()

    def unreadable(_repo):
        raise RuntimeError("no remote")

    monkeypatch.setattr(rework.land, "_forge_repo", unreadable)
    rc = cli.main(["swarm", "wave", "rework", str(_RECORD["pr"]), "--close",
                   "--repo", str(world["repo"])])
    assert rc != 0 and world["gh"] == []


@pytest.mark.parametrize("role,model", [
    ("integrator", "model-b-mistral"),       # the reviewer's own family
    ("arms", "model-b-mistral"),
    ("reviewer", "model-unknown"),           # unknown is not independent
])
def test_a_reviewer_not_independent_of_every_author_is_refused(world, role, model):
    roster = json.loads(json.dumps(_ROSTER))
    if role == "arms":
        roster["arms"][1]["model"] = model
    else:
        roster[role]["model"] = model
    with pytest.raises(rework.RecordError):
        rework.roster_or_refuse(roster)


def test_a_second_rework_after_a_staged_wave_is_announced_once(world):
    """The usual order: the first REWORK stages a wave, the second arrives
    later. Fails if the close recommendation never reaches the run's log, or
    reaches it on every tick -- and the tick still starts nothing."""
    rec = _record(world, verdicts=["REWORK"])
    first = guard._rework_wave_stagings()
    assert first and first[0].get("staged") is True, first
    _record(world, verdicts=["REWORK", "REWORK"])
    guard._rework_wave_stagings()
    guard._rework_wave_stagings()
    run = rework._rework_run(rec["pr"])
    announced = [e for e in _events(run) if e.get("kind") == "close_recommended"]
    assert len(announced) == 1, _events(run)
    assert world["starts"] == []
    assert rework.pending_verdicts() == []


def test_a_closed_pr_leaves_the_status_rows(world):
    rec = _record(world, verdicts=["REWORK", "REWORK"])
    assert rework.close_recommendations()
    rework.record_close(rework._rework_run(rec["pr"]), rec, True)
    assert rework.close_recommendations() == []


@pytest.mark.parametrize("pr", ["\N{FULLWIDTH DIGIT ONE}\N{FULLWIDTH DIGIT TWO}",
                                "\N{SUPERSCRIPT TWO}"])
def test_a_pr_number_is_ascii_digits_only(pr):
    with pytest.raises(rework.RecordError):
        rework._pr_number(pr)


def test_a_record_cannot_raise_the_run_priority_without_bound():
    with pytest.raises(rework.RecordError):
        rework.priority_for(dict(_RECORD, priority=10**9))
    assert rework.priority_for(dict(_RECORD, priority=rework.REWORK_PRIORITY_MAX)) \
        == rework.REWORK_PRIORITY_MAX
