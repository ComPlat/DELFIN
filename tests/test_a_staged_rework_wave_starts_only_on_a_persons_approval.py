"""A STAGED rework wave starts only with a person's approval.

Landing proof for package rwg (measured m-rework-autostart, 3/3 arms: the
minute tick composed a staged rework wave AND started it, no person
involved). Every case drives an entry point the field uses -- ``cli.main``
(the dispatch ``delfin-agent swarm wave ...`` reaches), ``guard.tick`` (the
minute pass), or ``wave.start`` (the one start path every spelling passes)
-- never a helper imported beside the product.

What each case is RED on origin/main for (the file itself is absent there;
these are the reasons each case names when it runs against the base's code):

* the tick with a staged rework run and no approval STARTS the wave
  (``_rework_wave_starts`` -> ``start_from_record`` -> ``wave.start``);
* no ``approve`` verb exists (argparse answers ``invalid choice``);
* editing the task file changes nothing -- no digest is bound anywhere;
* corrupt approval/state records are ignored -- the base reads no such
  record and starts anyway.

The control case (an ordinary wave with no staged marker) passes on BOTH
trees: it proves the refusals above are the staged marker's doing, not an
unreachable start.

No model, no network, no member process: the waves root is a temporary
directory, ``wave._launch`` records launches instead of spawning (the stub
answers unlike the real launcher only in NOT spawning -- the gate raises
BEFORE it is reached, which is the claim), and ``gh`` is never installed
here because closing is untouched.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import guard, rework, wave


def _approval():
    """Imported per test, not at module level: on the untouched base the
    module does not exist, and the CONTROL case below must still run (and
    pass) there -- a module-level import would make the control red for the
    wrong reason."""
    from delfin.agent.swarm import approval
    return approval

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


class _TTY:
    """A terminal, for the one verb that asks for one."""

    @staticmethod
    def isatty():
        return True


@pytest.fixture
def world(tmp_path, monkeypatch):
    """A waves root with the operator's roster and repository, a tick whose
    launches are RECORDED, and a stdin that answers ``isatty`` False -- the
    harness's own state is tmp-bound through ``wave.settings`` (root, tick
    lock, ``.guard.json`` all live under it), so no case touches the host."""
    root = tmp_path / "waves"
    (root / "reviews").mkdir(parents=True)
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    cfg = {"roster": _ROSTER, "repo": str(repo)}

    def settings():
        return dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                    max_load_per_core=1e9, max_parallel=1,
                    rework_roster=cfg["roster"], rework_repo=cfg["repo"],
                    slice=f"delfin-test-{os.getpid()}.slice")

    monkeypatch.setattr(wave, "settings", settings)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.chdir(repo)          # the tick's sweeps resolve Path(".")
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "_DEFAULT_PATH",
                        tmp_path / "store" / "credentials.json")
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    monkeypatch.setattr(rework.land, "_forge_repo", lambda r: "owner/repo")
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(sys, "stdin", _NoTTY())
    launches: list[dict] = []

    def fake_launch(run, task, repo_arg, session=""):
        launches.append({"run": run, "id": task["id"]})
        return {"pid": os.getpid(), "branch": f"wave/{run}/{task['id']}",
                "worktree": str(wave.run_dir(run) / task["id"]),
                "log": str(wave.run_dir(run) / f"{task['id']}.log"),
                "key": "", "started": 0.0, "proc_start": 0.0, "task": task}

    monkeypatch.setattr(wave, "_launch", fake_launch)
    return {"root": root, "repo": repo, "cfg": cfg, "launches": launches}


class _NoTTY:
    @staticmethod
    def isatty():
        return False


def _record(world, **over) -> dict:
    rec = dict(_RECORD, **over)
    (world["root"] / "reviews" / f"{rec['pr']}.json").write_text(json.dumps(rec))
    return rec


def _tick_launches(world) -> list[dict]:
    return list(world["launches"])


# -- 1. the tick stages; nothing starts without the person ------------------

def test_the_tick_stages_a_rework_wave_and_starts_nothing(world):
    """RED on base: the minute tick STARTS the wave -- on base this records
    one launch per task and no staged marker. On the branch the tick
    composes, writes the staged files, and the run stays held."""
    rec = _record(world, verdicts=["REWORK"])
    did = guard.tick(start_tasks=True)
    assert _tick_launches(world) == [], "the tick launched a member of its own"
    approval = _approval()
    assert did.get("rework") and did["rework"][0].get("staged") is True, did.get("rework")
    run = rework._rework_run(rec["pr"])
    assert (wave.run_dir(run) / "staged.json").exists()
    assert "approve" in approval.hold_reason(run)


# -- 2. the person's approve verb at a terminal starts it -------------------

def test_the_persons_approve_verb_starts_the_staged_wave(world, monkeypatch, capsys):
    """RED on base for two reasons: no ``approve`` verb exists (argparse
    exits 2), and there is nothing to approve. On the branch: tick stages,
    the person approves at a terminal, the wave starts and is driven."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    monkeypatch.setattr(sys, "stdin", _TTY())
    rc = cli.main(["swarm", "wave", "approve", str(rec["pr"]),
                   "--repo", str(world["repo"])])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert json.loads(out)["started"] is True
    launched = {l["id"] for l in _tick_launches(world)}
    assert launched, "the approved wave launched no member"
    st = wave.load_state(rework._rework_run(rec["pr"]))
    assert st.get("driven") is True and st.get("stages") is True


def test_approve_refuses_without_a_terminal(world, capsys):
    """RED on base: ``approve`` is not a verb at all -- the dispatch exits 2
    (SystemExit) where the branch answers a refusal that names the terminal.
    On the branch the refusal says WHY: no terminal, no person, no approval
    -- and the run stays held."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    rc = cli.main(["swarm", "wave", "approve", str(rec["pr"]),
                   "--repo", str(world["repo"])])
    out = capsys.readouterr().out
    assert rc != 0, "an unattended approve wrote an approval"
    assert "terminal" in out, out
    assert _tick_launches(world) == []
    assert _approval().hold_reason(rework._rework_run(rec["pr"]))


# -- 3. a task file edited after the approval is refused --------------------

def test_a_task_file_edited_after_the_approval_is_stale(world, monkeypatch, capsys):
    """RED on base: the tick already started the wave before any approval
    could exist, and no digest is bound anywhere. On the branch: the
    approval is the approval of the bytes it digests; a later edit holds the
    run again, through the person's own verb AND through ``wave.start``
    directly."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    assert _tick_launches(world) == [], "the tick started the wave itself"
    approval = _approval()
    run = rework._rework_run(rec["pr"])
    monkeypatch.setattr(sys, "stdin", _TTY())
    assert approval.approve(run)["tasks_sha256"] == approval.tasks_digest(run)
    tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    tasks[0]["brief"] = "the wave nobody approved"
    (wave.run_dir(run) / "tasks.json").write_text(json.dumps(tasks))
    assert "stale" in approval.hold_reason(run)
    monkeypatch.setattr(sys, "stdin", _NoTTY())   # a second approve must fail closed
    with pytest.raises(rework.RecordError, match="stale"):
        rework.start_approved(run)
    with pytest.raises(wave.WaveError, match="stale"):
        wave.start(run, tasks, str(world["repo"]), wait=False)
    assert _tick_launches(world) == []


# -- 4. a corrupt record fails closed, never "approved" ---------------------

def test_a_corrupt_approval_refuses(world, monkeypatch, capsys):
    """RED on base: no approval record is read at all, so a corrupt one
    changes nothing and the wave would run. On the branch an approval that
    cannot be read -- half-written, or an object without a digest -- holds
    the run: fail closed, and the reason says so. On the base there is no
    such record to corrupt and the tick started the wave already."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    assert _tick_launches(world) == []
    approval = _approval()
    run = rework._rework_run(rec["pr"])
    monkeypatch.setattr(sys, "stdin", _TTY())
    approval.approve(run)
    assert approval.hold_reason(run) == "", "a clean approval must not hold"
    p = approval.record_path(run)
    p.write_text('{"run": "rework-1042", "tasks_')     # half-written
    held = approval.hold_reason(run)
    assert held and "fails closed" in held, held
    p.write_text(json.dumps({"run": run}))             # parses, no digest
    assert "fails closed" in approval.hold_reason(run)


def test_a_corrupt_state_record_refuses(world, monkeypatch, capsys):
    """RED on base for the same reason. The strict read the approval path
    uses answers RecordError for an unreadable, partial or non-object
    ``rework/<pr>.json`` -- never ``{}`` read as 'nothing happened, fine' --
    and both approve and the launch hold the run. On the base the strict
    read does not exist and the tick started the wave already."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    assert _tick_launches(world) == []
    approval = _approval()
    run = rework._rework_run(rec["pr"])
    state = wave.run_dir(run) / "rework" / f"{rec['pr']}.json"
    state.write_text('{"attempts": 1, "wa')
    with pytest.raises(rework.RecordError):
        rework.recorded_state(rec["pr"], strict=True)
    assert rework.recorded_state(rec["pr"]) == {}      # the old reader's question
    assert "fails closed" in approval.hold_reason(run)
    monkeypatch.setattr(sys, "stdin", _TTY())
    with pytest.raises(approval.ApprovalError, match="fails closed"):
        approval.approve(run)


# -- 5. the gate sits on the one start path, not on one caller --------------

def test_wave_start_itself_refuses_a_held_run(world):
    """RED on base: ``wave.start`` starts a staged rework run like any other
    (the base has no staged marker to honour -- and the base tick started
    it already). On the branch the refusal comes from the start path
    itself: every spelling -- CLI, MCP, tick, a direct call -- passes it, so
    no other caller can start a held run."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    run = rework._rework_run(rec["pr"])
    tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    with pytest.raises(wave.WaveError, match="held"):
        wave.start(run, tasks, str(world["repo"]), wait=False)
    assert _tick_launches(world) == []


# -- 4b. every refusal a dropped raise would turn into a crash or a void ----

def _staged_run(world):
    """A staged run, tick-composed, with nothing approved yet."""
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    return rework._rework_run(rec["pr"])


def test_a_marker_that_is_not_an_object_holds_the_run(world):
    """Kills dropping ``raise ApprovalError(f"{p.name} is not a JSON object")``
    in ``_read_json`` (``approval.py:125``). A JSON list parses, so without
    that raise the reader hands back a list and the gate's ``body.get("pr")``
    raises ``AttributeError`` out of ``hold_reason`` -- a crash where a
    refusal with a reason is owed. On the branch the run is held and the
    reason names the shape."""
    approval = _approval()
    run = _staged_run(world)
    approval.marker_path(run).write_text("[1, 2]")
    held = approval.hold_reason(run)
    assert "fails closed" in held and "not a JSON object" in held, held
    with pytest.raises(approval.ApprovalError, match="not a JSON object"):
        approval.approve(run, tty=True)
    assert not approval.record_path(run).exists()


def test_a_staged_marker_naming_no_pr_holds_the_run(world):
    """Kills dropping ``raise ApprovalError("the staged marker names no pr")``
    (``approval.py:151``). Without it the gate falls through to
    ``recorded_state(None)``, which refuses for an unrelated reason -- so the
    run would stay held on a message that points at the wrong file. The
    refusal owes the actual defect: a marker that composes no PR."""
    approval = _approval()
    run = _staged_run(world)
    approval.marker_path(run).write_text(json.dumps({"staged": True}))
    held = approval.hold_reason(run)
    assert "names no pr" in held, held


def test_approve_refuses_a_run_that_was_never_staged(world):
    """Kills dropping the ``is not staged`` raise (``approval.py:208``).
    Without it ``approve`` would go on to read a marker that does not exist
    and refuse there, for the wrong reason -- and any future spelling that
    created a marker first would write an approval for a wave nobody
    composed. On the branch the refusal names staging, and no record is
    written."""
    approval = _approval()
    with pytest.raises(approval.ApprovalError, match="is not staged"):
        approval.approve("rework-9999", tty=True)
    assert not approval.record_path("rework-9999").exists()


def test_approve_refuses_a_staged_run_with_no_task_file(world):
    """Kills dropping the ``no readable tasks.json`` raise
    (``approval.py:220``). ``tasks_digest`` answers ``""`` for a missing task
    file; without the raise the approval would be written with an empty
    digest, and an empty digest binds nothing -- the wave would later start
    from whatever task file appeared. On the branch no record is written."""
    approval = _approval()
    run = _staged_run(world)
    approval.tasks_path(run).unlink()
    assert approval.tasks_digest(run) == ""
    with pytest.raises(approval.ApprovalError, match="no readable tasks.json"):
        approval.approve(run, tty=True)
    assert not approval.record_path(run).exists(), (
        "an approval was written with no digest to bind it to")


# -- CONTROL (passes on both trees): an ordinary wave is untouched ----------

def test_an_ordinary_wave_starts_as_always(world):
    """The control: a run with no staged marker starts through
    ``wave.start`` on the base AND on the branch. If this ever fails on the
    branch, the gate is not a staged-rework gate but a wall -- and every
    refusal above would be green for the wrong reason."""
    tasks = [{"id": "t1", "brief": "do it", "base": "main"}]
    out = wave.start("plain-run", tasks, str(world["repo"]), wait=False)
    assert out["started"] == ["t1"]
    assert [l["id"] for l in _tick_launches(world)] == ["t1"]
