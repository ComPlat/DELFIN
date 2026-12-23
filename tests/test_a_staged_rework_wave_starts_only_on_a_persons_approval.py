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

#: The real launcher, kept before any fixture replaces it: the ``world``
#: fixture below stubs ``wave._launch`` so the proof cases can count launches,
#: and one case has to execute the real body (its per-member gate) instead.
_REAL_LAUNCH = wave._launch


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
    lock, ``.guard.json`` all live under it), and the tick's two host-reaching
    duties (the real-run sweep over the TEMP dir, the honeytoken scan over the
    credential store and the session logs) are stubbed, so no case touches the
    host."""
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
    # The two duties beside the member table, stubbed the way the sibling guard
    # fixtures stub them: ``_sweep_real_runs`` really deletes stale
    # ``delfin-realrun-*`` trees under the process's TEMP dir, and
    # ``_honeytoken`` reads the credential store and, with a token in it, walks
    # the host's session logs. Both were host-safe only by circumstance here
    # (a re-rooted TMPDIR, a redirected store with no token), not because this
    # fixture said so.
    monkeypatch.setattr(wave, "_sweep_real_runs", lambda: [])
    monkeypatch.setattr(guard, "_honeytoken", lambda: {"ran": False})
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


def test_a_marker_nested_too_deeply_holds_the_run(world):
    """``_read_json`` refuses a JSON document nested past the parser's
    recursion limit, for the same reason it refuses a non-object: the guard
    owes a REASON, not a crash. ``json.loads`` raises ``RecursionError`` (not
    ``ValueError``) on such a file, so a reader that catches only
    ``(OSError, ValueError)`` lets it escape ``hold_reason`` and every caller
    of the gate -- the tick's drain, ``start_approved``, the resume door --
    answers with an unattributed traceback instead of the hold. The reused
    ``state_file.read_json(strict=True)`` handles exactly this case; the gate
    must too."""
    approval = _approval()
    run = _staged_run(world)
    approval.marker_path(run).write_text("[" * 200000)
    held = approval.hold_reason(run)
    assert "fails closed" in held and "too deeply" in held, held
    with pytest.raises(approval.ApprovalError, match="too deeply"):
        approval.approve(run, tty=True)
    assert not approval.record_path(run).exists()


def test_a_task_appended_after_the_approval_is_refused_at_the_writer(world, monkeypatch):
    """Appending to a run a person APPROVED is refused by ``wave.add_tasks``
    itself, where the damage would be done -- RED before that refusal.

    The append rewrites ``tasks.json``; the approval digests those bytes, so
    from the next tick every launch of the approved wave is held as stale and
    the orchestrator's later stage never starts. The refusal reached only the
    tick's ``rd["start_error"]`` -- no event, no alert -- so an approved,
    running wave stalled in silence. The person is told at the moment of the
    act instead, the task list is left as approved, and the wave keeps
    starting. A run nobody approved is not affected: it is appended to as
    before (the control at the end).
    """
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    approval = _approval()
    run = rework._rework_run(rec["pr"])
    monkeypatch.setattr(sys, "stdin", _TTY())
    approval.approve(run)
    before = (wave.run_dir(run) / "tasks.json").read_text()
    with pytest.raises(wave.WaveError, match="approved as composed"):
        wave.add_tasks(run, [{"id": "later-fixer", "brief": "fix it", "base": "main"}])
    assert (wave.run_dir(run) / "tasks.json").read_text() == before, (
        "the refused append still rewrote the approved task list")
    assert approval.hold_reason(run) == "", "the approved wave was left held"
    added = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    assert [t["id"] for t in added] == [t["id"] for t in json.loads(before)]


def test_a_task_appended_before_any_approval_is_kept(world):
    """The control for the case above: a STAGED but unapproved wave is a draft,
    and the orchestrator composes later stages into it as before. The refusal
    is about an approval that already binds the bytes, never about appending.

    RED on base for the staging itself: there the tick starts the wave from the
    record, so no ``staged.json`` is written and the run is not a draft at all
    -- the assertion below fails on origin/main. On the branch the tick staged
    it, the marker is there, and the append is kept.
    """
    run = _staged_run(world)
    assert (wave.run_dir(run) / "staged.json").exists(), (
        "the tick did not STAGE the wave: on base it starts it instead, so "
        "there is no draft to append to")
    out = wave.add_tasks(run, [{"id": "later-fixer", "brief": "fix it", "base": "main"}])
    assert out["added"] == ["later-fixer"]


def test_a_resume_of_a_held_member_launches_nothing(world, monkeypatch, tmp_path):
    """The per-member gate at the top of the REAL ``wave._launch``
    (``wave.py:1310``), which every proof case above reaches only through the
    fixture's stub. ``_launch_resume`` calls ``_launch`` directly -- it never
    passes ``wave.start`` -- so a resume of a member of a run whose approval
    went stale after it started would relaunch it unheld without this line.
    RED without it: the run is held here (the task file was edited after the
    approval), yet the resume spawns the member. On the branch the resume
    raises the hold's reason and starts no process.

    The launcher runs for real; only the member's PROGRAM is trivial
    (``python <empty file>``) and the process is counted where the product
    registers its children. So the red is a process ``_launch`` actually
    started, not a stand-in's verdict.
    """
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    approval = _approval()
    run = rework._rework_run(rec["pr"])
    monkeypatch.setattr(sys, "stdin", _TTY())
    approval.approve(run)
    tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
    wave.start(run, tasks, str(world["repo"]), wait=False)
    assert _tick_launches(world), "the approved wave started no member"
    # The approval goes stale while the member runs: the task file changes.
    tasks[0]["brief"] = "an edit nobody approved"
    (wave.run_dir(run) / "tasks.json").write_text(json.dumps(tasks))
    assert "stale" in approval.hold_reason(run)
    # The member has ended, so the resume door would relaunch it. A pid that
    # really is gone -- a child of ours, reaped -- so ``member_alive`` answers
    # for the product's own rule instead of a stub. (0 is not such a pid:
    # ``os.kill(0, 0)`` signals this process group and reads as alive.)
    gone = subprocess.Popen([sys.executable, "-c", "pass"])
    gone.wait()
    st = wave.load_state(run)
    tid = tasks[0]["id"]
    st["agents"][tid]["pid"] = gone.pid
    st["agents"][tid]["started"] = 0.0
    st["agents"][tid].pop("proc_start", None)
    wave._save_state(run, st)
    assert not wave.member_alive(wave.load_state(run)["agents"][tid])
    # The member's worktree is already there (the fixture repo has no such
    # remote base to attach one from), so the launcher reaches its spawn. Its
    # two git-config writes are side steps on a plain directory, not the gate.
    (wave.run_dir(run) / tid).mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(wave, "_git_config_set", lambda *a, **k: None)
    spawned: list[list[str]] = []
    # The real launcher runs everything except the member's own program: a
    # trivial ``python -c pass`` is the process, captured where the product
    # registers it (``_keep_child``) -- the one hook after the spawn. So the
    # red is a process actually started by ``_launch``, not a fake's verdict.
    member = tmp_path / "member.py"
    member.write_text("")
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member)])
    monkeypatch.setattr(wave, "_keep_child",
                        lambda proc: (spawned.append(list(proc.args)), proc)[1])
    monkeypatch.setattr(wave, "policy_cap", lambda *a, **k: (True, ""))
    monkeypatch.setattr(wave, "_room", lambda cfg: (True, ""))
    # ``world`` replaced ``wave._launch`` with its recorder; put the REAL one
    # back, so the case drives the body that holds the per-member gate.
    monkeypatch.setattr(wave, "_launch", _REAL_LAUNCH)
    with pytest.raises(wave.WaveError, match="stale"):
        wave.resume(run, tid)
    assert spawned == [], "a held run's member was relaunched by the resume door"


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


def test_an_approved_staged_wave_still_puts_the_harness_on_main(world, monkeypatch, capsys):
    """A staged run already has its tasks.json before ``wave.start`` sees it,
    so "a new run" is read from the absent state file, not the task file: the
    approved wave's start refreshes the harness like any first start, and a
    restart of a run with state does not."""
    calls = []
    real = wave.settings
    monkeypatch.setattr(wave, "settings", lambda: dict(real(), harness="/nonexistent-h"))
    monkeypatch.setattr(wave, "refresh_harness",
                        lambda cfg=None: calls.append(1) or {"moved": False})
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    assert calls == [], "the tick refreshed the harness for a wave it only staged"
    monkeypatch.setattr(sys, "stdin", _TTY())
    assert cli.main(["swarm", "wave", "approve", str(rec["pr"]),
                     "--repo", str(world["repo"])]) == 0, capsys.readouterr().out
    assert calls == [1], "the approved wave started on a stale harness"
    run = rework._rework_run(rec["pr"])
    wave.start(run, json.loads((wave.run_dir(run) / "tasks.json").read_text()),
               str(world["repo"]), wait=False)
    assert calls == [1], "a restart of a run with state refreshed the harness again"
