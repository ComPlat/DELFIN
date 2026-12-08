"""A member never ends final with work its worktree carries and its branch does not.

Measured twice on 2026-12-04: in w122 an integrator wrote ~280 lines and
reported LAND without a commit; in w140 both arms ended (``error`` / ``done`` /
a degenerate test loop) with 350 and 1,084 uncommitted lines while every branch
was 0 commits ahead. The stage read each ending as final, the integrator and the
lander saw nothing, and a whole wave delivered nothing although the work
existed -- all three were salvaged by hand afterwards (``278660f2d``,
``7b5f4a7ce``, ``7818661ee``, each a commit whose parent is the state the member
actually ended in).

The guarantees, through the product entry points only -- ``delfin-agent swarm
wave start`` (``cli_swarm.main``) starts the members, ``guard.tick()`` is the
one pass ``delfin-agent swarm wave tick`` reaches, and ``wave status`` is the
verb a person reads:

  1. a member whose session has ended with tracked changes or untracked files
     outside ``scratch/`` is resumed ONCE with a fixed note naming the files,
     recorded as one ``dirty_resume`` event and visible as
     ``<tid>.dirty_resumed``; it is NOT marked final;
  2. a second such ending holds it: ``<tid>.dirty`` carries the paths, one
     ``member_dirty`` event, ``wave status`` says ``dirty`` with the files on
     the row, ``<tid>.final`` never exists, and further ticks keep the hold;
     a person's resume is the way out;
  3. the work is never discarded: the held member's worktree keeps every file,
     and ``scratch/UNCOMMITTED.md`` names them, which the existing ``collect``
     path (``wave._copy_in`` reads ``scratch/``) carries into the integrator's
     ``scratch/arms/<tid>/`` -- and the composed integrator and lander briefs
     tell them to look there;
  4. ``scratch/`` is excluded (the reports live there) and so is everything
     ``.gitignore`` covers -- in a fixture repository where ``scratch/`` is NOT
     ignored, so the exclusion has to be the stage's own and not git's.

Controls (green on the base AND on the branch): a member that commits its work
is final as before, a member whose only changes are under ``scratch/`` is final
as before, and a member whose only untracked file git ignores is final as
before.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, stages, wave

#: A stand-in member: no model, no network. The words in its brief say what it
#: does to its worktree. A ``saw_note`` under ``scratch/`` is how a test proves
#: the resume note reached the relaunched session (scratch is written by the
#: member anyway, so the marker is never mistaken for the work under test).
_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
if "Your worktree has uncommitted changes" in brief:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/saw_note", "w").write(brief)
words = {w.split("=", 1)[0]: w.split("=", 1)[1] for w in brief.split() if "=" in w}
if "LOOSE" in words:
    for i in range(int(words["LOOSE"])):
        open("loose%02d.txt" % i, "w").write("work nobody committed\n")
if "COMMIT" in words:
    open("work.txt", "a").write("x\n")
    subprocess.run(["git", "add", "work.txt"], check=True)
    subprocess.run(["git", "-c", "user.name=m", "-c", "user.email=m@example.org",
                    "commit", "-qm", "member work"], check=True)
if "PRMD" in words:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/PR.md", "w").write("# the report\n")
if "IGNORED" in words:
    os.makedirs("build", exist_ok=True)
    open("build/out.o", "w").write("object file\n")
if "SCRATCHONLY" in words:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/notes.md", "w").write("working notes\n")
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}],
                  "text": "brief was: " + brief[:200]}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members.

    ``scratch/`` is deliberately NOT in this repository's ``.gitignore``: with
    it ignored, ``git status`` would already hide the reports and the stage's
    own ``scratch/`` exclusion could not be observed at all. ``build/`` IS
    ignored, which is the other exclusion.
    """
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("build/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    # The host seams the tick reads, so no case measures this machine.
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(stages, "ERROR_RESUME_AFTER_S", 0)
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    return {"id": tid, "brief": brief, "base": "main", "no_realrun": True, **kw}


def _cli(*argv) -> dict:
    """One ``delfin-agent swarm wave VERB``, and the JSON it printed."""
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = cli_swarm.main(["wave", *argv])
    assert rc == 0, f"wave {argv[0]} exited {rc}"
    text = buf.getvalue().strip()
    start = text.find("{")
    assert start >= 0, f"wave {argv[0]} printed no answer: {text!r}"
    return json.loads(text[start:])


def _start(run, tasks, repo) -> dict:
    path = Path(repo) / f"{run}-tasks.json"
    path.write_text(json.dumps(tasks))
    return _cli("start", run, str(path), "--repo", str(repo))


def _wait_ended(run, tid, timeout=10, pid=None):
    """Wait for the member's session to be over -- a different one than ``pid``
    when a resume replaced it."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and (pid is None or a["pid"] != pid) and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    lines = [x for x in p.read_text().splitlines() if x.strip()]
    return [json.loads(x) for x in lines]


def _kinds(run):
    return [e["kind"] for e in _events(run)]


def _row(run, tid):
    return next(m for m in wave.status(run)["members"] if m["id"] == tid)


def test_an_arm_that_ends_with_uncommitted_work_is_resumed_once_with_a_note(waves):
    """Item 1. The w140 arm: ends ``done`` with one file nobody committed.

    On the base this member is final on the first tick (``no_realrun`` marks
    it), so the first assertion fails there.
    """
    _start("r1", [_task("p1-a1", "PRMD=1 LOOSE=1")], waves["repo"])
    _wait_ended("r1", "p1-a1")
    d = wave.run_dir("r1")
    guard.tick()
    assert not (d / "p1-a1.final").exists(), \
        "a member with uncommitted work was marked final"
    assert (d / "p1-a1.dirty_resumed").exists(), "no dirty_resumed marker"
    assert _kinds("r1").count("dirty_resume") == 1, _kinds("r1")
    ev = next(e for e in _events("r1") if e["kind"] == "dirty_resume")
    assert ev["files"] == ["loose00.txt"], ev
    # The note reached the relaunched session, and it named the file.
    a = _wait_ended("r1", "p1-a1")
    note = (Path(a["worktree"]) / "scratch" / "saw_note").read_text()
    assert "loose00.txt" in note, note
    assert "git commit" in note and "git checkout" in note, note
    assert _kinds("r1").count("dirty_resume") == 1, "the member was resumed twice"


def test_a_member_that_ends_dirty_twice_is_held_and_named(waves):
    """Item 2: the second dirty ending holds it as ``dirty``.

    On the base neither the state nor the marker exists: the member is simply
    final, so the first assertion fails there.
    """
    _start("r2", [_task("p1-a2", "PRMD=1 LOOSE=1")], waves["repo"])
    first = _wait_ended("r2", "p1-a2")
    d = wave.run_dir("r2")
    guard.tick()
    # The first dirty ending is the resume (item 1); it must not be final.
    assert not (d / "p1-a2.final").exists(), \
        "a member with uncommitted work was marked final"
    assert (d / "p1-a2.dirty_resumed").exists(), "not resumed before being held"
    _wait_ended("r2", "p1-a2", pid=first["pid"])
    guard.tick()
    assert not (d / "p1-a2.final").exists(), "held member was marked final"
    assert (d / "p1-a2.dirty").exists(), "no dirty hold marker"
    assert (d / "p1-a2.dirty").read_text().split() == ["loose00.txt"]
    assert _kinds("r2").count("member_dirty") == 1, _kinds("r2")
    row = _row("r2", "p1-a2")
    assert row["state"] == "dirty", row
    assert "final" not in row["marks"]
    assert row["uncommitted"] == ["loose00.txt"], row
    # `wave status`, the verb a person reads, says the same.
    srow = next(m for m in _cli("status", "r2")["members"] if m["id"] == "p1-a2")
    assert srow["state"] == "dirty" and srow["uncommitted"] == ["loose00.txt"], srow
    # The work is not discarded, and it is named where the integrator looks.
    wt = Path(wave.load_state("r2")["agents"]["p1-a2"]["worktree"])
    assert (wt / "loose00.txt").exists(), "the held member's work is gone"
    assert "loose00.txt" in (wt / "scratch" / "UNCOMMITTED.md").read_text()
    # Further ticks keep the hold and stay silent about it.
    guard.tick()
    guard.tick()
    assert _kinds("r2").count("member_dirty") == 1, _kinds("r2")
    assert (d / "p1-a2.dirty").exists() and not (d / "p1-a2.final").exists()
    # A person's resume is the way out; the hold returns if it ends dirty again.
    wave.resume("r2", "p1-a2", "go on", after_stop=False)
    assert not (d / "p1-a2.dirty").exists(), "the resume did not clear the hold"
    _wait_ended("r2", "p1-a2")
    guard.tick()
    assert not (d / "p1-a2.final").exists(), "resumed member marked final"
    assert (d / "p1-a2.dirty").exists()


def test_a_member_with_only_scratch_changes_is_final(waves):
    """Control (green on base AND branch): reports live in scratch/, so a
    worktree whose only changes are there is a finished member.

    The fixture does NOT ignore scratch/, so ``git status`` lists
    ``scratch/notes.md``: if the stage did not exclude scratch/ itself, this
    member would be resumed and held.
    """
    _start("r3", [_task("p2-a1", "PRMD=1 SCRATCHONLY=1")], waves["repo"])
    _wait_ended("r3", "p2-a1")
    d = wave.run_dir("r3")
    guard.tick()
    assert (d / "p2-a1.final").exists(), \
        "a member whose only changes are in scratch/ was held"
    assert not (d / "p2-a1.dirty_resumed").exists()
    assert not (d / "p2-a1.dirty").exists()
    assert "dirty_resume" not in _kinds("r3"), _kinds("r3")


def test_a_member_whose_only_untracked_file_git_ignores_is_final(waves):
    """Item 3's other exclusion (control, green on both sides): a build
    artefact the repository ignores is not work to commit."""
    _start("r4", [_task("p2-a2", "PRMD=1 IGNORED=1")], waves["repo"])
    _wait_ended("r4", "p2-a2")
    d = wave.run_dir("r4")
    guard.tick()
    assert (d / "p2-a2.final").exists(), \
        "a member whose only untracked file is ignored was held"
    assert not (d / "p2-a2.dirty_resumed").exists()


def test_a_member_that_commits_its_work_is_final_as_before(waves):
    """Control (green on base AND branch): committing is the behaviour the new
    check must leave alone."""
    _start("r5", [_task("p2-a3", "PRMD=1 COMMIT=1")], waves["repo"])
    _wait_ended("r5", "p2-a3")
    d = wave.run_dir("r5")
    guard.tick()
    assert (d / "p2-a3.final").exists(), "a member that committed its work was held"
    assert not (d / "p2-a3.dirty_resumed").exists()
    assert _row("r5", "p2-a3")["commits"] == 1, _row("r5", "p2-a3")


def test_more_uncommitted_files_than_any_display_cap_are_all_counted(waves):
    """A count a person reads is not truncated by the display cap.

    ``_DIRTY_SHOWN`` bounds the note a MODEL reads. The marker, the event's
    ``n`` and the note's own remainder count must carry every path, and the
    case uses more files than the cap so a leaking cap shows.
    """
    # 25 files: five more than the note's 20-name cap, so a cap leaking into
    # the counts shows. Written as a literal, not read off the module: a test
    # that imports the constant it checks cannot fail when the constant is
    # what is wrong.
    n, cap = 25, 20
    _start("r6", [_task("p3-a1", f"PRMD=1 LOOSE={n}")], waves["repo"])
    _wait_ended("r6", "p3-a1")
    d = wave.run_dir("r6")
    guard.tick()
    marker = (d / "p3-a1.dirty_resumed").read_text().split()
    assert len(marker) == n, marker
    ev = next(e for e in _events("r6") if e["kind"] == "dirty_resume")
    assert ev["n"] == n, ev
    a = _wait_ended("r6", "p3-a1")
    note = (Path(a["worktree"]) / "scratch" / "saw_note").read_text()
    assert f"and {n - cap} more" in note, note
    assert len([p for p in marker if p.startswith("loose")]) == n, marker
    assert stages._DIRTY_SHOWN == cap, stages._DIRTY_SHOWN


def test_the_composed_briefs_name_work_a_member_left_uncommitted(waves):
    """Item 2's second half: nothing is silently lost.

    The composed integrator AND lander briefs carry the file and the state, so
    the members who inherit the package read where the work is.
    """
    spec = {"packages": [{"id": "p1", "title": "t", "body": "b"}],
            "arms": [{"provider": "p", "model": "m-arm-1"},
                     {"provider": "p", "model": "m-arm-2"}],
            "integrator": {"provider": "p", "model": "m-int"},
            "lander": {"provider": "p", "model": "m-land"},
            "reviewer": {"provider": "p", "model": "m-rev"},
            "fixer": {"provider": "p", "model": "m-fix"},
            "base": "main"}
    spec_path = Path(waves["repo"]) / "r7-spec.json"
    spec_path.write_text(json.dumps(spec))
    tasks_path = Path(waves["repo"]) / "r7-tasks.json"
    out = _cli("compose", "r7", str(spec_path), "--out", str(tasks_path))
    assert out["tasks"] >= 3, out
    tasks = json.loads(tasks_path.read_text())
    by_id = {t["id"]: t for t in tasks}
    for tid in ("p1-int", "zz-land"):
        brief = by_id[tid]["brief"]
        assert "UNCOMMITTED.md" in brief, (tid, brief)
        assert "scratch/arms/" in brief, (tid, brief)
        assert "uncommitted" in brief, (tid, brief)


def test_a_held_arms_files_reach_the_integrator_through_collect(waves):
    """Item 2's second half, measured on the files.

    The held arm's ``scratch/UNCOMMITTED.md`` is carried by the product's own
    ``collect`` (``wave._copy_in``) into the integrator's
    ``scratch/arms/<arm>/`` -- so the brief above points at something real.
    """
    arm = _task("p4-a1", "PRMD=1 LOOSE=1")
    _start("r8", [arm], waves["repo"])
    first = _wait_ended("r8", "p4-a1")
    guard.tick()
    assert not (wave.run_dir("r8") / "p4-a1.final").exists(), \
        "a member with uncommitted work was marked final"
    _wait_ended("r8", "p4-a1", pid=first["pid"])
    guard.tick()
    assert (wave.run_dir("r8") / "p4-a1.dirty").exists()
    integ = _task("p4-int", "PRMD=1", after=["r8/p4-a1"], collect=["r8/p4-a1"])
    _start("r8", [arm, integ], waves["repo"])
    _wait_ended("r8", "p4-int")
    int_wt = Path(wave.load_state("r8")["agents"]["p4-int"]["worktree"])
    collected = int_wt / "scratch" / "arms" / "p4-a1" / "UNCOMMITTED.md"
    assert collected.exists(), sorted(
        str(p.relative_to(int_wt)) for p in (int_wt / "scratch").rglob("*"))
    assert "loose00.txt" in collected.read_text()
    # And the package row says what became of it.
    pkg = next(p for p in wave.status("r8")["packages"] if p["package"] == "p4")
    assert pkg["arms"][0]["dirty"] is True, pkg
