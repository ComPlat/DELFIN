"""A member held for a dirty worktree is announced, told where copies belong,
and never held for a copy of the tree it made for a red/green comparison.

Backlog 31, measured 2026-12-06: a lander and an integrator each left
``.green-*/``, ``.redbase-*/``, ``.control/`` and ``.draft/`` -- copies of the
whole tree made to run one suite on the fixed and on the base code -- inside
their own worktrees. Their sessions ended, the stage read the copies as
uncommitted work, resumed each member once, and then held both as ``dirty``
for hours. Nobody was told: the hold was in ``wave status`` and in the run's
event log, and no person reads either on a schedule.

The guarantees, through the product entry points only -- ``delfin-agent swarm
wave`` (``cli_swarm.main``) starts the members, ``guard.tick()`` is the one
pass ``delfin-agent swarm wave tick`` reaches:

  1. a directory that is a COPY OF THE TREE (it carries the repository's own
     top-level names) is moved, never deleted, under
     ``scratch/moved-out-of-the-tree/`` with one ``tree_copy_moved`` event and
     a ``scratch/MOVED.md`` note; a member whose only loose paths were copies
     then ends normally instead of being held. Every file of the copy is still
     there afterwards;
  2. a real dirty ending still holds the member exactly as before -- the move
     must not disarm the hold. A directory that merely looks unusual but is
     not a copy (one unrelated file in it) stays counted as work;
  3. the HOLD raises exactly ONE attention item naming the run, the member and
     the paths, filed through the same seam every other swarm alert uses;
  4. the resume note a dirty member receives names ``scratch/`` and a base copy
     placed OUTSIDE the worktree -- the instruction the item exists to give.

RED on the base, for the reason each test states. The copies are made by the
stand-in member itself, so what is measured is the stage's answer to a tree
that really carries them.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, stages, wave

#: A stand-in member: no model, no network. The words in its brief say what it
#: does to its worktree. A ``saw_note`` under ``scratch/`` is how a test proves
#: the resume note reached the relaunched session.
_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
words = dict(w.split("=", 1) for w in brief.split() if "=" in w)
if "Your worktree has uncommitted changes" in brief:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/saw_note", "w").write(brief)
if "COPY" in words and not os.path.exists("scratch/copy-made"):
    # A copy of the tree, the way the field cases made one: the repository's
    # own top-level entries, copied whole (directories included). Made ONCE:
    # the field copies were made while the member worked, not by its resume,
    # and a resume that remade one would be a different case.
    os.makedirs("scratch", exist_ok=True)
    open("scratch/copy-made", "w").write("1\n")
    names = [n for n in subprocess.run(["git", "ls-tree", "--name-only", "HEAD"],
                                       capture_output=True, text=True).stdout.split()
             if "/" not in n]
    import shutil
    for i in range(int(words["COPY"])):
        d = ".green-%d" % i
        os.makedirs(d, exist_ok=True)
        for n in names:
            if os.path.isdir(n):
                shutil.copytree(n, os.path.join(d, n))
            elif os.path.isfile(n):
                open(os.path.join(d, n), "w").write(open(n).read())
if "OCCUPY" in words:
    # Something is ALREADY at where one copy would be moved to: the move must
    # refuse rather than let rename(2) replace it. An EMPTY directory is the
    # case that matters -- rename(2) silently replaces one, so a move that
    # dropped its own "already exists" refusal would look successful and the
    # copy it overwrote would be gone.
    os.makedirs("scratch/moved-out-of-the-tree/" + words["OCCUPY"], exist_ok=True)
if "LOOKALIKE" in words:
    # A directory that is NOT a copy: one file, a name the tree does not have.
    os.makedirs("notes-dir", exist_ok=True)
    open("notes-dir/notes.md", "w").write("working notes\n")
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
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}],
                  "text": "brief was: " + brief[:200]}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members.

    ``scratch/`` is deliberately NOT in this repository's ``.gitignore`` (the
    sibling suite's reason): with it ignored, ``git status`` would already hide
    the reports and the stage's own ``scratch/`` exclusion could not be
    observed. ``build/`` IS ignored.

    ``guard._attention`` is NOT stubbed here, unlike the sibling suite: the
    attention item is what item 3 is about. ``Path.home`` is patched, so the
    real inbox lands in the tmp directory and never in a person's ``~/.delfin``.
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
    (repo / "delfin").mkdir()
    (repo / "delfin" / "core.py").write_text("x = 1\n")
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
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(stages, "ERROR_RESUME_AFTER_S", 0)
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    return {"root": root, "repo": repo, "home": home}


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
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _kinds(run):
    return [e["kind"] for e in _events(run)]


def _row(run, tid):
    return next(m for m in wave.status(run)["members"] if m["id"] == tid)


def _inbox(home) -> list[dict]:
    """Every event in the REAL attention inbox the tick wrote to."""
    p = Path(home) / ".delfin" / "attention_inbox.jsonl"
    if not p.exists():
        return []
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def test_a_copy_of_the_tree_is_moved_under_scratch_and_never_held(waves):
    """Item 1. The 2026-12-06 case: a member ends carrying a copy of the tree.

    It is moved under ``scratch/moved-out-of-the-tree/``, every file of it is
    still there, one ``tree_copy_moved`` event says so, and the member is
    FINAL -- it is not resumed and not held, because a copy is not work.

    On the base the copy counts as an uncommitted path: the member is resumed
    (``.dirty_resumed`` exists) and is not final, so the first assertion fails
    there. On its second ending the base holds it as ``dirty`` instead.
    """
    _start("r1", [_task("p1-a1", "PRMD=1 COPY=1")], waves["repo"])
    _wait_ended("r1", "p1-a1")
    d = wave.run_dir("r1")
    guard.tick()
    assert (d / "p1-a1.final").exists(), \
        "a member whose only loose path was a copy of the tree was not final"
    assert not (d / "p1-a1.dirty_resumed").exists(), \
        "a copy of the tree was read as work to commit"
    assert _kinds("r1").count("tree_copy_moved") == 1, _kinds("r1")
    ev = next(e for e in _events("r1") if e["kind"] == "tree_copy_moved")
    assert ev["moved"] == [".green-0"], ev
    assert ev["to"] == "scratch/moved-out-of-the-tree", ev
    # Nothing was deleted: the copy is where the event says it is, with its
    # files, and the note tells the member where to look.
    wt = Path(wave.load_state("r1")["agents"]["p1-a1"]["worktree"])
    moved = wt / "scratch" / "moved-out-of-the-tree" / ".green-0"
    assert moved.is_dir(), sorted(str(p.relative_to(wt)) for p in wt.iterdir())
    assert (moved / "README").read_text() == "r\n"
    assert (moved / "delfin" / "core.py").exists()
    assert not (wt / ".green-0").exists(), "the copy was left in the tracked tree"
    assert ".green-0" in (wt / "scratch" / "MOVED.md").read_text()


def test_a_lookalike_directory_is_still_work_and_still_holds(waves):
    """Control (green on base AND branch): the move must not disarm the hold.

    ``notes-dir/one-file.md`` is a directory a member made and did not commit;
    it carries none of the tree's top-level names, so it is work. The member is
    resumed once and then held, exactly as before -- and nothing is moved.
    """
    _start("r2", [_task("p2-a1", "PRMD=1 LOOKALIKE=1")], waves["repo"])
    first = _wait_ended("r2", "p2-a1")
    d = wave.run_dir("r2")
    guard.tick()
    assert not (d / "p2-a1.final").exists(), \
        "a member with a real uncommitted directory was marked final"
    assert (d / "p2-a1.dirty_resumed").exists(), "no dirty_resumed marker"
    _wait_ended("r2", "p2-a1", pid=first["pid"])
    guard.tick()
    assert (d / "p2-a1.dirty").exists(), "no dirty hold for real work"
    assert "tree_copy_moved" not in _kinds("r2"), _kinds("r2")
    wt = Path(wave.load_state("r2")["agents"]["p2-a1"]["worktree"])
    assert (wt / "notes-dir" / "notes.md").exists(), "a member's work was moved"


def test_a_dirty_hold_is_announced_once_and_names_the_member(waves):
    """Item 2. The hold files exactly ONE attention item into the real inbox.

    On the base the hold is taken silently: the member is ``dirty`` in
    ``wave status`` and the inbox is empty, so the count assertion fails there.

    The item names the run and the member (so a person knows which held member
    to resume) and the paths (so they know what is in it).
    """
    _start("r3", [_task("p3-a1", "PRMD=1 LOOSE=1")], waves["repo"])
    first = _wait_ended("r3", "p3-a1")
    d = wave.run_dir("r3")
    guard.tick()
    _wait_ended("r3", "p3-a1", pid=first["pid"])
    guard.tick()
    assert (d / "p3-a1.dirty").exists(), "the member was not held"
    items = [e for e in _inbox(waves["home"]) if "r3/p3-a1" in e.get("title", "")]
    assert len(items) == 1, \
        f"the dirty hold filed {len(items)} attention item(s), expected 1: " \
        f"{[e.get('title') for e in _inbox(waves['home'])]}"
    item = items[0]
    assert item["kind"] == "session_state", item
    assert "held as dirty" in item["title"], item
    assert "loose00.txt" in item["detail"], item
    # Further ticks keep the hold and do not re-announce it: one item per hold,
    # not one per tick (the tick runs every 60 s).
    guard.tick()
    guard.tick()
    again = [e for e in _inbox(waves["home"]) if "r3/p3-a1" in e.get("title", "")]
    assert len(again) == 1, [e.get("title") for e in again]


def test_the_resume_note_says_where_a_copy_of_the_tree_belongs(waves):
    """Item 3. The note a dirty member is resumed with says where copies go.

    The field case's members made their copies in the worktree because nothing
    told them where else to put one. The note now names ``scratch/`` (ignored,
    never counted) and a base copy placed OUTSIDE the worktree.

    On the base the note says only "commit or discard": neither ``scratch/``
    nor the outside-the-tree route appears, so these assertions fail there.
    """
    _start("r4", [_task("p4-a1", "PRMD=1 LOOSE=1")], waves["repo"])
    _wait_ended("r4", "p4-a1")
    guard.tick()
    a = _wait_ended("r4", "p4-a1")
    note = (Path(a["worktree"]) / "scratch" / "saw_note").read_text()
    assert "scratch/" in note, \
        f"the resume note does not name scratch/ as the place for such copies: {note!r}"
    assert "OUTSIDE" in note, f"the note does not say to keep a base copy outside: {note!r}"
    assert "enter_worktree" in note, \
        f"the note names no route to a copy outside the tree: {note!r}"
    assert "git archive" in note, \
        f"the note names no plain copy command for a base comparison: {note!r}"
    # The old instructions are still there: the note adds a route, it does not
    # replace the one that already worked.
    assert "git commit" in note and "git checkout" in note, note


def test_a_member_that_commits_its_work_is_final_and_announces_nothing(waves):
    """Control (green on base AND branch): committing is untouched by all this.

    No move, no resume, no hold, and no attention item -- the new announcement
    must not fire for a member that did its job.
    """
    _start("r5", [_task("p5-a1", "PRMD=1 COMMIT=1")], waves["repo"])
    _wait_ended("r5", "p5-a1")
    d = wave.run_dir("r5")
    guard.tick()
    assert (d / "p5-a1.final").exists(), "a member that committed its work was held"
    assert not (d / "p5-a1.dirty_resumed").exists()
    assert not (d / "p5-a1.dirty").exists()
    assert "tree_copy_moved" not in _kinds("r5"), _kinds("r5")
    assert "member_dirty" not in _kinds("r5"), _kinds("r5")
    assert _inbox(waves["home"]) == [], [e.get("title") for e in _inbox(waves["home"])]
    assert _row("r5", "p5-a1")["commits"] == 1, _row("r5", "p5-a1")


def test_a_copy_beside_real_work_is_moved_and_the_work_still_holds(waves):
    """A member that carries BOTH is moved for the copy and held for the work.

    This is the case the move must get exactly right: the copy goes, the real
    file stays and holds the member, and the hold still announces itself. On
    the base the copy is still counted as work too, so ``moved`` is empty and
    the event assertion fails there.
    """
    _start("r6", [_task("p6-a1", "PRMD=1 COPY=1 LOOSE=1")], waves["repo"])
    first = _wait_ended("r6", "p6-a1")
    d = wave.run_dir("r6")
    guard.tick()
    assert _kinds("r6").count("tree_copy_moved") == 1, _kinds("r6")
    # The resumed note names the real file only -- the copy is not its business.
    a = _wait_ended("r6", "p6-a1", pid=first["pid"])
    note = (Path(a["worktree"]) / "scratch" / "saw_note").read_text()
    assert "loose00.txt" in note, note
    assert ".green-0" not in note, note
    guard.tick()
    assert (d / "p6-a1.dirty").exists(), "real work beside a copy was not held"
    assert (d / "p6-a1.dirty").read_text().split() == ["loose00.txt"]
    wt = Path(wave.load_state("r6")["agents"]["p6-a1"]["worktree"])
    assert (wt / "loose00.txt").exists(), "the member's real work is gone"
    assert (wt / "scratch" / "moved-out-of-the-tree" / ".green-0" / "README").exists()



def test_a_copy_whose_destination_is_taken_stays_where_it_is(waves):
    """Item 1b: a move that cannot happen must leave the copy, not lose it.

    The member carried two copies and something already sits at the
    destination of the second. ``member_files.rename_dir`` refuses a taken
    destination rather than let ``rename(2)`` replace it, the stage treats the
    refusal as "left where it is", and the path is STILL COUNTED as work, so
    the hold says what it always said. The empty directory already there is
    the case that matters: ``rename(2)`` replaces an empty directory
    silently, so a move that dropped its own refusal would report success and
    the copy it displaced would be gone.

    Red on the base for the reason item 1 states: there is no move there at
    all, so the first copy is never moved and the two assertions about where
    the copies are point at paths that do not exist.
    """
    _start("r7", [_task("p7-a1", "PRMD=1 COPY=2 OCCUPY=.green-1")], waves["repo"])
    first = _wait_ended("r7", "p7-a1")
    d = wave.run_dir("r7")
    guard.tick()
    # The move that could happen happened: one event, naming only that copy.
    ev = [e for e in _events("r7") if e["kind"] == "tree_copy_moved"]
    assert len(ev) == 1, _kinds("r7")
    assert ev[0]["moved"] == [".green-0"], ev[0]
    wt = Path(wave.load_state("r7")["agents"]["p7-a1"]["worktree"]) 
    moved = wt / "scratch" / "moved-out-of-the-tree"
    assert (moved / ".green-0" / "README").read_text() == "r\n", \
        "the copy that could be moved was not moved there"
    # The one whose destination was taken is still in the tree, whole.
    assert (wt / ".green-1" / "README").read_text() == "r\n", \
        "a copy whose destination was taken was lost"
    assert (wt / ".green-1" / "delfin" / "core.py").exists(), \
        "the displaced copy lost its files"
    # ... and is still work: the member is resumed for it, not called final.
    assert not (d / "p7-a1.final").exists(), \
        "a copy whose move was refused was called final, so the hold is gone"
    a = _wait_ended("r7", "p7-a1", pid=first["pid"])
    note = (Path(a["worktree"]) / "scratch" / "saw_note").read_text()
    assert ".green-1" in note, note
    assert ".green-0" not in note, note
    guard.tick()
    assert (d / "p7-a1.dirty").exists(), "the refused copy stopped being held"
    assert (d / "p7-a1.dirty").read_text().split() == [".green-1/"]


def test_a_directory_move_refuses_a_source_that_is_not_a_directory():
    """Item 2: ``rename_dir`` says no to a source that is not a directory.

    The stage only ever hands it a directory (``_is_a_copy_of_the_tree``
    looks for two of the tree's own top-level names), so this refusal is the
    function's own contract rather than a path the product reaches today. It
    is asserted because the function is the thing that must never lose a
    file: with the refusal gone, ``os.rename`` moves whatever is at the name,
    and a caller that believed the name was a tree would be told nothing.

    Red on the base because ``member_files.rename_dir`` does not exist there.
    """
    from delfin.agent.swarm import member_files

    wt = Path(tempfile.mkdtemp())
    try:
        (wt / "a-file").write_text("work\n")
        # A TOP-LEVEL destination: the walk opens every INTERMEDIATE component,
        # so a destination under a directory that does not exist yet fails the
        # destination walk before the source is ever judged (measured: a plain
        # FileNotFoundError on 'scratch'). That is a different refusal, and not
        # the one this test is about.
        with pytest.raises(member_files.MemberPathRefused) as err:
            member_files.rename_dir(wt, "a-file", "moved")
        assert "is not a directory" in str(err.value), str(err.value)
        # Nothing moved: the file is where it was and the destination is not
        # there. This is the half a refusal alone would not prove.
        assert (wt / "a-file").read_text() == "work\n"
        assert not (wt / "moved").exists()
    finally:
        import shutil
        shutil.rmtree(wt, ignore_errors=True)
