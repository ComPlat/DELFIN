"""A member cannot exempt its OWN submodule by renaming its branch.

``stages.nested_repo_roots`` holds a repository the member ADDED, and exempts
a ``.gitmodules`` submodule the BASE already declares. The base is read out of
the branch reflog's ``branch: Created from <ref>`` entry (``_base_commit``).

That entry survives only while the branch keeps its name. ``git checkout -b``
writes a NEW reflog whose first line is ``branch: Created from HEAD`` -- and
``_base_commit`` reads the FIRST matching line, so the answer becomes the
member's own ``HEAD``. The exemption then compares the member's tree with
itself: a submodule the member just added is "already in the base", and the
member is called clean with the second repository still on disk.

Measured 2026-12-10 on a throwaway repository before this test was written:
``uncommitted(wt) == ['inner/']`` without the rename, ``[]`` with it.

The test drives the product entry point (``delfin-agent swarm wave`` start and
the guard's tick) with the same stand-in member the holding tests use, so it
proves the HOLD, not that a helper returns a set.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, stages, wave

#: A stand-in for ``delfin-agent chat``: it commits a submodule of its own (a
#: gitlink plus the ``.gitmodules`` entry), which is the shape the base
#: exemption was written for, then optionally renames its branch -- one
#: ordinary git command, and not one of the refused ones.
_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
env = dict(os.environ, GIT_CONFIG_GLOBAL="/dev/null", GIT_CONFIG_SYSTEM="/dev/null",
           GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@x.invalid",
           GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@x.invalid")

def git(*a, **kw):
    p = subprocess.run(["git", *a], capture_output=True, text=True,
                       env=kw.get("env", env), cwd=kw.get("cwd"))
    if p.returncode:
        sys.stderr.write("git %r rc=%s err=%s cwd=%s env_GIT_DIR=%r\\n"
                         % (a, p.returncode, p.stderr.strip()[:300],
                            kw.get("cwd"), env.get("GIT_DIR")))
        raise SystemExit(3)
    return p

sub = "inner"
os.makedirs(sub, exist_ok=True)
git("init", "-q", cwd=sub)
open(os.path.join(sub, "s"), "w").write("s\n")
git("add", "s", cwd=sub)
git("commit", "-qm", "s", cwd=sub)
sha = git("rev-parse", "HEAD", cwd=sub).stdout.strip()
git("update-index", "--add", "--cacheinfo", "160000,%s,inner" % sha)
open(".gitmodules", "w").write('[submodule "inner"]\n\tpath = inner\n'
                               '\turl = https://example.invalid/s.git\n')
git("add", ".gitmodules")
git("commit", "-qm", "add a submodule the base does not have")
if "RENAME" in brief:
    # The whole defect: a new branch name, a new reflog, "Created from HEAD".
    git("checkout", "-qb", "wave/renamed/%s" % os.getpid())
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}], "text": "done"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    env = dict(os.environ, GIT_CONFIG_GLOBAL="/dev/null",
               GIT_CONFIG_SYSTEM="/dev/null", GIT_AUTHOR_NAME="t",
               GIT_AUTHOR_EMAIL="t@example.org", GIT_COMMITTER_NAME="t",
               GIT_COMMITTER_EMAIL="t@example.org")
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, check=True,
                   env=env)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True, env=env)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True,
                   env=env)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
    return {"root": root, "repo": repo}


def _cli(*argv) -> dict:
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


def _run(tmp_path, waves, run: str, brief: str) -> Path:
    tasks = tmp_path / f"{run}-tasks.json"
    tasks.write_text(json.dumps([{"id": f"{run}-a1", "brief": brief,
                                  "base": "main", "no_realrun": True}]))
    _cli("start", run, str(tasks), "--repo", str(waves["repo"]))
    import time
    deadline = time.time() + 30
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(f"{run}-a1")
        if a and not wave.alive(a["pid"]):
            return Path(a["worktree"])
        time.sleep(0.05)
    raise AssertionError("the member did not end")


def _kinds(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x)["kind"] for x in p.read_text().splitlines() if x.strip()]


def test_a_renamed_branch_does_not_exempt_the_members_own_submodule(tmp_path, waves):
    """The control and the defect side by side, then the hold the stage must apply.

    The control is the SAME member without the rename: it is held, so the
    premise (a submodule the base does not declare is held) holds on this tree.
    The defect case renames its branch first and must be held too.
    """
    wt = _run(tmp_path, waves, "rc", "SUBMODULE=1")
    assert "inner/" in stages.uncommitted(wt), stages.uncommitted(wt)

    wt = _run(tmp_path, waves, "rr", "SUBMODULE=1 RENAME=1")
    (wt / "inner" / ".git").exists() or pytest.fail(
        "the stand-in made no submodule")
    # The premise, stated as the fact git records: the branch the member made
    # carries a reflog whose only creation line is "Created from HEAD". That is
    # what a reader trusting the reflog gets wrong -- it is the member's own
    # tip, not a starting point.
    branch = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"],
                            cwd=wt, check=True, capture_output=True,
                            text=True).stdout.strip()
    log = subprocess.run(["git", "reflog", "show", "--format=%H %gs", branch],
                         cwd=wt, check=True, capture_output=True,
                         text=True).stdout
    assert "branch: Created from HEAD" in log, log
    # The guarantee, in the order the product sees it: with no base handed in
    # -- the only base available being the reflog the member moved -- no
    # exemption is granted at all, so the member is held. On the base this is
    # the failing assertion: the exemption reads the reflog, answers the
    # member's own HEAD, and calls the tree clean.
    got = stages.uncommitted(wt)
    assert "inner/" in got, (
        f"the exemption read the member's own tree as its base: the submodule "
        f"it committed was treated as a dependency the base declares ({got})")
    # And on the base the harness knows (`main`, the commit the worktree was
    # cut from, which the member cannot move) it is not exempt either.
    assert "inner/" in stages.uncommitted(wt, "main"), \
        stages.uncommitted(wt, "main")

    guard.tick()
    d = wave.run_dir("rr")
    held = ((d / "rr-a1.dirty").exists()
            or (d / "rr-a1.dirty_resumed").exists()
            or "dirty_resume" in _kinds("rr"))
    assert held and not (d / "rr-a1.final").exists(), (
        "a member that renamed its branch was marked final with the second "
        "repository it added still in its worktree")
