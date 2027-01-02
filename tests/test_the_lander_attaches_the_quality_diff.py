"""The lander attaches the ``quality diff`` to the PR it opens.

``land()`` built the PR body from scratch/PR.md and nothing else: a
reviewer saw the author's prose and no measurement of what the branch did
to reachability, dead names or the touched files. The package's own
report tool prints exactly that text; the lander now appends it, through
``delfin.agent.quality.diff_revs_text`` -- the same function the
``delfin-agent quality diff`` command renders with, so the reviewer and
the person at a terminal see one instrument's answer, not two.

The test drives the product entry point (``land.main`` -- what
``delfin-agent swarm wave land --push`` reaches) with the external
boundaries stubbed the way the existing land tests stub them: push, forge
lookup, and ``gh`` replaced, and the ``gh pr create`` argv captured. The
assertion reads the ``--body-file`` the lander wrote: it must carry the
``## quality diff`` section and the diff's real header lines. On
origin/main the same call opens a PR whose body is only the member's text
-- red for the named reason, and a control test shows a refused branch
still writes no attachment.

The temp body file is read INSIDE the stubbed sh call because the lander
removes it immediately after gh returns; that is the lander's own
contract (0600 file outside the worktree, deleted afterwards), not a
fixture shortcut.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

PERSON = "person@example.org"
AGENT = "330454853+delfin-agent@users.noreply.github.com"
RUN = "night9"
TID = "n9a"

_OLD_TEST = "def test_already_passing():\n    assert True\n"

#: The scan is defined on a population; the worktree has to BE one for the
#: attached section to be a measurement rather than "not measured".
FILLER_N = 320


def _filler_source() -> str:
    lines = ['"""filler: reached through one dispatch dict"""', ""]
    for i in range(FILLER_N):
        lines.append(f"def reached_{i}():")
        lines.append(f"    return {i}")
        lines.append("")
    lines.append("DISPATCH = {")
    for i in range(FILLER_N):
        lines.append(f'    "reached_{i}": reached_{i},')
    lines.append("}")
    lines.append("")
    return "\n".join(lines)
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A real one-repo fixture: base commit + branch commit, run dir, all
    paths redirected. review_gate stubbed to pass, like the land-gate
    tests -- otherwise the refusal comes from the reviewer and the body
    is never assembled on either side."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path), "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    # The diff the lander attaches is a MEASURED one only for a tree that is
    # the population the scan is defined on (module-level callables above
    # ``commit_metrics._MIN_DEFINITIONS``): a worktree of two files would
    # give "not measured" and the section would say so instead of the
    # contract lines these tests read.
    (wt / "delfin" / "agent").mkdir(parents=True)
    (wt / "tests" / "fixtures").mkdir()
    (wt / "delfin" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    (wt / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text("")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    # The caged runner of the member's tests is an external process
    # boundary (bubblewrap): stubbed to green, the same way the land-gate
    # tests stub review_gate. Nothing this test is about lives in it.
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda py, tree, tests, **k: (True, "stubbed green"))
    monkeypatch.setattr(pr_bot, "proof_refusal", lambda *a, **k: "")
    monkeypatch.setattr(pr_bot, "test_duty",
                        lambda *a, **k: {"ran": [], "notes": "stubbed"})
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent:
                        (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


class _Proc:
    returncode = 0
    stdout = "https://forge.example/pull/1\n"
    stderr = ""


@pytest.fixture
def fake_gh(monkeypatch):
    """Push and gh stubbed at the module's external boundary; the argv and
    the body-file CONTENT the lander handed gh are captured."""
    seen = {"push": 0, "gh": None, "body": None}

    def fake_push(repo, local, branch):
        seen["push"] += 1
        return _Proc()

    def fake_sh(args, cwd=None, timeout=1800):
        args = list(args)
        if args[:3] == ["gh", "pr", "create"]:
            seen["gh"] = args
            i = args.index("--body-file")
            seen["body"] = open(args[i + 1], encoding="utf-8").read()
        return _Proc()

    monkeypatch.setattr(pr_bot, "_push", fake_push)
    monkeypatch.setattr(pr_bot, "sh", fake_sh)
    monkeypatch.setattr(pr_bot, "_forge_repo", lambda repo: "owner/name")
    return seen


def _write_ready_pr(swarm):
    body = ("a package row\n\n"
            "| package | test | realrun | decision |\n"
            "|---|---|---|---|\n"
            "| q3 | `tests/test_new.py` | inline-xyz | done |\n")
    (swarm["wt"] / "scratch" / "PR.md").write_text("# a title\n\n" + body)


def test_the_opened_pr_body_carries_the_quality_diff(swarm, fake_gh):
    """GREEN on the branch / RED on the base. Input that would fail it: a
    lander that never appends -- then the body is the member's text and
    the marker is absent (that is the base's behaviour, measured)."""
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    assert fake_gh["push"] == 1, "the fixture never reached the push gate"
    assert fake_gh["gh"] is not None, "gh pr create was never called"
    body = fake_gh["body"]
    assert "## quality diff" in body, body[-400:]
    # The diff's own contract lines (render_diff headers), not prose.
    assert "improved (unreached -> reached):" in body, body[-600:]
    assert "regressed (reached -> unreached):" in body
    assert "## coverage of touched files" in body
    # The member's own text survived the attachment.
    assert "a title" not in body          # title goes via --title, not body
    assert "a package row" in body


def test_quality_diff_also_lands_in_the_worktree_copy(swarm, fake_gh):
    """The same text is kept at scratch/QUALITY_DIFF.md through
    member_files, so a reviewer can read it without the forge."""
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    qd = swarm["wt"] / "scratch" / "QUALITY_DIFF.md"
    assert qd.is_file()
    assert "improved (unreached -> reached):" in qd.read_text()


def test_a_refused_branch_writes_no_attachment(swarm, fake_gh, monkeypatch):
    """CONTROL, green on both sides: a refused branch never reaches the
    body assembly, so no QUALITY_DIFF.md appears and gh is not called. If
    the attachment ran before the gate, this goes red."""
    monkeypatch.setattr(pr_bot, "proof_refusal",
                        lambda *a, **k: "q3: no proof (stubbed refusal)")
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    assert fake_gh["gh"] is None
    assert not (swarm["wt"] / "scratch" / "QUALITY_DIFF.md").exists()


def test_the_quality_diff_of_a_member_worktree_is_read_in_the_run_repository(
        swarm, fake_gh, monkeypatch):
    """A member's worktree names its common directory in a file the member
    can write: read there, the base side of the diff is whatever base the
    member planted. The diff is taken in the run's repository, of the
    commit the worktree stands at."""
    from delfin.agent import quality
    repo = swarm["wt"]
    _git("branch", f"wave/{RUN}/{TID}", cwd=repo)
    _git("checkout", "-q", "--detach", "origin/main", cwd=repo)
    wt = swarm["root"] / RUN / TID
    _git("worktree", "add", "-q", str(wt), f"wave/{RUN}/{TID}", cwd=repo)
    (swarm["root"] / RUN / "state.json").write_text(json.dumps({
        "repo": str(repo), "agents": {TID: {
            "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
            "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))
    (wt / "scratch").mkdir(exist_ok=True)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    swarm = {**swarm, "wt": wt}
    seen = []
    real = quality.diff_revs_text

    def spy(where, base_rev, head_rev, **kw):
        seen.append((str(where), head_rev))
        return real(where, base_rev, head_rev, **kw)

    monkeypatch.setattr(quality, "diff_revs_text", spy)
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    head = _git("rev-parse", "HEAD", cwd=wt).strip()
    assert seen == [(str(repo), head)]
    assert "improved (unreached -> reached):" in fake_gh["body"]
