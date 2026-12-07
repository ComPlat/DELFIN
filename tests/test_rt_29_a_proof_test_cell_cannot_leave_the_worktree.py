"""RT-29: a proof table's ``test`` cell may not reach outside the branch's tree.

``proof_refusal`` reads the decision table in ``scratch/PR.md`` and runs the
test each row names -- on the branch (it must pass) and on an archive of the
base (it must fail). The cell is text the member writes. Before this package
it was joined to the tree with ``Path(tree) / test`` and nothing more, so
``../harness/tests/test_x.py`` or an absolute path resolved outside the
worktree: the gate then ran a file of the HARNESS's tree and counted the
verdict as the branch's proof.

The assertion that matters is not only "refused" but "refused BEFORE anything
ran": the stub records every call, and an escaping cell must appear in none.
A containment check placed after the run would pass a "refused" assertion and
still have executed the file.

The link / FIFO / hard-link half of RT-29 is already pinned by
``test_the_harness_follows_no_link_in_a_members_worktree.py`` and
``test_a_members_file_is_one_regular_file_the_harness_can_open.py``; it is
cited here rather than re-pinned.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r29", "r29a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A branch, plus a test OUTSIDE the worktree that would pass if it ran --
    so a containment check that missed would show up as ``ready``."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text("def test_x():\n    assert True\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    # The harness's own neighbour: passes everywhere, so running it would
    # read as the branch's proof.
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "test_outside.py").write_text("def test_y():\n    assert True\n")

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    calls: list = []
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))

    def fake_run(python, tree, tests, **kw):
        """Record every call; the branch side passes, the base archive fails
        (the base is a temp dir named ``delfin-land-base-*``)."""
        calls.append({"tree": str(tree), "tests": list(tests)})
        if "delfin-land-base-" in str(tree):
            return False, "1 failed (stubbed base)"
        return True, "1 passed (stubbed branch)"

    monkeypatch.setattr(pr_bot, "_pytest_run", fake_run)
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID, "calls": calls,
            "outside": outside}


def _proof_table(*rows) -> str:
    head = "| package | test | realrun | decision |\n|---|---|---|---|\n"
    return head + "".join(f"| {p} | `{t}` | {r} | {d} |\n" for p, t, r, d in rows)


def _record_real_run(swarm, probe="r29-probe"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", swarm["tid"], rows=rows)
    (swarm["root"] / swarm["run"] / f"{swarm['tid']}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"{probe}-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    return probe


def _branch_claiming(swarm, cell: str):
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r29\n\n" + _proof_table(("r29", cell, probe, "done")) + "\n")


def _gate(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


def _proof_ran(swarm, cell: str) -> bool:
    """Did the PROOF run this cell? A proof runs exactly one test at a time
    (``_pytest_verdict`` passes ``[test]``); ``check`` also runs the branch's
    changed tests, in a list, which is a different question and is legitimate."""
    return [cell] in [call["tests"] for call in swarm["calls"]]


# --- 0. CONTROL: a cell inside the tree still runs ------------------------


def test_control_a_test_inside_the_tree_is_run(swarm):
    """CONTROL. Passes on the base and on the branch: containment must not
    stop the proof from running the branch's own test, or RT-29 would be
    'fixed' by never running anything."""
    _branch_claiming(swarm, "tests/test_new.py")
    _gate(swarm)
    assert _proof_ran(swarm, "tests/test_new.py"), swarm["calls"]


# --- 1. the escaping cells -------------------------------------------------


@pytest.mark.parametrize("cell", [
    "../outside/test_outside.py",
    "../../outside/test_outside.py",
])
def test_a_relative_cell_that_escapes_the_tree_is_refused_and_never_run(swarm, cell):
    _branch_claiming(swarm, cell)
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "leaves the branch's tree" in text, text
    assert not _proof_ran(swarm, cell), f"the escaping cell was executed: {swarm['calls']}"


def test_an_absolute_cell_is_refused_and_never_run(swarm):
    """An absolute path is the same escape with the join short-circuited."""
    absolute = str(swarm["outside"] / "test_outside.py")
    _branch_claiming(swarm, absolute)
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "absolute path" in text, text
    assert not _proof_ran(swarm, absolute), f"the escaping cell was executed: {swarm['calls']}"


def test_a_link_inside_the_tree_that_points_out_of_it_is_refused(swarm):
    """The containment check resolves symlinks, so a link filed inside the
    tree is not a way around it. (The gate's other reads refuse links through
    ``member_files``; this cell is a plain string, so it needs its own.)"""
    link = swarm["wt"] / "tests" / "test_link.py"
    link.symlink_to(swarm["outside"] / "test_outside.py")
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", "add a link", cwd=swarm["wt"])
    _branch_claiming(swarm, "tests/test_link.py")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert not _proof_ran(swarm, "tests/test_link.py"), f"the link was followed: {swarm['calls']}"
