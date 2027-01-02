"""A member's file is one regular file the harness can open -- or nothing.

Round four on ``member_files`` (2026-11-29). Reproduced before the fix: a
FIFO at ``scratch/LANDING.txt`` blocked the open itself, so ``land()``
hung on every pass; a hard link to a file of the harness's is a regular
file and was written through; a NUL in the path raised ``ValueError``
instead of the refusal every caller catches. Three more harness-side
paths still read or wrote a member's tree directly: ``mcp_server.h_review``
(PR.md and the real-run summary to the MCP client), ``launch.
write_member_settings`` (``.delfin/settings.json`` on every launch into an
existing worktree), ``friction._sources``/``sweep`` (the real-run logs,
run live by the tick). And the PR body went to ``gh`` from a file in the
member's tree, which a running member could swap for a link.

Now: every open is ``O_NOFOLLOW|O_NONBLOCK`` and checked on the
descriptor (``S_ISREG``; one link for a write; ``ftruncate`` only after
the checks), those three sites go through ``member_files``, the body goes
to ``gh`` from a 0600 file of the harness's outside the worktree, and a
member whose process is still running is not landed this pass.
"""
from __future__ import annotations

import json
import os
import stat
import subprocess
import threading
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import friction, land as pr_bot, launch, mcp_server, member_files, run_gate, wave


def _within(seconds: float, fn):
    """``fn()``'s result or exception, or a failure when it does not return."""
    box: dict = {}

    def run():
        try:
            box["value"] = fn()
        except BaseException as exc:  # noqa: BLE001 - reported to the test
            box["exc"] = exc

    th = threading.Thread(target=run, daemon=True)
    th.start()
    th.join(seconds)
    assert not th.is_alive(), f"still inside the call after {seconds} s"
    if "exc" in box:
        raise box["exc"]
    return box.get("value")


@pytest.fixture
def tree(tmp_path):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("# title\n\nbody\n")
    victim = tmp_path / "victim.txt"
    victim.write_text("the person's file\n")
    return {"wt": wt, "victim": victim, "tmp": tmp_path}


# --- member_files ----------------------------------------------------------------

def test_a_fifo_at_the_name_is_refused_and_blocks_nothing(tree):
    wt = tree["wt"]
    os.mkfifo(wt / "scratch" / "LANDING.txt")
    os.mkfifo(wt / "scratch" / "request.json")
    with pytest.raises(member_files.MemberPathRefused):
        _within(5, lambda: member_files.write_text(wt, "scratch/LANDING.txt", "refused: x\n"))
    with pytest.raises(member_files.MemberPathRefused):
        _within(5, lambda: member_files.read_text(wt, "scratch/request.json"))
    with pytest.raises(member_files.MemberPathRefused):
        _within(5, lambda: member_files.open_read(wt, "scratch/request.json"))
    assert not member_files.is_regular(wt, "scratch/LANDING.txt")


def test_a_hard_link_to_a_harness_file_is_not_written_through(tree):
    wt, victim = tree["wt"], tree["victim"]
    os.link(victim, wt / "scratch" / "LANDING.txt")
    with pytest.raises(member_files.MemberPathRefused, match="links"):
        member_files.write_text(wt, "scratch/LANDING.txt", "refused: x\n")
    assert victim.read_text() == "the person's file\n"
    # Not truncated either: O_TRUNC is never part of the open.
    assert victim.stat().st_size == len("the person's file\n")


def test_a_write_truncates_only_after_the_checks_pass(tree):
    wt = tree["wt"]
    (wt / "scratch" / "LANDING.txt").write_text("older and longer note\n")
    member_files.write_text(wt, "scratch/LANDING.txt", "new\n")
    assert (wt / "scratch" / "LANDING.txt").read_text() == "new\n"


def test_a_nul_in_the_path_is_the_same_refusal_as_every_other(tree):
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(tree["wt"], "scratch/PR.md\x00x")
    with pytest.raises(OSError):
        member_files.write_text(tree["wt"], "scratch/\x00", "x")


def test_the_read_cap_is_far_above_what_an_honest_run_writes():
    # Measured 2026-11-29: the largest of 800 real-run logs is 451 KB.
    assert member_files.DEFAULT_LIMIT >= 64 * 1024 * 1024


# --- the lander ---------------------------------------------------------------------

@pytest.fixture
def landing(tmp_path, monkeypatch):
    wt = tmp_path / "run1" / "t1"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("# title\n\nbody\n")
    state = {"repo": str(tmp_path), "agents": {"t1": {"worktree": str(wt), "task": {}}}}
    (tmp_path / "run1" / "state.json").write_text(json.dumps(state))
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "check", lambda *a, **k: (False, "stub refusal"))
    # The base as land() resolves it (refs/remotes/<base>): these tests are
    # about what follows the resolution, so it answers one fixed commit.
    monkeypatch.setattr(pr_bot, "_resolved_base",
                        lambda *a, **k: {"sha": "0" * 40, "why": ""})
    logged: list = []
    return {"wt": wt, "state": state, "logged": logged, "log": logged.append, "tmp": tmp_path}


def test_a_fifo_landing_note_does_not_hang_the_pass(landing):
    os.mkfifo(landing["wt"] / "scratch" / "LANDING.txt")
    res = _within(15, lambda: pr_bot.land(["run1"], dry_run=True, log=landing["log"]))
    assert res and res[0]["outcome"] == "refused"
    assert any("LANDING.txt not written" in m for m in landing["logged"])


def test_a_member_still_running_is_not_landed_this_pass(landing, monkeypatch):
    landing["state"]["agents"]["t1"]["pid"] = os.getpid()      # alive by construction
    (landing["tmp"] / "run1" / "state.json").write_text(json.dumps(landing["state"]))
    called = []
    monkeypatch.setattr(pr_bot, "check", lambda *a, **k: called.append(1) or (True, "ok"))
    res = pr_bot.land(["run1"], dry_run=True, log=landing["log"])
    assert res and res[0]["outcome"] == "skipped" and "still running" in res[0]["why"]
    assert not called
    assert not (landing["wt"] / "scratch" / "LANDING.txt").exists(), "wrote into a running tree"


def test_the_pr_body_reaches_gh_from_a_harness_file_outside_the_worktree(landing, monkeypatch):
    wt = landing["wt"]
    monkeypatch.setattr(pr_bot, "check", lambda *a, **k: (True, "ok"))
    monkeypatch.setattr(pr_bot, "squash_message", lambda *a, **k: ("msg", ""))
    monkeypatch.setattr(pr_bot, "review_gate", lambda *a, **k: (True, "reviewed", {}))
    monkeypatch.setattr(pr_bot, "REVIEW_LOG", landing["tmp"] / "review.jsonl")
    # The base is one fixed commit the fixture never made, so the range
    # cannot be read: the content checks are answered, as the two above are.
    monkeypatch.setattr(pr_bot.ci_proof_of_effect, "refusal", lambda *a, **k: "")
    monkeypatch.setattr(pr_bot, "git", lambda *a, **k: subprocess.CompletedProcess(
        [], 0, stdout="wave/run1/t1\n", stderr=""))
    monkeypatch.setattr(pr_bot, "_push", lambda *a, **k: subprocess.CompletedProcess(
        [], 0, stdout="", stderr=""))
    monkeypatch.setattr(pr_bot, "_forge_repo", lambda repo: "owner/repo")
    seen: dict = {}

    def fake_sh(args, cwd=None, timeout=1800):
        assert args[0] == "gh"
        path = Path(args[args.index("--body-file") + 1])
        seen["path"] = path
        seen["inside_wt"] = str(path).startswith(str(wt))
        seen["mode"] = stat.S_IMODE(path.stat().st_mode)
        seen["is_link"] = path.is_symlink()
        seen["body"] = path.read_text()
        return subprocess.CompletedProcess(args, 0, stdout="https://example.test/pr/1\n", stderr="")

    monkeypatch.setattr(pr_bot, "sh", fake_sh)
    res = pr_bot.land(["run1"], dry_run=False, log=landing["log"])
    assert res and res[0]["outcome"] == "opened", res
    # What this case is for is the FILE the body travels in: a harness file
    # outside the member's tree, owner-only, not a link, and gone afterwards.
    # The body's own text is the member's ``PR.md`` with the land stage's
    # generated member-activity block under its title -- the stage writes that
    # block into PR.md before it publishes, so the member's text is still there
    # and the block is in front of it. Asserting the body equals the member's
    # text byte for byte would forbid the block and with it the stage's job.
    assert seen["body"].endswith("body\n") and not seen["inside_wt"] \
        and not seen["is_link"], seen["body"]
    assert "swarm members: generated by the land stage" in seen["body"]
    assert seen["mode"] == 0o600
    assert not seen["path"].exists(), "the harness body file was left behind"
    assert not (wt / "scratch" / "PR.body.md").exists(), "a body file was written into the tree"
    assert (wt / "scratch" / "PR.md.opened").is_file()


# --- the other harness-side readers and writers --------------------------------------

def test_the_mcp_review_hands_no_harness_file_to_the_client(tmp_path, monkeypatch):
    victim = tmp_path / "harness-secret.json"
    victim.write_text('{"KIT_TOOLBOX_API_KEY": "CANARY-SECRET-123"}\n')
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    subprocess.run(["git", "init", "-q", str(wt)], check=True)
    os.symlink(victim, wt / "scratch" / "PR.md")
    (wt / "scratch" / "realrun").mkdir()
    (wt / "scratch" / "realrun" / "summary.md").write_text("# summary\n")
    monkeypatch.setattr(wave, "load_state", lambda run: {"agents": {"m1": {
        "worktree": str(wt), "branch": "b", "log": str(tmp_path / "none.log"), "task": {}}}})
    # The run is started for this case: the review's own gate (an unknown
    # run is refused) is tested in the boundary-refusal suite.
    monkeypatch.setattr(run_gate, "require_started", lambda run: tmp_path)
    out = mcp_server.h_review("run1", "m1")
    assert "CANARY-SECRET-123" not in out
    assert "# summary" in out, out[:300]


def _a_role():
    from delfin.agent.swarm import policy
    for r in ("builder", "tester", "reviewer", "implementer", "worker", "integrator", "lead"):
        try:
            policy.deny_patterns_for(r)
            return r
        except Exception:
            continue
    pytest.skip("no role policy to launch with")


def test_member_settings_are_not_written_through_a_link(tmp_path):
    role = _a_role()
    wt = tmp_path / "repo" / "wt-m1"
    (wt / ".delfin").mkdir(parents=True)
    victim = tmp_path / "victim.json"
    victim.write_text('{"kept": true}\n')
    os.symlink(victim, wt / ".delfin" / "settings.json")
    m = {"worktree": "wt-m1", "role": role, "owned": ["src/**"], "permission_mode": "default"}
    with pytest.raises(OSError):
        launch.write_member_settings(m, tmp_path / "repo", home=tmp_path)
    assert victim.read_text() == '{"kept": true}\n'
    # A regular file is merged and rewritten as before; a fresh tree gets one.
    (wt / ".delfin" / "settings.json").unlink()
    (wt / ".delfin" / "settings.json").write_text(json.dumps(
        {"kit": {"deny_patterns": ["keep-me"], "write_allow_globs": ["src/**", "docs/**"]}}))
    path = launch.write_member_settings(m, tmp_path / "repo", home=tmp_path)
    got = json.loads(Path(path).read_text())["kit"]
    assert "keep-me" in got["deny_patterns"] and got["write_allow_globs"] == ["src/**"]
    assert got["default_mode"] == "default"
    fresh = {"worktree": "wt-m2", "role": role, "owned": ["a/**"], "permission_mode": "plan"}
    (tmp_path / "repo" / "wt-m2").mkdir()
    path2 = launch.write_member_settings(fresh, tmp_path / "repo", home=tmp_path)
    assert json.loads(Path(path2).read_text())["kit"]["default_mode"] == "plan"


def test_the_friction_sweep_reads_no_real_run_log_through_a_link(tmp_path, monkeypatch):
    harness_logs = tmp_path / "harness-logs"
    harness_logs.mkdir()
    (harness_logs / "session.jsonl").write_text('{"type": "result", "error": "x"}\n')
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    os.symlink(harness_logs, wt / "scratch" / "realrun")
    log = tmp_path / "m1.log"
    log.write_text("")
    a = {"log": str(log), "worktree": str(wt), "task": {}}
    assert [s for _, s in friction._sources("r1", "m1", a)] == [f"{friction._SRC}r1/m1"]
    # A regular log beside a linked one: only the regular one is a source,
    # and the sweep reads it through a checked descriptor.
    os.unlink(wt / "scratch" / "realrun")
    (wt / "scratch" / "realrun").mkdir()
    (wt / "scratch" / "realrun" / "real.jsonl").write_text("")
    os.symlink(harness_logs / "session.jsonl", wt / "scratch" / "realrun" / "linked.jsonl")
    srcs = friction._sources("r1", "m1", a)
    assert [s for _, s in srcs] == [f"{friction._SRC}r1/m1", "realrun:real"]
    root = tmp_path / "root"
    root.mkdir()
    monkeypatch.setattr(wave, "root", lambda: root)
    monkeypatch.setattr(wave, "runs", lambda: ["r1"])
    monkeypatch.setattr(wave, "load_state", lambda run: {"agents": {"m1": a}})
    out = friction.sweep()
    assert out["sources"] == 2
    cursor = friction._load_cursor()
    assert not any("linked.jsonl" in k for k in cursor), cursor


def test_the_friction_sweep_reads_at_most_one_cap_of_a_members_log(tmp_path, monkeypatch):
    """A member writes its real-run logs, and a sparse file costs it no disk:
    the tick service's sweep reads at most one cap of a log per pass, and a
    cap without a line end is passed over instead of being read again."""
    cap = 1 << 16
    monkeypatch.setattr(friction, "_SWEEP_CAP", cap)
    wt = tmp_path / "wt"
    (wt / "scratch" / "realrun").mkdir(parents=True)
    big = wt / "scratch" / "realrun" / "big.jsonl"
    with open(big, "wb") as fh:
        fh.truncate(40 * cap)                        # sparse, no newline
    log = tmp_path / "m1.log"
    log.write_text("")
    a = {"log": str(log), "worktree": str(wt), "task": {}}
    root = tmp_path / "root"
    root.mkdir()
    monkeypatch.setattr(wave, "root", lambda: root)
    monkeypatch.setattr(wave, "runs", lambda: ["r1"])
    monkeypatch.setattr(wave, "load_state", lambda run: {"agents": {"m1": a}})
    real_read = os.read
    read = []

    def counting_read(fd, n):
        b = real_read(fd, n)
        read.append(len(b))
        return b

    monkeypatch.setattr(friction.os, "read", counting_read)
    friction.sweep()
    assert sum(read) <= cap, sum(read)
    key = next(k for k in friction._load_cursor() if k.endswith("big.jsonl"))
    first = friction._load_cursor()[key]
    first = first["next"] if isinstance(first, dict) else first
    assert first == cap
    read.clear()
    friction.sweep()
    assert sum(read) <= cap
    second = friction._load_cursor()[key]
    second = second["next"] if isinstance(second, dict) else second
    assert second == 2 * cap


def test_a_file_the_harness_creates_in_a_members_tree_is_the_owners_alone(tmp_path):
    """The notes, reviews and logs the harness writes below a member's
    worktree quote the member's run; a new one is created 0600."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    old = os.umask(0)
    try:
        member_files.write_text(wt, "scratch/LANDING.txt", "refused: x\n")
    finally:
        os.umask(old)
    assert stat.S_IMODE(os.stat(wt / "scratch" / "LANDING.txt").st_mode) == 0o600
