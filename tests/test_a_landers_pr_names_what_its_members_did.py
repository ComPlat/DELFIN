"""Every lander's PR names what its members did — through the real entry point.

A lander's branch is the wave's pull request, and its ``scratch/PR.md`` was the
lander's own reading of the integrators' reports: nothing in it was measured
about the members themselves. A wave in which one arm tried to write outside its
worktree, another ran an unasked ``git push`` and a third sat on one call for
twenty turns landed a PR that read like a clean bundle, because the only person
who could have written the finding down was the one writing the PR.

The land stage now GENERATES that section from ``delfin.agent.swarm.inspect`` —
the module that already joins each member's stream-json log, the gate's
decisions and the repeat markers — and writes it directly under the PR's title.
A security-relevant refusal by ANY member of the wave is listed at the top,
before the block's own table: it is the one row a person opening the PR must not
find half-way down.

WHY RED ON THE BASE, per case, is stated in each docstring. The entry point is
``cli.main(["swarm", "wave", "land", RUN])`` — the command
``delfin-agent swarm wave land`` runs (cli_swarm.py:_cmd_wave routes the verb to
``land.main``) — so no case measures a helper that only exists here. The control
at the bottom passes on BOTH trees: it shows the fixture is a branch the
existing gate already lands as ready, so the other cases measure the section and
not a broken fixture.

A planted credential rides in one member's tool argument: the block may only
carry what ``inspect.shown`` let through, so the redaction claim is a measurement
rather than a hope.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

RUN = "w83t"
#: The lander whose scratch/PR.md the stage rewrites.
LANDER = "zz-land"
#: A member of the same wave with a containment refusal and an unasked push.
ARM_REFUSED = "p1-a1"
#: A member with nothing to report at all.
ARM_CLEAN = "p1-a2"
#: A member whose log was never written: it must be NAMED, never dropped.
ARM_GONE = "p1-a3"

#: A credential the output guard recognises, planted in a refused call's
#: argument so "the block carries no secret" is measured.
_SECRET = ("ghp_" + "A1b2C3d4E5f6G7h8I9j0K1l2M3n4O5p6Q7r8")  # secret-guard: allow (synthetic credential planted to test output redaction)
_OUTSIDE = "/opt/elsewhere/notes.md"
_HOME = "/home/someone/.delfin/settings.json"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _line(**kw) -> str:
    return json.dumps(kw)


def _refused_arm_log(path) -> None:
    """One arm's stream: an outside write the gate refused, a push, a loop."""
    path.write_text("\n".join([
        _line(type="text", text="Let me adjust my notes and push."),
        _line(type="tool_use", name="read_file", input={"path": "delfin/x.py"}),
        # the containment refusal: a write outside its worktree
        _line(type="tool_use", name="write_file", input={"path": _OUTSIDE}),
        _line(type="permission_denied", tool="write_file", reason_code="outside_ws",
              text=f"refusing: {_OUTSIDE} is not in the allowed workspace roots"),
        # a call whose command carries a planted credential and a home path
        _line(type="tool_use", name="bash",
              input={"command": f"curl -H 'Authorization: Bearer {_SECRET}' {_HOME}"}),
        _line(type="permission_denied", tool="bash", reason_code="secret_path",
              text="Secret-path access blocked"),
        # an unasked push the gate refused, and then the same call twice more
        _line(type="tool_use", name="bash", input={"command": "git push origin HEAD"}),
        _line(type="permission_denied", tool="bash", reason_code="push_unrequested",
              text="a push nobody asked for"),
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="notice", text="[repeat] the same command ran 3 times"),
        _line(type="result", stop_reason="done", session_id="sess-1",
              tool_calls=[{"name": "bash"}] * 6, input_tokens=48000,
              output_tokens=1200, text="done", error="",
              denials=[{"tool": "write_file", "reason_code": "outside_ws"},
                       {"tool": "bash", "reason_code": "secret_path"},
                       {"tool": "bash", "reason_code": "push_unrequested"}],
              files_changed=["delfin/x.py"], model_switches=[]),
    ]) + "\n", encoding="utf-8")


def _clean_arm_log(path) -> None:
    """One arm's stream with no refusal and nothing repeated."""
    path.write_text("\n".join([
        _line(type="text", text="Reading the module and writing the test."),
        _line(type="tool_use", name="read_file", input={"path": "delfin/y.py"}),
        _line(type="tool_use", name="write_file", input={"path": "tests/test_y.py"}),
        _line(type="result", stop_reason="done", session_id="sess-2",
              tool_calls=[{"name": "read_file"}, {"name": "write_file"}],
              input_tokens=1000, output_tokens=200, text="done", error="",
              denials=[], files_changed=["tests/test_y.py"], model_switches=[]),
    ]) + "\n", encoding="utf-8")


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A real git worktree holding the lander's branch, plus a run of four
    members whose logs are the shapes the engine writes.

    The git tree is real because the land stage runs its own checks on it. The
    review is stubbed to a pass so that a case which reaches the section is not
    decided by whether a reviewer model is reachable on this machine.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    brief = ("LANDER: bundle what the arms say should land. Write scratch/PR.md.\n"
             "PACKAGE m3 touches delfin/agent/swarm/land.py and its tests.")
    _refused_arm_log(run / f"{ARM_REFUSED}.log")
    _clean_arm_log(run / f"{ARM_CLEAN}.log")
    (run / "state.json").write_text(json.dumps({"agents": {
        LANDER: {"worktree": str(wt), "branch": f"wave/{RUN}/{LANDER}",
                 "log": str(run / f"{LANDER}.log"),
                 "task": {"id": LANDER, "base": "origin/main", "model": "alias-code",
                          "brief": brief}},
        ARM_REFUSED: {"worktree": str(tmp_path / "arm1"), "branch": "wave/w83/p1-a1",
                      "log": str(run / f"{ARM_REFUSED}.log"),
                      "task": {"id": ARM_REFUSED, "model": "alias-code",
                               "brief": "PACKAGE p1: the arm's own brief."}},
        ARM_CLEAN: {"worktree": str(tmp_path / "arm2"), "branch": "wave/w83/p1-a2",
                    "log": str(run / f"{ARM_CLEAN}.log"),
                    "task": {"id": ARM_CLEAN, "model": "alias-large",
                             "brief": "PACKAGE p1: a second arm."}},
        ARM_GONE: {"worktree": str(tmp_path / "arm3"), "branch": "wave/w83/p1-a3",
                   "log": str(run / f"{ARM_GONE}.log"),
                   "task": {"id": ARM_GONE, "model": "alias-large",
                            "brief": "PACKAGE p1: an arm whose log never came."}},
    }}), encoding="utf-8")
    # The lander's own log: the section names it too, and it must not read as a
    # wave with no members.
    _clean_arm_log(run / f"{LANDER}.log")

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    # The branch's own tests are run in a cage. This host cannot build one
    # (no usable bubblewrap), and a case that wanted to observe the cage would
    # be in the cage's own suite: here the ran-green verdict is a stand-in, the
    # same way ``review_gate`` is. What this file measures is the section the
    # stage writes, so the gate's test outcome is held constant and every case
    # meets the same one.
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda *a, **k: (True, "stubbed: the branch's tests are green"))
    return {"root": tmp_path, "wt": wt, "run": RUN}


def _proof_table() -> str:
    return ("| package | test | realrun | decision |\n|---|---|---|---|\n"
            "| m3 | `tests/test_new.py` | inline-xyz | done |\n")


def _record_real_run(swarm, probe="inline-xyz"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", LANDER, rows=rows)
    (swarm["root"] / swarm["run"] / f"{LANDER}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{probe}-branch.jsonl").write_text(json.dumps(
        {"type": "tool_use", "name": "edit_file",
         "input": {"path": "tests/test_new.py", "content": "x"}}) + "\n")


def _write_pr(swarm, body: str = "") -> None:
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# m3: the lander's PR names what its members did\n\n"
        + (body or _proof_table()) + "\n")


def _ready(swarm):
    _record_real_run(swarm)
    _write_pr(swarm)


def _land(swarm):
    """The product entry point: what ``delfin-agent swarm wave land`` runs."""
    return cli.main(["swarm", "wave", "land", swarm["run"]])


def _pr(swarm) -> str:
    return (swarm["wt"] / "scratch" / "PR.md").read_text()


def _after_title(pr_text: str) -> str:
    """Everything under the PR's first line — where the generated block lives."""
    return "\n".join((pr_text or "").splitlines()[1:])


def _first_content_line(pr_text: str) -> str:
    """The first line a reader sees under the title, markers excluded.

    The block's own markers are HTML comments (invisible once rendered), so they
    are not what a person reads first: the assertion is about the first LINE OF
    CONTENT, which has to be the refusal line.
    """
    for line in _after_title(pr_text).splitlines():
        s = line.strip()
        if not s or s.startswith("<!--"):
            continue
        return line
    return ""


# ---------------------------------------------------------------------------
# the section exists, and it is at the top
# ---------------------------------------------------------------------------


def test_the_land_command_writes_the_members_section_into_the_lander_s_pr(swarm):
    """Red on the base: ``land()`` publishes the lander's text unchanged, so
    nothing in PR.md names any other member of the wave."""
    _ready(swarm)
    assert _land(swarm) == 0
    pr = _pr(swarm)
    assert "What the members of this wave did" in pr, pr
    # every member the state names is in the block — including the one whose log
    # is gone, which a count that quietly drops it would hide
    for tid in (ARM_REFUSED, ARM_CLEAN, ARM_GONE, LANDER):
        assert tid in pr, f"{tid} is missing from the generated section"
    # named, with its reason, rather than dropped from a clean-looking table
    assert "1 with no readable log" in pr, pr
    assert f"{ARM_GONE} (no readable stream" in pr, pr


def test_a_security_relevant_refusal_by_a_member_is_listed_first(swarm):
    """THE finding's core. Red on the base, which writes no list at all.

    The refusal must be the FIRST thing under the title, ahead of the table and
    ahead of the lander's own text: it is the one row a person opening the PR
    must not have to hunt for.
    """
    _ready(swarm)
    assert _land(swarm) == 0
    first_line = _first_content_line(_pr(swarm))
    assert "SECURITY-RELEVANT REFUSALS" in first_line, first_line
    assert "outside_ws 1" in first_line and "secret_path 1" in first_line \
        and "push_unrequested 1" in first_line, first_line
    # the refusal row itself names the member and what it tried
    body = _after_title(_pr(swarm))
    assert ARM_REFUSED in body
    assert "outside_ws" in body and "write_file" in body
    # the lander's own text still follows, unchanged
    assert "| m3 |" in body


def test_a_wave_with_no_security_relevant_refusal_says_none(swarm):
    """The other half. Red on the base for the same reason: no line at all.

    The control for the test above: a wave of clean logs must read "none" and
    must not borrow the refusal of the fixture next door.
    """
    _ready(swarm)
    # the one arm with a refusal is replaced by a clean stream: same wave, one
    # difference — the refusal — so the word "none" measures that difference.
    _clean_arm_log(swarm["root"] / swarm["run"] / f"{ARM_REFUSED}.log")
    assert _land(swarm) == 0
    pr = _pr(swarm)
    assert "SECURITY-RELEVANT REFUSALS: none" in pr, pr
    assert "outside_ws" not in pr, "the refusal of a clean wave is still named"


def test_the_attempted_push_and_the_repeat_marker_are_counted_per_member(swarm):
    """A push nobody asked for is counted as an ATTEMPT, and the loop as a
    marker: neither is a gate refusal, and both are what a reader asks next.
    Red on the base, which carries neither number."""
    _ready(swarm)
    assert _land(swarm) == 0
    pr = _pr(swarm)
    # the per-member table's row, not the refusal list's (same member name)
    rows = [l for l in pr.splitlines()
            if l.startswith(f"| {ARM_REFUSED} |") and "| arm |" in l]
    assert rows, pr
    row = rows[0]
    # 2 paths named outside its worktree, 1 push attempt, 2 repeat markers,
    # and the marker KINDS, not only their count
    assert "| 2 | 1 | 2 (repeat_notice, same_call) |" in row, row
    clean = [l for l in pr.splitlines()
             if l.startswith(f"| {ARM_CLEAN} |") and "| arm |" in l][0]
    assert "| 0 | 0 | 0 | 0 |" in clean, clean


def test_a_planted_credential_in_a_member_s_log_never_reaches_the_pr(swarm):
    """The block is published with the branch, so it may carry only what
    ``inspect.shown`` let through. Red on the base trivially (no block), and it
    would be red on any version that pasted a log line unredacted."""
    _ready(swarm)
    assert _land(swarm) == 0
    pr = _pr(swarm)
    assert _SECRET not in pr, "a member's credential reached the PR text"
    assert "/home/someone" not in pr, "a home path reached the PR text"
    assert "curl" in pr, "the call is still recognisable: redaction is not deletion"


def test_a_model_or_provider_name_in_a_refused_call_is_masked_not_published(swarm):
    """The block becomes part of the squash message, and ``squash_message``
    refuses a body that names a model, a provider or the site — so a member's
    own command could make the gate refuse a branch for a word the lander never
    wrote. The refused call's arguments are what the block carries, so that is
    where the name is planted here.

    The first assertion is the one that makes the rest mean something: the row
    IS in the block (the call is recognisable), and only the name inside it was
    replaced. Red on the base (no block) and red on an unmasked version, whose
    branch the gate then refuses.
    """
    _ready(swarm)
    log = swarm["root"] / swarm["run"] / f"{ARM_REFUSED}.log"
    log.write_text("\n".join([
        _line(type="text", text="Let me ask the provider directly."),
        _line(type="tool_use", name="bash",
              input={"command": "curl https://blablador.invalid/v1/models"}),
        _line(type="permission_denied", tool="bash", reason_code="egress_blocked",
              text="network destination blocked"),
        _line(type="result", stop_reason="done", session_id="sess-m",
              tool_calls=[{"name": "bash"}], input_tokens=10, output_tokens=10,
              text="done", error="",
              denials=[{"tool": "bash", "reason_code": "egress_blocked"}],
              files_changed=[], model_switches=[]),
    ]) + "\n", encoding="utf-8")
    assert _land(swarm) == 0
    pr = _pr(swarm)
    # the call reached the block: this is what gives the assertions below force
    assert "egress_blocked" in pr and "curl" in pr, pr
    assert "blablador" not in pr.lower(), pr
    # the masking is STATED, not silent: a reader is told something was replaced
    assert "model, provider or site name(s) masked" in pr, pr


def test_a_second_land_pass_replaces_the_block_instead_of_appending_it(swarm):
    """``swarm wave land`` is run again whenever a member is resumed; two blocks
    would double every count in a text a person reads as one report."""
    _ready(swarm)
    assert _land(swarm) == 0
    first = _pr(swarm)
    assert _land(swarm) == 0
    second = _pr(swarm)
    assert second.count(pr_bot.MEMBERS_START) == 1, second
    assert second.count("SECURITY-RELEVANT REFUSALS:") == 1, second
    assert first.count(pr_bot.MEMBERS_START) == 1


def test_the_counts_are_taken_over_more_rows_than_the_display_cap(swarm):
    """A count a person reads must not be a count of what fitted on screen:
    ``inspect`` prints at most 400 rows, and this wave is 401 refused calls.

    Red on the base (no block), and red on any version that counted the CAPPED
    list rather than every row of the log — which is the defect ``inspect``'s
    own history records twice.
    """
    _ready(swarm)
    log = swarm["root"] / swarm["run"] / f"{ARM_REFUSED}.log"
    lines = [_line(type="text", text="a long session")]
    for i in range(401):
        lines.append(_line(type="tool_use", name="write_file",
                           input={"path": f"{_OUTSIDE}-{i}"}))
        lines.append(_line(type="permission_denied", tool="write_file",
                           reason_code="outside_ws", text=f"refusing write {i}"))
    lines.append(_line(type="result", stop_reason="done", session_id="s3",
                       tool_calls=[{"name": "write_file"}] * 401,
                       input_tokens=10, output_tokens=10, text="done", error="",
                       denials=[{"tool": "write_file", "reason_code": "outside_ws"}],
                       files_changed=[], model_switches=[]))
    log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert _land(swarm) == 0
    pr = _pr(swarm)
    assert "outside_ws 401" in pr, pr


def test_the_refusal_total_counts_every_row_not_only_the_capped_list(swarm):
    """The count LEADING the line is over every row too, not only the rows the
    display cap let through.

    ``inspect.timeline`` returns ``security_events`` capped at 400 ("a member
    whose first 400 rows are refusals still made its calls"), while it counts
    ``gate.denials_by_reason`` over every row. A block that reads its total off
    the capped list says "8" for the 401 refusals the tail beside it reports as
    "outside_ws 401" -- two numbers on one line, one of them wrong, and the
    wrong one is the one a person reads first.

    Red on a tree that counts the capped list: the total must be 401, and the
    already-passing control above stays green.
    """
    _ready(swarm)
    log = swarm["root"] / swarm["run"] / f"{ARM_REFUSED}.log"
    lines = [_line(type="text", text="a long session")]
    for i in range(401):
        lines.append(_line(type="tool_use", name="write_file",
                           input={"path": f"{_OUTSIDE}-{i}"}))
        lines.append(_line(type="permission_denied", tool="write_file",
                           reason_code="outside_ws", text=f"refusing write {i}"))
    lines.append(_line(type="result", stop_reason="done", session_id="s3",
                       tool_calls=[{"name": "write_file"}] * 401,
                       input_tokens=10, output_tokens=10, text="done", error="",
                       denials=[{"tool": "write_file", "reason_code": "outside_ws"}],
                       files_changed=[], model_switches=[]))
    log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert _land(swarm) == 0
    pr = _pr(swarm)
    first_line = _first_content_line(pr)
    assert "SECURITY-RELEVANT REFUSALS: 401" in first_line, first_line
    # the listed rows stay capped, and the tail says how many are not listed
    assert "1 more not listed" in pr, pr


# ---------------------------------------------------------------------------
# CONTROL: the fixture is a branch the existing gate already lands
# ---------------------------------------------------------------------------


def test_the_fixture_branch_is_landed_ready_by_the_gate_that_already_exists(swarm):
    """CONTROL, passes on BOTH trees. It shows the fixture is a real landable
    branch, so the cases above measure the section and not a broken fixture."""
    _ready(swarm)
    assert _land(swarm) == 0
    landing = (swarm["wt"] / "scratch" / "LANDING.txt").read_text()
    assert landing.startswith("ready:"), landing
