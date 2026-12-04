"""The land stage hands the reviewer the lines this branch adds that no test runs.

Red on the base, for the named reason: on origin/main neither
``delfin/agent/swarm/patch_coverage.py`` nor the ``swarm wave land-pcov``
verb exists — importing ``patch_coverage`` fails collection (the whole file
is red there), and the verb is refused by argparse as an invalid choice.
On this branch the product entries work:

* ``cli_swarm.run_args`` over ``build_parser`` — the route
  ``delfin-agent swarm wave land-pcov RUN MEMBER`` takes — measures the
  branch with the lander's OWN suite selection, writes the capped block to
  the member's ``scratch/PATCH_COVERAGE.md``, and exits 0 even when
  nothing could be measured: the hint never blocks a landing;
* ``land.review_gate`` reads that block and passes it to the reviewer pair
  as places to look FIRST; without the block the prompt is what it was
  before (the byte-identical control case).

The caged coverage run is stubbed the way the land-test suite stubs the
duty's caged pytest run (``land.run_branch_code``): this file measures
DELFIN's wiring, never whether this host's bwrap works. The input that
would fail each assertion is named in its docstring.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import patch_coverage, wave

RUN, TID = "w120p", "pcov-t"

#: The module the fixture branch adds: an if whose taken side is tested and
#: whose not-taken return (line 4) no test executes.
_MOD = "def pick(x):\n    if x:\n        return \"yes\"\n    return \"no\"\n"
#: The branch's own test: it covers only the taken side.
_TEST = ("from pkg.mod import pick\n"
         "def test_taken():\n    assert pick(True) == \"yes\"\n")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def pcov_tree(tmp_path, monkeypatch):
    """A member worktree whose branch adds ``pkg/mod.py`` + a partial test.

    A real git repo with a local ``origin/main`` ref, so the stage's own
    ``git diff`` runs for real; the run's state points at the worktree and
    ``wave.root`` is redirected into tmp_path, like the land-test fixture.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "pkg").mkdir()
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "tester", "GIT_AUTHOR_EMAIL": "tester@example.org",
           "GIT_COMMITTER_NAME": "tester", "GIT_COMMITTER_EMAIL": "tester@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "pkg" / "__init__.py").write_text("")
    (wt / "tests" / "test_base.py").write_text("def test_old():\n    assert True\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "pkg" / "mod.py").write_text(_MOD)
    (wt / "tests" / "test_mod.py").write_text(_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add pick()", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main",
                 "model": "alias-code", "brief": "pcov fixture task"}}}}))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(wave, "_state_path", lambda r: run / "state.json")
    monkeypatch.setattr(wave, "_events_path", lambda r: run / "events.jsonl")
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID,
            "events": run / "events.jsonl"}


def _land_pcov(tree, capsys, expect_code=None):
    """The product entry: `delfin-agent swarm wave land-pcov RUN MEMBER`."""
    ns = build_parser().parse_args(
        ["swarm", "wave", "land-pcov", tree["run"], tree["tid"]])
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr().out
    if expect_code is not None:
        assert code == expect_code, out
    return code, out


def _fake_cage(missing: dict[str, list[int]]):
    """A stand-in for the caged coverage run that writes the JSON report.

    The ``coverage run`` step is recorded (its argv is what proves the
    lander's OWN selection ran); the ``coverage json`` step writes
    ``missing_lines`` as given.
    """
    seen = []

    def fake(cmd, tree, *, env=None, timeout=1800, write=()):
        cmd = [str(c) for c in cmd]
        seen.append(cmd)
        if "-o" in cmd:  # the coverage json step
            out = Path(cmd[cmd.index("-o") + 1])
            out.write_text(json.dumps({"files": {
                p: {"missing_lines": ml} for p, ml in missing.items()}}))

        class R:
            returncode = 0
            stdout = stderr = ""
        return R()
    fake.seen = seen
    return fake


# --- the hint through the product entry --------------------------------------


def test_the_land_pcov_verb_names_exactly_the_line_no_test_runs(
        pcov_tree, capsys, monkeypatch):
    """Red on the base (no verb, no module). Here the verb must run the
    lander's OWN consuming selection under coverage and write a block that
    names line 4 of pkg/mod.py — the not-taken return — and nothing else.
    Fails if the block names a covered line, a deleted line, or an absolute
    path."""
    fake = _fake_cage({"pkg/mod.py": [4]})
    monkeypatch.setattr(pr_bot, "run_branch_code", fake)
    code, out = _land_pcov(pcov_tree, capsys, expect_code=0)
    assert "pkg/mod.py: 4" in out, out
    assert "no test runs" in out
    # The selection was the lander's own: the run argv carries the branch's
    # consuming test file, not a suite.
    run_cmd = next(c for c in fake.seen if "run" in c)
    assert "tests/test_mod.py" in run_cmd, run_cmd
    assert "--branch" in run_cmd, "branch coverage was not asked for"
    # The block is evidence beside the lander's other evidence, repo-relative.
    block = (pcov_tree["wt"] / "scratch" / "PATCH_COVERAGE.md").read_text()
    assert "pkg/mod.py: 4" in block and str(pcov_tree["root"]) not in block
    # The wall-clock row reached the run's event log, like land_tests.
    rows = [json.loads(l) for l in
            pcov_tree["events"].read_text().splitlines() if l.strip()]
    ev = [r for r in rows if r["kind"] == "patch_coverage"]
    assert ev and ev[-1]["id"] == TID and ev[-1]["measured"] is True


def test_every_branch_of_a_covered_change_leaves_an_empty_hint(
        pcov_tree, capsys, monkeypatch):
    """The control direction: coverage reports no missing line -> the block
    says so plainly. Fails if 'measured with nothing uncovered' renders as
    an abstention (it would hide the real state) or as a fake warning."""
    monkeypatch.setattr(pr_bot, "run_branch_code", _fake_cage({"pkg/mod.py": []}))
    code, out = _land_pcov(pcov_tree, capsys, expect_code=0)
    assert "No uncovered changed lines" in out, out


def test_a_coverage_run_cannot_block_a_landing_and_says_not_measured(
        pcov_tree, capsys, monkeypatch):
    """The abstention: when the caged run cannot happen (the cage raising,
    exactly what CageUnavailable does on a restricted host), the verb must
    still exit 0 and say 'coverage not measured' — never 'all covered'.
    Fails on any path that exits nonzero or drops the phrase."""
    def refuse(cmd, tree, **kw):
        raise RuntimeError("CageUnavailable: bwrap refused")
    monkeypatch.setattr(pr_bot, "run_branch_code", refuse)
    code, out = _land_pcov(pcov_tree, capsys, expect_code=0)
    assert "coverage not measured" in out, out
    assert "not measured" in (
        pcov_tree["wt"] / "scratch" / "PATCH_COVERAGE.md").read_text()
    rows = [json.loads(l) for l in
            pcov_tree["events"].read_text().splitlines() if l.strip()]
    assert [r for r in rows if r["kind"] == "patch_coverage"][-1]["measured"] is False


def test_a_count_above_the_display_cap_says_what_was_cut(capsys):
    """The cap rule: a count shown to a person needs a test with MORE rows
    than the cap. 45 single-line ranges -> the block shows 40 and names the
    cut. Fails if the 41st range is shown or the cut is silent."""
    big = {"delfin/agent/swarm/land.py": [(i, i) for i in
                                          range(1, patch_coverage.MAX_RANGES + 6)]}
    block = patch_coverage.report_block(big, "origin/main", measured=True)
    assert f"(first {patch_coverage.MAX_RANGES} of " in block, block
    head = block.split("\n")[2]
    assert ", 41," not in head and not head.rstrip().endswith(", 41")


# --- the reviewer consumes it (the mechanism's real consumer) -----------------


@pytest.fixture
def gate_tree(tmp_path, monkeypatch):
    """A worktree + agent state that lets ``review_gate`` reach the reviewer
    call: candidates and calibration are stubbed, ``review_pair`` is
    captured — the gate's own git diff and block read are real."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    env = {"GIT_AUTHOR_NAME": "tester", "GIT_AUTHOR_EMAIL": "tester@example.org",
           "GIT_COMMITTER_NAME": "tester", "GIT_COMMITTER_EMAIL": "tester@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "base.txt").write_text("base\n")
    (wt / "scratch" / ".gitignore").write_text("*\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    (wt / "new.py").write_text("VALUE = 1\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add new.py", cwd=wt)
    agent = {"worktree": str(wt), "branch": "wave/x/m1",
             "task": {"id": "m1", "model": "alias-code",
                      "base": "origin/main", "brief": "the fixture brief"}}
    monkeypatch.setattr(pr_bot, "independent_candidates",
                        lambda authors: (["kit.aa-1", "kit.bb-2"], ""))
    monkeypatch.setattr(pr_bot, "pair_calibration_record",
                        lambda a, b: {"iso": "now", "passed": True,
                                      "bounds": {"n": 9, "decided": 5,
                                                 "wrong": 0}})
    captured = {}

    def fake_pair(model_a, model_b, diff, brief, coverage=""):
        captured["coverage"] = coverage
        return {"verdict": "pass", "findings": [], "calls": 2, "why": "stub",
                "unconfirmed": [], "a": {}, "b": {},
                "model_a": model_a, "model_b": model_b}
    monkeypatch.setattr(pr_bot, "review_pair", fake_pair)
    return {"wt": wt, "agent": agent, "captured": captured}


def test_the_review_gate_hands_the_block_to_the_reviewer_pair(gate_tree):
    """Red on the base: there review_gate has no such step. Here a written
    PATCH_COVERAGE.md must reach review_pair's coverage argument and mark
    the record 'measured'. Fails if the gate forgets the block on disk."""
    block = ("## Lines this branch adds that no test runs\n"
             "- pkg/mod.py: 4\n")
    (gate_tree["wt"] / "scratch" / "PATCH_COVERAGE.md").write_text(block)
    ok, why, rec = pr_bot.review_gate(gate_tree["wt"], "x", "m1", gate_tree["agent"])
    assert ok, why
    assert gate_tree["captured"]["coverage"] == block
    assert rec["patch_coverage"] == "measured"


def test_a_branch_with_no_block_reaches_the_reviewer_unchanged(gate_tree):
    """The abstention direction at the gate: no PATCH_COVERAGE.md -> the
    reviewer pair gets an empty hint and the record says 'not measured'.
    Fails if a missing block reads as an empty 'nothing uncovered' claim."""
    ok, why, rec = pr_bot.review_gate(gate_tree["wt"], "x", "m1", gate_tree["agent"])
    assert ok, why
    assert gate_tree["captured"]["coverage"] == ""
    assert rec["patch_coverage"] == "not measured"


def test_the_prompt_without_a_hint_is_byte_for_byte_what_it_was():
    """Control case — passes on the base and the branch: the default call
    shape every existing caller uses is unchanged. Fails if the coverage
    section leaks into a prompt built without one."""
    plain = pr_bot.build_review_prompt("DIFF", "BRIEF")
    empty = pr_bot.build_review_prompt("DIFF", "BRIEF", coverage="   ")
    assert plain == empty and len(plain) == 2


def test_a_hint_extends_the_prompt_with_a_look_here_first_instruction():
    """Red on the base: the coverage keyword does not exist there (TypeError
    is exactly the red). Here one extra user message carries the block and
    the instruction that it is a hint, not a verdict."""
    msgs = pr_bot.build_review_prompt(
        "DIFF", "BRIEF",
        coverage="## Lines this branch adds that no test runs\n- pkg/mod.py: 4\n")
    assert len(msgs) == 2 + 1
    assert "Look at these first" in msgs[-1]["content"]
    assert "pkg/mod.py: 4" in msgs[-1]["content"]
