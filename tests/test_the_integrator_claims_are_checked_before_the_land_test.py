"""The integrator's PR.md claims are checked before the land-test, not only by it.

Measured 2026-12-14 (package clm): 14 of 20 refused land-tests named a PR.md
claim the evidence did not show. The land-test is the most expensive step of
a wave -- a full base and head run, up to 47 minutes under load -- and it was
the first place that looked at those sentences. These tests pin the move of
the SAME check (one implementation, imported) to the end of the integrate
stage, with the land-test's own check kept as the last line of defence.

Entry point driven: the real stage loop, ``wave.start`` + ``stages.advance``,
with stand-in members (no model, no network), so the proof goes through the
one door every final mark walks through (``stages._mark_final`` →
``final_guard.final_guard`` → ``claim_gate.integrator_end``).

RED on origin/main for the reason each test names: on the base, nothing runs
a claim check at integrator end (``claim_gate`` does not exist and
``final_guard`` asks only about the ending), so an integrator that claims
"12 passed" with no recorded run is marked final and its PR.md reaches the
lander unchanged. Each test says which of its assertions is the red one.

Controls (green on both sides) are marked as such: an integrator whose PR.md
claims only what its scratch/ reports show, a non-integrator member with the
same unsupported claim, and a plain member with no report.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import stages, wave

try:
    from delfin.agent.swarm import claim_gate
except ImportError:  # RED on origin/main: no module owns the end-of-stage check
    claim_gate = None

#: The hold mark the branch writes; a resolved default keeps the assertions
#: below runnable (and failing for the stated reason) on the base.
CLAIMS_HOLD = getattr(claim_gate, "CLAIMS_HOLD", "claims_unsupported")

RUN = "r300"

#: A stand-in member. It writes the PR.md its brief describes, then ends
#: 'done' having made a tool call. ``--session`` marks a RESUMED session; the
#: second run looks for ``<worktree>/scratch/second-run.txt`` to decide what to leave
#: behind (still-bad, or fixed), so a test can drive both outcomes of the
#: one resume the stage gives.
_MEMBER = r'''
import json, os, subprocess, sys
from pathlib import Path
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
resumed = "--session" in args
Path("scratch").mkdir(exist_ok=True)
if resumed and Path("scratch/second-run.txt").exists():
    action = Path("scratch/second-run.txt").read_text().strip()
    if action == "fix":
        Path("scratch/PR.md").write_text("# INTEGRATOR report\n\nAll recorded.\n")
    elif action == "record":
        Path("scratch/PR.md").write_text("# INTEGRATOR report\n\n12 passed, 0 failures.\n")
        Path("scratch/control.xml").write_text("""@@REPORT@@""")
else:
    Path("scratch/PR.md").write_text(
        "# INTEGRATOR report\n\nThe integration is complete: 12 passed, "
        "0 failures across the consuming suites.\n")
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''

#: A JUnit report the product's own hardened reader accepts: one suite whose
#: ``tests`` attribute matches the cases it lists (``land._junit_counts``
#: refuses anything else), 12 passing cases.
_REPORT = ('<?xml version="1.0" encoding="utf-8"?>'
           '<testsuite name="suite" tests="12" failures="0" errors="0" skipped="0">'
           + "".join(f'<testcase classname="tests.test_it" name="case_{i}"/>'
                     for i in range(12))
           + "</testsuite>")


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members: the fixture shape
    of test_a_member_ended_on_an_error_or_budget_is_never_final.py, with the
    report template substituted into the member script."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER.replace("@@REPORT@@", _REPORT))
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice",
               wait_max_s=0.01)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    return {"root": root, "repo": repo, "member": member}


def _task(tid, **kw):
    t = {"id": tid, "brief": "integrate", "provider": "", "model": "",
         "base": "main", "no_realrun": True}
    t.update(kw)
    return t


def _run_member(waves, run, tid, **kw):
    wave.start(run, [_task(tid, **kw)], str(waves["repo"]), wait=False)
    _wait_ended(run, tid)


def _wait_ended(run, tid, timeout=60):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _row(did, tid):
    return next(r for r in did if r["id"] == tid)


# -- the proof: an integrator claiming what nothing shows -------------------


def test_an_integrator_claiming_a_count_nothing_shows_is_not_final(waves):
    """RED on origin/main: the integrator's ending went straight to final, its
    "12 passed" reaching the lander with no recorded run behind it.

    On the branch, the end-of-integrate stage check refuses: the member is
    resumed ONCE with a finding that names the claim, and is not final."""
    _run_member(waves, RUN, "clm-int")
    did = stages.advance(RUN)
    d = wave.run_dir(RUN)
    # RED-ON-BASE assertion (the others are guards on the fixture):
    assert not (d / "clm-int.final").exists(), (
        "the integrator was marked final on a PR.md claiming '12 passed' "
        "with no recorded run: " + repr(did))
    row = _row(did, "clm-int")
    assert row["did"] == "resumed: PR.md claims nothing shows", row
    claims = [e for e in _events(RUN) if e["kind"] == "claims_resume"][0]["claims"]
    # Both claims in the sentence are unsupported: the count ("12 passed") and
    # the "0 failures" -- neither has a recorded run behind it.
    assert any("'12 passed'" in c for c in claims), claims
    assert any("'0 failures'" in c for c in claims), claims
    assert row["why"] == f"{len(claims)} unsupported claim(s)", row
    assert (d / "clm-int.claims_resumed").exists()
    # The note the member was resumed with carries the product's one wording.
    note = (d / "clm-int.claims_resumed").read_text()
    assert "scratch/PR.md:" in note and "claims '12 passed'" in note, note
    assert "--junitxml=scratch/" in note, note
    _wait_ended(RUN, "clm-int")          # the resumed session ran and ended


def test_an_integrator_that_keeps_its_claim_is_held_after_the_one_resume(waves):
    """RED on origin/main (the member went final after its first resume, which
    the base never even gave it). On the branch: second ending with the claim
    still unsupported → hold, event, no final; a further tick is idempotent."""
    _run_member(waves, RUN, "clm-int")
    wt = Path(wave.load_state(RUN)["agents"]["clm-int"]["worktree"])
    # Written BEFORE the advance that resumes the member, so the RESUMED session
    # (which advance waits for) reads it and chooses its second-run behaviour.
    (wt / "scratch" / "second-run.txt").write_text("still bad\n")
    stages.advance(RUN)
    _wait_ended(RUN, "clm-int")
    stages.advance(RUN)
    d = wave.run_dir(RUN)
    # RED-ON-BASE assertion:
    assert not (d / "clm-int.final").exists(), "held for a claim nothing shows"
    assert (d / ("clm-int." + CLAIMS_HOLD)).exists()
    marker = (d / f"clm-int.{CLAIMS_HOLD}").read_text()
    assert "12 passed" in marker, marker
    row = _row(stages.advance(RUN), "clm-int")
    assert row["did"] == f"held as {CLAIMS_HOLD}", row
    held = [e for e in _events(RUN) if e["kind"] == "claims_held"]
    assert len(held) == 1, "the hold event was written more than once"
    assert "12 passed" in held[0].get("why", "") or held[0].get("findings"), held[0]


def test_an_integrator_that_records_the_run_closes(waves):
    """CONTROL, green on both sides for the "final" part; the branch additionally
    proves the check accepts a record that backs the claim. Second run leaves
    a JUnit report of 12 cases plus the same sentence → no finding → final."""
    _run_member(waves, RUN, "clm-int")
    wt = Path(wave.load_state(RUN)["agents"]["clm-int"]["worktree"])
    # Before the advance that resumes, so the resumed session leaves the report.
    (wt / "scratch" / "second-run.txt").write_text("record\n")
    stages.advance(RUN)                   # resumes; the resumed session runs
    _wait_ended(RUN, "clm-int")           # (wait_max_s is 0.01 s in this fixture)
    did = stages.advance(RUN)
    d = wave.run_dir(RUN)
    assert (d / "clm-int.final").exists(), did
    assert not [e for e in _events(RUN) if e["kind"] == "claims_held"]
    # Branch-only part (the control assertions above are green on the base too):
    # the record is read with the product's hardened JUnit reader, not prose.
    if claim_gate is None:
        return  # base: no end-of-stage record reader exists yet
    rec = claim_gate.record_from_scratch(wt, RUN, "clm-int")
    assert rec["tests_run"] == 12 and not rec["not_measured"], rec
    assert claim_gate.claim_findings(wt, rec, base="main")["claims"] == []


def test_a_held_integrator_that_fixes_its_report_clears_itself(waves):
    """RED on origin/main only in the sense that the hold does not exist there.
    The hold is re-derived from PR.md on every pass: a member that fixes its
    report is final on the next tick, never stuck."""
    _run_member(waves, RUN, "clm-int")
    wt = Path(wave.load_state(RUN)["agents"]["clm-int"]["worktree"])
    (wt / "scratch" / "second-run.txt").write_text("still bad\n")
    stages.advance(RUN)
    _wait_ended(RUN, "clm-int")
    stages.advance(RUN)
    d = wave.run_dir(RUN)
    assert (d / ("clm-int." + CLAIMS_HOLD)).exists()
    # The member then repairs its report out-of-band (a person's edit, or a
    # later resume by hand): the next pass re-derives "clean" and closes it.
    (wt / "scratch" / "PR.md").write_text("# INTEGRATOR report\n\nClaimed nothing numeric.\n")
    did = stages.advance(RUN)
    assert (d / "clm-int.final").exists(), did
    assert not (d / ("clm-int." + CLAIMS_HOLD)).exists()
    assert any(e["kind"] == "claims_cleared" for e in _events(RUN))


def test_a_lying_integrator_is_still_refused_by_the_land_test(waves, tmp_path,
                                                              monkeypatch):
    """Defence in depth, kept deliberately: the same unrecorded "12 passed"
    that the integrator-end check catches is ALSO refused by the land-test's
    own duty, on the duty's own measurement. The integrator-end check is an
    early, cheap read; the land-test remains the authority.

    The duty must be able to MEASURE (a cage that is available, and real
    pytest through the seam ``_measure`` takes): the claim comparison happens
    after the measurement, so a duty that could not run has no record to
    compare with and correctly reports "no test run in the record"."""
    from delfin.agent.swarm import landcheck
    from test_the_harness_runs_the_landers_self_check import Repo, _real_pytest

    repo = Repo(tmp_path, monkeypatch)
    repo.change("delfin/agent/sandbox.py",
                "LIMIT = 1\n\n\ndef allowed(path):\n"
                "    try:\n        return bool(path)\n    except ValueError:\n        raise\n")
    repo.change("tests/test_allowed.py",
                "from delfin.agent.sandbox import allowed\n\n\n"
                "def test_allowed_says_yes_to_a_path():\n"
                "    assert allowed('/tmp/x') is True\n")
    repo.change("scratch/PR.md",
                "# PACKAGE x\n\n## Measured\n\n- 12 passed, 0 failures\n")
    # scratch/ is gitignored in the fixture (as in a real member tree): the
    # bundle has to force it in, which is exactly the field shape of a member
    # that ships a report its branch carries.
    for args in (["git", "add", "-A"], ["git", "add", "-f", "scratch"]):
        subprocess.run(args, cwd=repo.wt, check=True)
    subprocess.run(["git", "commit", "-qm", "the bundle's change"], cwd=repo.wt,
                   check=True)
    seen: list[dict] = []
    real = landcheck.unsupported_claims

    def spy(wt, result):
        got = real(wt, result)
        seen.extend(got)
        return got

    monkeypatch.setattr(landcheck, "unsupported_claims", spy)
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""), budget_s=240.0)
    assert seen, "the duty never reached the claim check"
    assert any("12 passed" in f["claim"] for f in result.get("claims") or []), \
        result.get("claims")
    # The duty's finding uses the ONE wording, shared with the integrator note.
    assert any("claims '12 passed'" in f for f in result["findings"]), \
        result["findings"]


# -- one implementation, two callers ---------------------------------------


def test_the_claim_check_is_one_function_serving_both_callers(waves, monkeypatch):
    """RED on origin/main: ``claim_gate`` does not exist there.

    Monkeypatch the SINGLE implementation and drive BOTH real callers -- the
    land-test duty (``landcheck.run`` → ``unsupported_claims``) and the end of
    the integrate stage (``stages.advance`` → ``final_guard`` →
    ``integrator_end``). Both must observe the patch, proving they share one
    function object rather than a copy."""
    from delfin.agent.swarm import landcheck

    assert claim_gate is not None, \
        "base: no single claim implementation exists to monkeypatch"
    calls: list[str] = []
    real = claim_gate.claim_findings

    def spy(wt, record=None, **kw):
        calls.append(kw.get("base", "HEAD"))
        return real(wt, record, **kw)

    monkeypatch.setattr(claim_gate, "claim_findings", spy)

    # Caller 1: the integrator end, through the real stage loop.
    _run_member(waves, RUN, "clm-int")
    stages.advance(RUN)
    assert calls, "the integrate-stage end did not reach claim_gate.claim_findings"
    _wait_ended(RUN, "clm-int")
    n_stage = len(calls)
    calls.clear()

    # Caller 2: the land-test duty, through the re-exported name.
    claim_gate.unsupported_claims(Path("."), {"tests": [], "tests_run": 5})
    assert calls, "landcheck.unsupported_claims did not reach the same function"
    assert n_stage >= 1 and len(calls) >= 1
    # They are the same object, not two implementations.
    assert landcheck.unsupported_claims is claim_gate.unsupported_claims
    assert landcheck.ui_findings is claim_gate.ui_findings


# -- controls: nobody else is held ------------------------------------------


def test_a_plain_member_with_the_same_unsupported_claim_is_untouched(waves):
    """CONTROL, green on both sides: the check owns INTEGRATOR reports. An arm
    (no ``-int`` suffix) claiming the same unsupported "12 passed" closes as
    today -- its report is the integrator's to read and reject."""
    _run_member(waves, RUN, "clm-a1")
    did = stages.advance(RUN)
    d = wave.run_dir(RUN)
    assert (d / "clm-a1.final").exists(), did
    assert not (d / "clm-a1.claims_resumed").exists(), did
    assert not [e for e in _events(RUN) if e["kind"].startswith("claims")]


def test_a_member_with_no_report_is_left_to_the_deliverable_path(waves):
    """CONTROL, green on both sides: a missing PR.md is the deliverable hold's
    business, not a claim check on absent text. A claim check here would hold
    a member for a file it never wrote."""
    _run_member(waves, RUN, "clm-a2")
    t = wave.load_state(RUN)["agents"]["clm-a2"]
    (Path(t["worktree"]) / "scratch" / "PR.md").unlink()
    if claim_gate is None:
        return  # base: absent text is unchecked there (claim_gate is new)
    got = claim_gate.claim_findings(Path(t["worktree"]), {}, base="main")
    assert got == {"claims": [], "ui": [], "ui_error": "", "error": ""}, got


def test_an_unreadable_record_fails_closed(waves):
    """RED on origin/main (the class does not exist there). A record that
    exists but cannot be parsed must read as NOT MEASURED, never as clean:
    the member is told why, and the claim is refused."""
    _run_member(waves, RUN, "clm-int")
    wt = Path(wave.load_state(RUN)["agents"]["clm-int"]["worktree"])
    (wt / "scratch" / "run.xml").write_text("<not-junit at='all'>")
    assert claim_gate is not None, "base: no end-of-stage record reader exists"
    rec = claim_gate.record_from_scratch(wt, RUN, "clm-int")
    assert rec["not_measured"], rec
    got = claim_gate.claim_findings(wt, rec, base="main")
    assert got["claims"], got
    assert any("could not be read" in f["why"] for f in got["claims"]), got["claims"]
