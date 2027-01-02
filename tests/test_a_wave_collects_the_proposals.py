"""Every wave member is asked for proposals, and one verb collects them.

The 2026-12-29 triage measured the cost of the gap: compose.py never put
the PROPOSALS duty into a brief (only an operator's paste did -- 9 of 16
tasks, never the lander, reviewers or fixer), and the collector that read
the files dropped object-shaped ones, tripled duplicated rows and counted
kinds outside defect|friction|idea. These tests drive the PRODUCT entries:
``compose.compose`` (what ``delfin-agent swarm wave compose`` writes), and
``cli.main(["swarm", "wave", "proposals", ...])`` over a fabricated wave
state -- never a helper called directly where the claim is about reach.

``test_control_friction_verb_still_lists_runs`` passes on the base and on
the branch: the friction verb's parser shape is not what this changes.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import compose, wave


# Two families: compose refuses reviewers of the lander's family.
_M = {"glm": {"provider": "blablador", "model": "alias-glm-5.3-flash"},
      "ds": {"provider": "kit", "model": "kit.deepseek-v4-flash"}}

_PK = [{"id": "p1", "title": "one", "body": "do one"}]


def _composed(run: str = "wp", **kw) -> dict:
    spec = dict(arms=[_M["glm"]], integrator=_M["ds"], lander=_M["ds"],
                reviewer=_M["glm"], fixer=_M["ds"], base="origin/main")
    spec.update(kw)
    return {t["id"]: t for t in compose.compose(run, list(_PK), **spec)}


# -- point A: rule P reaches every role's brief, exactly once ----------------

def test_every_role_brief_carries_rule_p_exactly_once():
    """Fails on the base, where LANDING_RULES has no "P": the marker is
    absent from every brief (measured on origin/main: 0 of 9 tasks)."""
    tasks = _composed()
    marker = "PROPOSALS DUTY"
    path = "scratch/proposals.json"
    roles = ("p1-a1", "p1-int", "zz-land", "zz-fix",
             "zz-rev-behaviour", "zz-rev-tests", "zz-rev-safety",
             "zz-rev-claims", "zz-rev-adversary")
    for tid in roles:
        assert tid in tasks, f"{tid} is not composed"
        brief = tasks[tid]["brief"]
        assert marker in brief, f"{tid}: rule P missing"
        assert brief.count(path) == 1, f"{tid}: the path named {brief.count(path)}x"
        assert brief.count(marker) == 1, f"{tid}: the duty stated twice"


def test_rule_p_names_the_shape_and_the_honesty_rule():
    """The duty names the keys, the three kinds, and that an empty list is
    fine -- a brief that only says "write proposals" leaves the shape to
    each member, which is where the triage's shapes came from."""
    brief = _composed()["p1-a1"]["brief"]
    for needle in ("defect", "friction", "idea", "evidence", "why",
                   "An empty list is fine", "inventing items is not"):
        assert needle in brief, f"rule P does not say: {needle}"


# -- point B: the verb collects every shape honestly -------------------------

@pytest.fixture
def wave_run(tmp_path, monkeypatch):
    """A fabricated run: two members, each a different file shape."""
    root = tmp_path / "waves"
    run = "wp2"
    (root / run).mkdir(parents=True)
    wt_a = root / run / "p1-a1"
    wt_l = root / run / "zz-land"
    for w in (wt_a, wt_l):
        (w / "scratch").mkdir(parents=True)
    (wt_a / "scratch" / "proposals.json").write_text(json.dumps([
        {"kind": "defect", "file": "d/x.py", "line": 10,
         "what": "guard skips empty", "evidence": "pytest -q",
         "why": "silent pass"},
        {"kind": "proposal", "file": "d/y.py", "line": 5,
         "what": "odd kind stays"}]))
    (wt_l / "scratch" / "proposals.json").write_text(json.dumps(
        # the triage's dropped shape: an object, not a list
        {"context": [{"kind": "idea", "file": "d/x.py", "line": 10,
                      "what": "guard skips empty"}]}))
    state = {"repo": ".", "agents": {
        "p1-a1": {"worktree": str(wt_a), "log": str(root / run / "p1-a1.log"),
                  "started": time.time(),
                  "task": {"model": "m1",
                           "brief": "PROPOSALS DUTY"}},
        "zz-land": {"worktree": str(wt_l), "log": str(root / run / "zz-land.log"),
                    "started": time.time(),
                    "task": {"model": "m2",
                             "brief": "brief without the duty"}}}}
    (root / run / "state.json").write_text(json.dumps(state))
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    return root, run


def test_the_verb_collects_a_list_and_flattens_an_object(wave_run, capsys):
    """cli.main reaches the verb: an odd kind stays as kind_raw under idea,
    and the object-wrapped file flattens with the shape named -- on the
    base this exits 2 (no such verb)."""
    root, run = wave_run
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    by_what = {r["what"]: r for r in rep["proposals"]}
    row = by_what["odd kind stays"]
    assert row["kind"] == "idea" and row["kind_raw"] == "proposal"
    wrapped = by_what["guard skips empty"]
    assert wrapped["shape"] == "object-wrapped", wrapped
    assert "wp2/zz-land" in wrapped["members"], wrapped


def test_identical_rows_merge_with_their_members(wave_run, capsys):
    """The triage's triple: the same (kind, file, line, what) from two
    members becomes ONE row with count 2 and both members named."""
    root, run = wave_run
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text(
        json.dumps({"context": [{"kind": "defect", "file": "d/x.py",
                                 "line": 10, "what": "guard skips empty"}]}))
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    state["agents"]["zz-land"]["task"]["brief"] = "PROPOSALS DUTY"
    state_path.write_text(json.dumps(state))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    merged = [r for r in rep["proposals"] if r["what"] == "guard skips empty"
              and r.get("count")]
    assert len(merged) == 1, "the same proposal listed twice"
    assert merged[0]["count"] == 2
    assert merged[0]["members"] == ["wp2/p1-a1", "wp2/zz-land"]


def test_an_unreadable_file_is_a_row_not_a_drop(wave_run, capsys):
    """The triage's collector silently skipped one workspace. A file with
    a broken top level becomes one unreadable row naming the member and
    the error -- and it never merges with another member's row."""
    root, run = wave_run
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text("{oops")
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    bad = [r for r in rep["proposals"] if r["kind"] == "unreadable"]
    assert len(bad) == 1, bad
    assert bad[0]["id"] == "p1-a1"
    assert "not JSON" in bad[0]["what"], bad[0]

    # The never-merge rule, both members: a second member whose file broke
    # THE SAME WAY stays its own row -- one member's error must not be
    # hidden behind another's (the mutant keys unreadable rows by
    # (kind, what) instead of per member, folding them into one).
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text(
        "{oops the same way")
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    bad = [r for r in rep["proposals"] if r["kind"] == "unreadable"]
    assert len(bad) == 2, f"two members' errors must stay separate: {bad}"
    assert {b["id"] for b in bad} == {"p1-a1", "zz-land"}
    assert not any("count" in b for b in bad), "unreadable rows never merge"


def test_an_object_without_items_stays_one_unreadable_row_per_member(
        wave_run, capsys):
    """A file that parses but is an object with nothing in the duty's shape
    is a per-member unreadable row. Red before the fix: the kind
    normalisation relabelled it "idea" (its kind_raw is None), so two such
    members merged into one row with count 2 and read as a proposal."""
    root, run = wave_run
    for tid in ("p1-a1", "zz-land"):
        (root / run / tid / "scratch" / "proposals.json").write_text(
            json.dumps({"context": []}))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    bad = [r for r in rep["proposals"] if "not a list" in r["what"]]
    assert len(bad) == 2, bad
    assert {b["kind"] for b in bad} == {"unreadable"}, bad
    assert {b["id"] for b in bad} == {"p1-a1", "zz-land"}, bad
    assert not any("count" in b for b in bad), bad


# -- point C: the pipeline health per run -----------------------------------

def test_health_counts_started_briefs_files_and_missing_scratch(wave_run, capsys):
    """The operator's table: started, briefs_with_P, files_written,
    unreadable, empty lists, arm_scratch_missing. On the base the verb
    does not exist, so the table cannot be read there."""
    root, run = wave_run
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text("[]")
    # The landed health reads the briefs from the run's task list (the
    # composed briefs), not from the agents' state: write tasks.json too.
    tasks = [{"id": "p1-a1", "brief": compose.LANDING_RULES["P"],
              "provider": "", "model": "", "base": "main"},
             {"id": "zz-land", "brief": "brief without the duty",
              "provider": "", "model": "", "base": "main"}]
    (root / run / "tasks.json").write_text(json.dumps(tasks))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    h = next(r for r in rep["health"] if r["run"] == run)
    assert h["started"] == 2
    assert h["briefs_with_rule_P"] == 1, "the brief without the duty counted"
    assert h["files_written"] == 1, "only a non-empty list is written"
    assert h["empty_lists"] == 1, "an empty list is fine, and counted"


# -- point D: the launch records a collected arm's missing scratch ----------

_MEMBER = """import sys, time
print("member stub", flush=True)
time.sleep(0.2)
"""


def test_old_run_is_out_of_the_window_not_collected(wave_run, capsys):
    """collect(run_names=None) skips runs whose members all began more than
    ``days`` days ago; a NAMED run is answered whatever its age (the
    landed contract, compose.py's parser help: "a run whose members all
    started more than N days ago is left out" applies to un-named runs).
    The mutant swaps the cutoff ``or`` into ``and``, which walks stale
    runs as if they were fresh."""
    root, run = wave_run
    # The window reads the members' `started` timestamps from the wave
    # state, not the directory mtime: stamp every agent far outside the
    # 3-day window.
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    for a in state["agents"].values():
        a["started"] = 1_000_000.0
    state_path.write_text(json.dumps(state))
    code = cli.main(["swarm", "wave", "proposals", "--days", "3",
                     "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["proposals"] == [], "a stale run was collected"
    assert rep["health"] == [], "a stale run got a health row"


def test_a_run_started_exactly_at_the_cutoff_is_kept(wave_run, capsys,
                                                     monkeypatch):
    """The window gate is strict: ``max(began) < cutoff`` keeps a run whose
    newest member started exactly ``days`` ago. The mutant swaps ``<``
    for ``<=`` (proposals.py:207 in ``collect`` and :231 in ``health``
    carry the same gate), which drops that run -- the operator loses a
    run that sits exactly on the window's edge. The clock is frozen so
    the fixture's ``started`` stamp and the verb's ``cutoff`` are the
    same instant: strict ``<`` keeps the run, ``<=`` drops it. Fails on
    the base, where no boundary is pinned."""
    root, run = wave_run
    now = time.time()
    monkeypatch.setattr(time, "time", lambda: now)
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    for a in state["agents"].values():
        a["started"] = now - 3 * 86400.0
    state_path.write_text(json.dumps(state))
    code = cli.main(["swarm", "wave", "proposals", "--days", "3",
                     "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    # Strict <: began == cutoff is inside the window, the run is collected.
    runs = {r["run"] for r in rep["proposals"]}
    assert runs == {run}, "a run exactly at the cutoff was dropped"
    assert {h["run"] for h in rep["health"]} == {run}, \
        "a run exactly at the cutoff got no health row"
    # The named-run contract is the other half of the same gate: naming
    # the run answers it whatever its age. Under the ``is not None``
    # mutant a NAMED stale run is skipped (all three halves true), so the
    # run is stamped ancient here to kill that swap too.
    for a in state["agents"].values():
        a["started"] = 1_000_000.0
    state_path.write_text(json.dumps(state))
    code = cli.main(["swarm", "wave", "proposals", run, "--days", "3",
                     "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["proposals"] != [], "a named stale run was not answered"


def test_a_single_row_carries_no_merge_fields(wave_run, capsys):
    """merge() adds count/members only when MORE than one identical row
    exists AND the kind is one of the three: the mutant swaps ``and``
    for ``or``, which stamps merge fields onto single rows too."""
    root, run = wave_run
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    single = [r for r in rep["proposals"] if r["what"] == "odd kind stays"][0]
    assert "count" not in single, "a single row was stamped as merged"
    assert "members" not in single, "a single row got a member list"

    # The KINDS half of the gate: a row whose kind is one of the three is
    # mergeable in principle, but a SINGLE row still carries no merge
    # fields -- the mutant drops the ``len(rs) > 1`` half of the ``and``
    # and stamps count/members onto every row of a known kind, merged or
    # not. zz-land's "brief without the duty" member wrote nothing, so
    # p1-a1's second proposal ("odd kind stays" is a foreign kind; use a
    # new one) -- write a lone defect row with no twin.
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text(
        json.dumps([{"kind": "friction", "file": "solo.py", "line": 3,
                     "what": "lone friction row"}]))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    lone = [r for r in rep["proposals"] if r["what"] == "lone friction row"]
    assert len(lone) == 1, lone
    assert "count" not in lone[0], "a lone known-kind row was stamped"
    assert "members" not in lone[0], "a lone known-kind row got members"


def test_an_empty_list_is_the_duty_s_own_answer_not_unreadable(wave_run, capsys):
    """A member whose proposals.json is ``[]`` said "nothing to say" -- the
    duty's own empty-list answer. The mutant drops the ``not isinstance
    (doc, list)`` half of the malformed-document gate and stamps an
    ``unreadable`` row onto that member ("proposals.json is a list, not a
    list"), which a real run measured (2026-12-30, probe-b2): the row is a
    false error against an honest member. Fails on the base, where the
    gate stamps the row on every empty document."""
    root, run = wave_run
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    # zz-land's fixture writes an empty list; give p1-a1 one too, so the
    # empty answer is the only thing the member said.
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(
        json.dumps([]))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    # Under the mutant the empty-list member gets a row (kind normalized to
    # "idea", what "proposals.json is a list, not a list" -- the row the
    # real run showed). The honest answer: no row for that member at all.
    p1 = [r for r in rep["proposals"] if r["id"] == "p1-a1"]
    assert p1 == [], f"an honest empty list produced a row: {p1}"
    health = rep["health"][0]
    assert health["empty_lists"] == 1, health
    assert health["unreadable"] == 0, health


def test_a_friction_kind_passes_through_unrenamed(wave_run, capsys):
    """The three kinds are exact: the mutant drops one element of KINDS,
    and a row already carrying that kind gets renamed to ``idea`` with a
    ``kind_raw`` -- the file's own word erased."""
    root, run = wave_run
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(
        json.dumps([{"kind": "friction", "file": "a.py", "line": 1,
                     "what": "stays friction", "evidence": "e", "why": "w"}]))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    row = {r["what"]: r for r in rep["proposals"]}["stays friction"]
    assert row["kind"] == "friction", "friction was renamed away"
    assert row["kind_raw"] is None, "a known kind was given a raw kind"


def test_a_member_without_a_worktree_is_not_counted_as_written(wave_run,
                                                               capsys):
    """member_has_file returns False when the worktree is gone (OSError):
    the mutant flips that ``return False`` to True, and the health table
    counts a member whose worktree was deleted as having written."""
    root, run = wave_run
    gone = root / run / "p1-gone"
    gone.mkdir()
    agents = wave.load_state(run)["agents"]
    agents["p1-gone"] = {"worktree": str(gone), "task": {"brief": "b"}}
    wave._save_state(run, {"agents": agents})
    shutil.rmtree(gone)
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    h = next(r for r in rep["health"] if r["run"] == run)
    assert h["files_written"] == 2, "a deleted worktree was counted as written"


def test_a_missing_arm_scratch_is_recorded_by_the_launch(tmp_path, monkeypatch):
    """Point D through the REAL launch: an integrator whose collect list
    names an arm whose scratch is missing got its report unreachable --
    ``_copy_in`` skipped it in silence (the triage's v5-routing-picks).
    The launch records ONE ``arm_scratch_missing`` event; the control arm
    (scratch present) records none. Real git, real worktrees, real event
    log; the member spawn is a stub script (the cage cannot run a model)."""
    root = tmp_path / "waves"
    run = "wd1"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"],
                 ["config", "extensions.worktreeConfig", "true"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    # The arm's worktrees in the wave's own layout: one WITH scratch
    # (control), one WITHOUT it. run_dir(orun)/<tid> is where the copy
    # loop reads them.
    a = root / run / "p1-a1"
    b = root / run / "p1-b1"
    a.mkdir(parents=True)
    b.mkdir(parents=True)
    (a / "scratch").mkdir(parents=True)
    (a / "scratch" / "PR.md").write_text("lands")
    cfg = dict(wave._DEFAULTS, waves_root=str(root), repo=str(repo),
               min_available_gb=0, max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, "-c", "import time; time.sleep(0.2)"])
    run = "wd1"
    # the run dir exists (the event log lives beside the state)
    (root / run).mkdir(parents=True, exist_ok=True)

    def _task(tid):
        return {"id": tid, "brief": "b", "provider": "", "model": "",
                "base": "main"}

    # Point D through the REAL _launch: the copy loop at wave.py:1316-1326
    # is product code the gate mutates; replaying it here would test a
    # copy, not DELFIN. _launch itself records the event on the branch;
    # on origin/main it records nothing, so this is red there.
    task = _task("p1-int")
    task["collect"] = ["wd1/p1-a1", "wd1/p1-b1"]
    info = wave._launch(run, task, repo)
    assert info["worktree"], "the integrator's worktree is the launch's own"
    wt_int = Path(info["worktree"])
    events = [e for e in wave.events(run)["events"]
              if e.get("kind") == "arms_scratch_missing"]
    assert len(events) == 1, "only the arm WITHOUT scratch is recorded"
    assert events[0]["id"] == "p1-int" and events[0]["ref"] == "wd1/p1-b1"
    # and the arm WITH scratch was really copied (the copy still works):
    assert (wt_int / "scratch/arms/p1-a1/PR.md").exists()
    assert not (wt_int / "scratch/arms/p1-b1/PR.md").exists()


# -- the control: passes on the base and on the branch ----------------------

def test_a_member_text_cannot_smuggle_a_terminal_escape(wave_run, capsys):
    """A member's proposals.json text reaches the operator's terminal through
    ``format_report``. A member could put ESC, BEL or a CR into a ``what``
    field to forge a line or smuggle a clipboard escape (OSC 52). The report
    must carry no control character. Red on the pre-fix bundle: ``_clean``
    collapsed whitespace (so CR/LF went) but ESC (\\x1b) and BEL (\\x07) are
    not whitespace and survived into the printed row."""
    root, run = wave_run
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    # p1-a1's fixture writes a plain list; overwrite it with a control-laden one
    evil = [{"kind": "defect", "file": "d/x.py", "line": 1,
             "what": "before \x1b]52;c;PHI\x07 forged\r\nLINE two \x1b[31mred"}]
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(json.dumps(evil))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    row = [r for r in rep["proposals"] if r["what"].startswith("before")]
    assert len(row) == 1, rep["proposals"]
    text = row[0]["what"]
    for ch, name in [("\x1b", "ESC"), ("\x07", "BEL"), ("\r", "CR"),
                     ("\n", "LF"), ("\x9b", "C1-CSI")]:
        assert ch not in text, f"{name} survived into the report: {text!r}"
    # A bidi override or a zero-width character reorders or hides what the
    # operator reads: the report carries none of them either.
    evil = [{"kind": "defect", "file": "d/x.py", "line": 2,
             "what": "bidi \u202eevil\u2066 zw\u200bsp"}]
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(json.dumps(evil))
    assert cli.main(["swarm", "wave", "proposals", run, "--json"]) == 0
    rep2 = json.loads(capsys.readouterr().out)
    row2 = [r for r in rep2["proposals"] if r["what"].startswith("bidi")]
    assert len(row2) == 1, rep2["proposals"]
    for ch in ("\u202e", "\u2066", "\u200b"):
        assert ch not in row2[0]["what"], (hex(ord(ch)), row2[0]["what"])
    for ch, name in [("\x1b", "ESC"), ("\x07", "BEL"), ("\r", "CR"),
                     ("\n", "LF"), ("\x9b", "C1-CSI")]:
        assert ch not in text, f"{name} survived into the report: {text!r}"
    # and the human path (format_report) carries no control character either
    # (format_report's own "\n" line separators are structure, not smuggling)
    from delfin.agent.swarm import proposals
    human = proposals.format_report(rep)
    assert not any(ord(c) < 32 and c != "\n" for c in human), human


# -- the control: passes on the base and on the branch ----------------------

def test_control_friction_verb_still_lists_runs(wave_run, capsys):
    """The friction verb's parser shape is untouched: it answers JSON.
    Green on the base (the verb exists there) and on the branch, so the
    red tests above name THIS change and not the parser rewrite."""
    code = cli.main(["swarm", "wave", "friction", "wp2"])
    assert code == 0
    out = capsys.readouterr().out
    assert isinstance(json.loads(out), dict)


# -- final-tier findings: absent files, and the line field from a member -----

def test_a_member_that_wrote_no_file_is_absent_not_unreadable(wave_run, capsys):
    """Not writing scratch/proposals.json is a measurement (health), not a
    broken file: no unreadable row, and health counts it in neither the
    written nor the unreadable column."""
    root, run = wave_run
    (root / run / "zz-land" / "scratch" / "proposals.json").unlink()
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    assert not [r for r in rep["proposals"] if r["kind"] == "unreadable"], \
        rep["proposals"]
    h = next(r for r in rep["health"] if r["run"] == run)
    assert h["unreadable"] == 0, h
    assert h["files_written"] == 1, h


def test_a_member_line_field_cannot_smuggle_an_escape_into_the_text_report(
        wave_run, capsys):
    """The human report prints ``file:line``; ``line`` comes from the
    member's JSON like every other field, so it is cleaned like them."""
    root, run = wave_run
    evil = [{"kind": "defect", "file": "d/x.py",
             "line": "1\x1b]52;c;PHI\x07", "what": "w"}]
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(
        json.dumps(evil))
    code = cli.main(["swarm", "wave", "proposals", run])
    assert code == 0
    out = capsys.readouterr().out
    assert not any(ord(c) < 32 and c != "\n" for c in out), repr(out)


def test_a_member_line_that_is_not_a_scalar_does_not_end_the_verb(
        wave_run, capsys):
    """A list or object as ``line`` is a member's mistake, not a crash of
    the operator's verb (it was a merge key, and a list is unhashable)."""
    root, run = wave_run
    odd = [{"kind": "defect", "file": "d/x.py", "line": [1, 2], "what": "a"},
           {"kind": "defect", "file": "d/x.py", "line": {"n": 1}, "what": "b"}]
    (root / run / "p1-a1" / "scratch" / "proposals.json").write_text(
        json.dumps(odd))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    assert {"a", "b"} <= {r["what"] for r in rep["proposals"]}
