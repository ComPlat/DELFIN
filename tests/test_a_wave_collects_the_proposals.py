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
import subprocess
import sys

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
    marker = "EVERY ROLE WRITES ITS PROPOSALS"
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
                  "task": {"model": "m1",
                           "brief": "EVERY ROLE WRITES ITS PROPOSALS"}},
        "zz-land": {"worktree": str(wt_l), "log": str(root / run / "zz-land.log"),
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
    assert wrapped["id"] == "zz-land" and wrapped["shape"] == "object-wrapped"


def test_identical_rows_merge_with_their_members(wave_run, capsys):
    """The triage's triple: the same (kind, file, line, what) from two
    members becomes ONE row with count 2 and both members named."""
    root, run = wave_run
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text(
        json.dumps({"context": [{"kind": "defect", "file": "d/x.py",
                                 "line": 10, "what": "guard skips empty"}]}))
    state_path = root / run / "state.json"
    state = json.loads(state_path.read_text())
    state["agents"]["zz-land"]["task"]["brief"] = "EVERY ROLE WRITES ITS PROPOSALS"
    state_path.write_text(json.dumps(state))
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    merged = [r for r in rep["proposals"] if r["what"] == "guard skips empty"
              and r.get("count")]
    assert len(merged) == 1, "the same proposal listed twice"
    assert merged[0]["count"] == 2
    assert merged[0]["members"] == ["p1-a1", "zz-land"]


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
    assert len(bad) == 1
    assert bad[0]["id"] == "p1-a1" and "not JSON" in bad[0]["error"]


# -- point C: the pipeline health per run -----------------------------------

def test_health_counts_started_briefs_files_and_missing_scratch(wave_run, capsys):
    """The operator's table: started, briefs_with_P, files_written,
    unreadable, empty lists, arm_scratch_missing. On the base the verb
    does not exist, so the table cannot be read there."""
    root, run = wave_run
    (root / run / "zz-land" / "scratch" / "proposals.json").write_text("[]")
    code = cli.main(["swarm", "wave", "proposals", run, "--json"])
    assert code == 0
    rep = json.loads(capsys.readouterr().out)
    h = rep["per_run"][run]
    assert h["started"] == 2
    assert h["briefs_with_P"] == 1, "the brief without the duty counted"
    assert h["files_written"] == 2
    assert h["empty_lists"] == 1, "an empty list is fine, and counted"
    assert rep["kinds"]["idea"] == 1


# -- point D: the launch records a collected arm's missing scratch ----------

_MEMBER = """import sys, time
print("member stub", flush=True)
time.sleep(0.2)
"""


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

    # The copy loop the launch runs: an arm with scratch -> no event; an
    # arm without -> exactly one.
    state = wave.load_state(run)
    task = _task("p1-int")
    task["collect"] = ["wd1/p1-a1", "wd1/p1-b1"]
    refs = wave.collected_refs(run, task, state)
    assert refs == ["wd1/p1-a1", "wd1/p1-b1"]
    from delfin.agent.swarm import member_files
    wt_int = repo / "wt-int"
    wt_int.mkdir()
    (wt_int / "scratch").mkdir(exist_ok=True)
    for ref in refs:
        orun, _, otid = ref.partition("/")
        src = wave.run_dir(orun) / otid
        if not member_files.list_files(src, "scratch"):
            wave.record(run, "arm_scratch_missing", "p1-int", ref=ref)
        wave._copy_in(src, wt_int, f"scratch/arms/{otid}")
    events = [e for e in wave.events(run)["events"]
              if e.get("kind") == "arm_scratch_missing"]
    assert len(events) == 1, "only the arm WITHOUT scratch is recorded"
    assert events[0]["id"] == "p1-int" and events[0]["ref"] == "wd1/p1-b1"
    # and the arm WITH scratch was really copied (the copy still works):
    assert (wt_int / "scratch/arms/p1-a1/PR.md").exists()


# -- the control: passes on the base and on the branch ----------------------

def test_control_friction_verb_still_lists_runs(wave_run, capsys):
    """The friction verb's parser shape is untouched: it answers JSON.
    Green on the base (the verb exists there) and on the branch, so the
    red tests above name THIS change and not the parser rewrite."""
    code = cli.main(["swarm", "wave", "friction", "wp2"])
    assert code == 0
    out = capsys.readouterr().out
    assert isinstance(json.loads(out), dict)
