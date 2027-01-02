"""The proposals duty and the verb that collects it (package e-proposals-pipeline).

Measured 2026-12-29 (ops/proposals/TRIAGE-20261229.md, "Pipeline health", over
the 90 runs whose state changed in three days): 553 started members had no
PROPOSALS line at all and no spec written since 2026-12-27 without the
operator's pasting script carried it (0 of 200 composed tasks); the
operator's collector dropped one file whose top level was an object instead
of a list, accepted kinds outside defect|friction|idea and listed the same
proposal up to three times; and one integrator workspace had no
scratch/arms/<arm>/ for one of its arms.

Three product claims, each driven from its own entry point:

* rule P reaches EVERY composed brief (``swarm wave compose``, the CLI route
  an operator builds a wave with -- tests/test_a_composed_wave_carries_the_
  landing_lessons.py drives it through ``build_parser`` + ``run_args``);
* ``collect`` and ``health`` read every member's scratch/proposals.json
  through the wave state, keep and merge what the collector dropped
  (``delfin-agent swarm wave proposals``, through ``cli.main``);
* a collected arm whose notes are gone is recorded as an event, not lost
  (``wave._launch``, the stage that copies arms' scratch).

RED ON THE BASE for the reason each test names: the base has no rule "P"
(no PROPOSALS DUTY heading in any brief, no "P" in BUILD_RULES), no
``delfin.agent.swarm.proposals`` module (ImportError) and no
``arms_scratch_missing`` event. The control test -- a wave with rule P in
the data still composes, and rule P is composed exactly once -- is green on
both trees.
"""
from __future__ import annotations

import io
import json
import time
from contextlib import redirect_stderr, redirect_stdout

import pytest

from delfin.agent.cli import build_parser
from delfin.agent.swarm import compose, wave

# -- the rig: a tmp waves root, no live repository, no host state ----------------

_M = {"glm": {"provider": "p-glm", "model": "m-glm"},
      "ds": {"provider": "p-ds", "model": "m-ds"}}

_PK = [{"id": "p1", "title": "one", "body": "do one"},
       {"id": "p2", "title": "two", "body": "do two"}]

_NOW = time.time()


def _settings(tmp_path, monkeypatch):
    """Point ``wave.root()`` at a tmp directory: nothing here touches the
    operator's real waves root, and no run is started or stopped."""
    root = tmp_path / "waves"
    root.mkdir()
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    return root


def _member(root, run: str, tid: str, *, doc=None, started=None,
            brief: str = "work") -> None:
    """One member on disk the way ``wave.start`` writes it: a task, a state
    record and (optionally) the worktree with its scratch/proposals.json.
    The run's state and task list ACCUMULATE: a second member joins the
    first, it does not replace it."""
    d = root / run
    task = {"id": tid, "brief": brief, "base": "main"}
    d.mkdir(parents=True, exist_ok=True)
    tasks_path, state_path = d / "tasks.json", d / "state.json"
    tasks = json.loads(tasks_path.read_text()) if tasks_path.exists() else []
    tasks.append(task)
    tasks_path.write_text(json.dumps(tasks))
    state = (json.loads(state_path.read_text()) if state_path.exists()
             else {"repo": str(tmp_repo(root)), "agents": {}})
    state["agents"][tid] = {"pid": -1, "worktree": str(d / tid),
                            "branch": f"wave/{run}/{tid}",
                            "log": str(d / f"{tid}.log"),
                            "started": _NOW if started is None else started,
                            "task": task}
    state_path.write_text(json.dumps(state))
    wt = d / tid
    wt.mkdir(exist_ok=True)
    if doc is not _MISSING:
        (wt / "scratch").mkdir(exist_ok=True)
        if doc is not _ABSENT:
            (wt / "scratch" / "proposals.json").write_text(json.dumps(doc))


class _Sentinel:
    pass


_MISSING = _Sentinel()   # no worktree record at all
_ABSENT = _Sentinel()    # a worktree with no proposals.json


def tmp_repo(root):
    """A path the state record names; no command runs against it here."""
    return root.parent / "repo"


def _cli(argv: list[str]) -> tuple[int, str, str]:
    """``delfin-agent <argv>`` through the real entry point."""
    from delfin.agent.cli import main
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        rc = main(["swarm", *argv])
    return int(rc or 0), out.getvalue(), err.getvalue()


# -- A: rule P reaches every composed brief --------------------------------------

def test_every_composed_brief_carries_the_proposals_duty_exactly_once(tmp_path, monkeypatch):
    """``swarm wave compose`` builds the wave an operator starts; its task
    file must carry the PROPOSALS duty once in EVERY brief -- arm,
    integrator, lander, every reviewer and the fixer. The package bodies
    never mention proposals: the duty must come from the harness.

    Red on the base: no brief carries 'PROPOSALS DUTY' (no rule "P" exists),
    and 'P' is not in compose.BUILD_RULES.
    """
    _settings(tmp_path, monkeypatch)
    spec = {"packages": _PK, "arms": [_M["glm"], _M["ds"]], "integrator": _M["ds"],
            "lander": _M["ds"], "reviewer": _M["glm"], "fixer": _M["ds"],
            "base": "origin/main"}
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps(spec))
    out_file = tmp_path / "tasks.json"
    rc, out, err = _cli(["wave", "compose", "wP", str(spec_file),
                         "--out", str(out_file)])
    assert rc == 0, err or out
    tasks = {t["id"]: t for t in json.loads(out_file.read_text())}
    # every role the package names: arms, integrator, lander, reviewers, fixer
    roles = [tid for tid in tasks
             if tid.endswith(("-a1", "-a2", "-int"))
             or tid.startswith(("zz-land", "zz-fix", "zz-rev-"))]
    assert len(roles) >= 9, sorted(tasks)      # 4 arms + 2 int + land + fix + reviewers
    for tid in roles:
        brief = tasks[tid]["brief"]
        assert brief.count("PROPOSALS DUTY") == 1, f"{tid}: {brief.count('PROPOSALS DUTY')}x"
        assert "scratch/proposals.json" in tasks[tid]["brief"], tid
    assert "P" in compose.BUILD_RULES and "P" in compose.FIXER_RULES
    assert "P" in compose.LANDER_RULES


def test_the_duty_text_is_the_measured_shape_and_nothing_more(tmp_path, monkeypatch):
    """The duty asks for the JSON list the collector could read: the three
    kinds, the five fields, 'an empty list is fine', 'inventing items is
    not'. Red on the base: rule "P" does not exist there."""
    _settings(tmp_path, monkeypatch)
    text = compose.LANDING_RULES["P"]
    for piece in ("defect|friction|idea", "scratch/proposals.json",
                  '"kind"', '"file"', '"line"', '"what"', '"evidence"', '"why"',
                  "empty list is fine", "inventing items is not"):
        assert piece in text, piece


# -- B: collect reads, keeps, merges ----------------------------------------------

def test_the_verb_collects_keeps_and_merges_what_the_collector_dropped(tmp_path, monkeypatch):
    """The shapes the operator's collector got wrong, through the real CLI:
    an object-of-lists is flattened, a foreign kind survives as "idea" with
    its original in kind_raw, an unreadable file is named, identical rows
    merge with count and members, evidence and why are kept.

    Red on the base: ``delfin-agent swarm wave proposals`` is not a verb
    there (argparse refuses it, rc 2).
    """
    root = _settings(tmp_path, monkeypatch)
    _member(root, "r1", "m1", doc=[{"kind": "defect", "file": "a.py", "line": 7,
                                    "what": "the thing", "evidence": "cmd out",
                                    "why": "because"}])
    _member(root, "r1", "m2", doc={"context": [{"kind": "proposal", "file": "a.py",
                                                "line": 7, "what": "the thing",
                                                "why": "filled later"}]})
    _member(root, "r1", "m3", doc=[{"kind": "missing guard", "file": "b.py",
                                    "line": 1, "what": "guard it"}])
    _member(root, "r1", "m6", doc=[{"kind": "friction", "file": "f.py",
                                    "line": 9, "what": "the gate fired"}])
    _member(root, "r1", "m4", doc=[{"kind": "idea", "file": "c.py", "line": 2,
                                    "what": "bad json"}])
    (root / "r1" / "m4" / "scratch" / "proposals.json").write_text("{not json")
    _member(root, "r1", "m5", doc=_ABSENT)

    rc, out, err = _cli(["wave", "proposals", "r1", "--json"])
    assert rc == 0, err or out
    rep = json.loads(out)
    rows = rep["proposals"]
    by = {(r["file"], r["line"]): r for r in rows if r["file"]}

    merged = by[("a.py", 7)]
    assert merged["count"] == 2 and merged["members"] == ["r1/m1", "r1/m2"], merged
    assert merged["kind"] == "defect", "the first copy's kind stands"
    assert merged["evidence"] == "cmd out", "the first copy's evidence stands"
    assert merged["why"] == "because", "the first copy's why stands (filled, not empty)"

    foreign = by[("b.py", 1)]
    assert foreign["kind"] == "idea" and foreign["kind_raw"] == "missing guard", foreign

    kept = by[("f.py", 9)]
    assert kept["kind"] == "friction", "the known kind friction survives, not coerced"

    # The exact row count: the merged defect, the foreign kind, friction
    # and the unreadable broken JSON. The member that wrote no file (m5)
    # gives no row: not writing is what health counts, and an absent file
    # counted as unreadable would make every silent member a broken one. A
    # stray row (a document shape the module did not expect) would show here.
    assert len(rows) == 4, rows
    kinds = {r["kind"] for r in rows}
    assert kinds == {"defect", "idea", "friction", "unreadable"}, kinds
    unreadable = [r for r in rows if r["kind"] == "unreadable"]
    assert [r["id"] for r in unreadable] == ["m4"], unreadable

    # The verb's own window: r1 is recent, so --days 3 keeps it; the health
    # row is the number the operator watches.
    health = rep["health"][0]
    assert health["run"] == "r1" and health["members"] == 6, health


def test_the_window_leaves_out_a_run_whose_members_all_started_long_ago(tmp_path, monkeypatch):
    """collect(run_names=None) skips runs whose members all began more than
    ``days`` days ago; a NAMED run is answered whatever its age.

    Red on the base: no such verb exists.
    """
    root = _settings(tmp_path, monkeypatch)
    old = _NOW - 40 * 86400
    _member(root, "old", "m1", doc=[{"kind": "idea", "file": "o.py", "line": 1,
                                     "what": "old run"}], started=old)
    _member(root, "fresh", "m1", doc=[{"kind": "idea", "file": "f.py", "line": 2,
                                       "what": "fresh run"}])
    rc, out, err = _cli(["wave", "proposals", "--json"])
    assert rc == 0, err or out
    rep = json.loads(out)
    runs = {r["run"] for r in rep["proposals"] if r["file"]}
    assert "fresh" in runs and "old" not in runs, runs
    # The same window bounds the health rows: the old run has no health row.
    health_runs = {h["run"] for h in rep["health"]}
    assert "fresh" in health_runs and "old" not in health_runs, health_runs
    # named: the window does not apply
    rc, out, err = _cli(["wave", "proposals", "old", "--json"])
    assert rc == 0 and "o.py" in out, (rc, out, err)


def test_a_control_run_with_no_members_anwers_cleanly(tmp_path, monkeypatch):
    """CONTROL -- green on the base's shape too: an empty waves root makes
    the verb answer with an empty report and exit 0, never a traceback.
    (On the base the verb does not exist, so this test is red there for the
    same reason as its siblings -- it pins the shape, not the change.)"""
    _settings(tmp_path, monkeypatch)
    rc, out, err = _cli(["wave", "proposals", "--json"])
    assert rc == 0, err or out
    rep = json.loads(out)
    assert rep["proposals"] == [] and rep["health"] == []


# -- C: the health number ----------------------------------------------------------

def test_health_counts_who_was_asked_and_who_answered(tmp_path, monkeypatch):
    """The per-run number: briefs that carried rule P exactly once, files
    written, unreadable, empty lists. A brief carrying the duty TWICE is not
    counted as asked (the ==1 is the rule).

    Red on the base: no such verb.
    """
    root = _settings(tmp_path, monkeypatch)
    duty = compose.LANDING_RULES["P"]
    _member(root, "h1", "asked", doc=[{"kind": "idea", "file": "x", "line": 1, "what": "y"}],
            brief=f"do it\n\n{duty}")
    _member(root, "h1", "twice", doc=_ABSENT, brief=f"{duty}\n{duty}")
    _member(root, "h1", "silent", doc=_ABSENT, brief="no duty here")
    _member(root, "h1", "empty", doc=[], brief="x")
    rc, out, err = _cli(["wave", "proposals", "h1", "--json"])
    assert rc == 0, err or out
    h = json.loads(out)["health"][0]
    assert h["members"] == 4 and h["started"] == 4, h
    assert h["briefs"] == 4 and h["briefs_with_rule_P"] == 1, h
    assert h["files_written"] == 1 and h["empty_lists"] == 1, h


# -- D: a collected arm whose notes are gone ---------------------------------------

def test_a_collected_arm_with_no_worktree_is_recorded_as_an_event(tmp_path, monkeypatch):
    """``wave._launch`` copies the collected arms' scratch/ into the
    integrator's worktree; an arm whose worktree is gone used to raise
    inside the copy and lose the arm silently (measured: v5-routing-picks).
    The stage now records ``arms_scratch_missing`` and moves on.

    Red on the base: no ``arms_scratch_missing`` event is written (and the
    launch dies on the missing source before any record).
    """
    root = _settings(tmp_path, monkeypatch)
    import delfin.agent.swarm.approval as approval
    monkeypatch.setattr(approval, "hold_reason", lambda run: "")
    _member(root, "d1", "gone", doc=_ABSENT)          # the arm: no scratch to copy
    (root / "d1" / "gone").mkdir(exist_ok=True)       # its worktree is gone: remove below
    import shutil
    shutil.rmtree(root / "d1" / "gone")

    task = {"id": "integ", "brief": "integrate", "base": "main",
            "collect": ["d1/gone"]}
    repo = tmp_repo(root)
    repo.mkdir(exist_ok=True)
    monkeypatch.setattr(wave, "refuse_launch", lambda run: None)
    monkeypatch.setattr(wave, "_reap_children", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda *a, **kw: ["false"])
    monkeypatch.setattr(wave, "_member_pin", lambda cfg: "1")
    monkeypatch.setattr(wave, "pick_key", lambda provider, cfg: "")
    monkeypatch.setattr(wave, "denied_local_paths", lambda repo, cfg: [])
    monkeypatch.setattr(wave, "_hidden", lambda *a, **kw: [])
    monkeypatch.setattr(wave, "_provider_keys_not_this_members", lambda p: [])
    monkeypatch.setattr(wave.host_headroom, "member_env",
                        lambda cfg, r, t, env: None, raising=False)
    monkeypatch.setattr(wave.host_headroom, "after_spawn",
                        lambda cfg, pid: None, raising=False)
    monkeypatch.setattr(wave, "_worktree_back", lambda repo, wt, branch, base: None)
    monkeypatch.setattr(wave, "_git_config_set", lambda *a, **kw: None)
    # No git registration in this rig: the member's own config write (worktree_config) is stubbed.
    from delfin.agent.swarm import worktree_config
    monkeypatch.setattr(worktree_config, "set_member_key", lambda *a, **kw: None)
    started = []
    monkeypatch.setattr(wave, "_keep_child", lambda proc: started.append(proc))
    wave._launch("d1", task, repo)
    events = [json.loads(line) for line in
              (root / "d1" / "events.jsonl").read_text().splitlines()]
    missing = [e for e in events if e.get("kind") == "arms_scratch_missing"]
    assert len(missing) == 1 and missing[0]["ref"] == "d1/gone", events


# -- the verb's own refusals --------------------------------------------------------

def test_a_named_run_that_was_never_started_is_refused(tmp_path, monkeypatch):
    """The gate the other list verbs pass through: a typo reads as a refusal,
    not as a run with nothing to count. Red on the base: no such verb."""
    _settings(tmp_path, monkeypatch)
    rc, out, err = _cli(["wave", "proposals", "nosuchrun"])
    assert rc != 0 and "nosuchrun" in (err + out), (rc, out, err)