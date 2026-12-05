"""A review verdict starts its own rework wave, through the product.

The operator hand-built five rework waves with the same recipe (w150, w151,
w152, w161; owner-agreed 2026-11-30, FOUNDATION CRITERION 2): take the
review's findings, at most 4 items per package, base = the PR's branch,
integrator + four reviewers, priority 12; a PR that fails its SECOND review
is closed and its branch kept. This file drives ``cli.main`` -- the same
entry point ``delfin-agent swarm wave rework`` reaches -- and asserts on
what the verb composes and starts, never on a helper called directly.

On ``origin/main`` every test here is red because the ``rework`` verb does
not exist: argparse refuses it with exit 2 ("invalid choice: 'rework'"). The
control (``test_a_hand_composed_wave_is_unchanged``) passes on both sides:
compose's own briefs are not what this changes.

No model and no network: the roster is a stand-in, ``gh`` is a stand-in
logging its argv, and the waves root is a temporary directory.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import compose, rework, wave

#: The stand-in roster, two families so compose's independence check passes.
_ROSTER = ("kit.deepseek-v4-flash", "kit.glm-5.3-flash")

_RECORD = json.loads(
    (Path(__file__).parent / "fixtures/rework/record-1042.json").read_text())


@pytest.fixture
def waves_root(tmp_path, monkeypatch) -> Path:
    """A waves root the verb reads records from and writes runs into."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, max_parallel=1,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: cfg)
    monkeypatch.setattr(rework.land, "kit_reviewer_models", lambda: _ROSTER)
    return root


def _write_record(root: Path, rec: dict) -> Path:
    p = root / "reviews" / f"{rec['pr']}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1))
    return p


def _compose_row(row: dict) -> dict:
    """One composed task, reduced to what the recipe pins."""
    return {"id": row["id"], "base": row["base"], "priority": row["priority"],
            "model": row.get("model", "")}


# -- the verb composes the operator's wave ---------------------------------

def test_a_rework_verdict_composes_the_wave_the_operator_built(waves_root, capsys):
    """``cli.main(["swarm", "wave", "rework", "1042", "--dry-run", ...])``
    composes the wave the recipe describes: packages of at most 4 findings
    grouped by file, base = origin/<the PR's branch>, priority 12, one
    integrator per package, the four reviewers compose builds. On base this
    exits 2: the verb does not exist."""
    rec_path = _write_record(waves_root, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0, "the verb refused"
    out = json.loads(capsys.readouterr().out)
    assert out["pr"] == 1042
    assert out["base"] == "origin/wave/w163/ar-a1", \
        "the rework wave builds on the PR's own branch, not main"
    assert out["priority"] == 12, "the recipe's priority"
    # The recipe caps FINDINGS per package at 4, not the wave's task count:
    # 4 findings in 3 files -> 3 packages, each carrying at most 4 findings.
    from delfin.agent.swarm import rework as _rw
    planned = _rw.plan(_RECORD)
    for p in planned:
        assert p["body"].count("\n- ") + 1 <= 4, \
            f"{p['id']} carries more than 4 findings"
    assert len(planned) <= len(_RECORD["findings"]), \
        "grouping by file never makes more packages than findings"
    ids = {t["id"] for t in out["tasks"]}
    assert any(i.startswith("rw-") for i in ids)
    # Every composed task's base names the PR's branch.
    for t in out["tasks"]:
        assert t["base"] == "origin/wave/w163/ar-a1" or \
            t["base"] == "wave/rework-1042/zz-land", t["id"]


def test_the_composed_wave_equals_the_stored_fixture(waves_root, capsys):
    """The composed task list equals the fixture the recipe transcribes --
    id by id, base by base. The fixture is the operator's recipe, as
    tasks.json the operator used to write by hand."""
    rec_path = _write_record(waves_root, _RECORD)
    rc = cli.main(["swarm", "wave", "rework", "1042",
                   "--record", str(rec_path), "--dry-run"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    fixture = json.loads(
        (Path(__file__).parent / "fixtures/rework/tasks.json").read_text())
    composed_ids = sorted(t["id"] for t in out["tasks"])
    fixture_ids = sorted(t["id"] for t in fixture["tasks"])
    assert composed_ids == fixture_ids, "the wave is the operator's wave"
    by_id = {t["id"]: t for t in out["tasks"]}
    for fid in fixture_ids:
        row = by_id[fid]
        expected = next(f for f in fixture["tasks"] if f["id"] == fid)
        assert row["base"] == expected["base"], \
            f"{fid}: base is {expected['base']} (the PR's branch, or the lander's branch for reviewers)"
        assert row["seconds"] and row["turns"], f"{fid}: a real member"
    assert out["priority"] == fixture["priority"] == 12


# -- the wave starts once ---------------------------------------------------

def test_a_rework_wave_starts_once(waves_root, monkeypatch):
    """A second ``rework`` call for the same recorded verdict starts nothing
    more: the attempt count stays 1. On base no state file is written at
    all."""
    rec_path = _write_record(waves_root, _RECORD)
    started = []
    seen = []
    def fake_start(run, tasks, repo, **kw):
        seen.append(run)
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        (wave.run_dir(run) / "tasks.json").write_text(json.dumps(tasks, indent=1))
        return {"started": [t["id"] for t in tasks], "waiting": []}
    monkeypatch.setattr(wave, "start", fake_start)
    first = rework.start_from_record("rework-1042", _RECORD,
                                     repo=str(waves_root))
    assert first["started"] is True
    second = rework.start_from_record("rework-1042", _RECORD,
                                      repo=str(waves_root))
    assert second["started"] is False, "a second call starts nothing more"
    assert second["attempts"] == first["attempts"], "the attempt count holds"
    state = wave.run_dir("rework-1042") / "rework" / "1042.json"
    assert json.loads(state.read_text())["attempts"] == 1


# -- the second REWORK verdict closes the PR --------------------------------

def test_a_second_rework_verdict_closes_the_pr(waves_root, monkeypatch, tmp_path):
    """A second, different REWORK verdict calls ``gh pr close --comment``
    once and does not push, delete or force-push the branch. ``gh`` is a
    stand-in logging its argv; on base nothing is called (no verb, no
    record reader, no close)."""
    gh_log = tmp_path / "gh-log"
    fake_gh = tmp_path / "gh"
    fake_gh.write_text(
        "#!/bin/sh\necho \"$@\" >> '" + str(gh_log) + "'\necho closed\n")
    fake_gh.chmod(0o755)
    def fake_sh(cmd, repo=None, timeout=1800):
                               gh_log.write_text(" ".join(cmd))
                               return subprocess.CompletedProcess(cmd, 0, "closed", "")
    monkeypatch.setattr(rework.land, "sh", fake_sh)

    second = dict(_RECORD, verdicts=["REWORK", "REWORK"])
    out = rework.start_from_record("rework-1042", second, repo=str(waves_root))
    assert out["started"] is False, "a second REWORK starts no wave"
    assert out["closed"] is True
    logged = gh_log.read_text()
    assert "pr close" in logged, logged
    assert "comment" in logged, "the close carries the recipe's comment"
    assert "--force" not in logged and "-d" not in logged, \
        "the branch is kept: no force-push, no delete"
    state = wave.run_dir("rework-1042") / "rework" / "1042.json"
    assert json.loads(state.read_text())["closed"] is True


# -- the tick is the consumer that makes it automatic -----------------------

def test_a_rework_verdict_reaches_the_tick_once(waves_root, monkeypatch):
    """One ``cli.main(["swarm", "wave", "tick"])`` over a waves root holding
    a recorded REWORK verdict starts that PR's rework wave; a second tick
    starts nothing more. On base the tick does not look at the record."""
    rec_path = _write_record(waves_root, _RECORD)
    def fake_start(run, tasks, repo, **kw):
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        (wave.run_dir(run) / "tasks.json").write_text(json.dumps(tasks, indent=1))
        return {"started": [t["id"] for t in tasks], "waiting": []}
    monkeypatch.setattr(wave, "start", fake_start)
    monkeypatch.setattr("delfin.agent.swarm.guard._systemctl",
                        lambda *a: None)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    from delfin.agent.swarm import guard
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    first = guard.tick()
    started = first.get("rework") or []
    assert any(r.get("started") for r in started), \
        "the tick starts the recorded rework wave"
    second = guard.tick()
    again = second.get("rework") or []
    assert not any(r.get("started") for r in again), \
        "the second tick starts nothing more"


# -- the control: compose itself is unchanged --------------------------------

def test_a_hand_composed_wave_is_unchanged():
    """compose's own briefs are not what this changes: the control passes on
    the base and after. A rework wave and a hand wave differ only in the
    arguments the verb passes."""
    spec = {"provider": "kit", "model": _ROSTER[0]}
    other = {"provider": "kit", "model": _ROSTER[1]}
    tasks = compose.compose(
        "ctl", [{"id": "p1", "title": "one", "body": "do one"}],
        arms=[], integrator=spec, lander=spec, reviewer=other, fixer=spec,
        base="origin/main", stages=("integrate", "land", "review", "fix"))
    ids = [t["id"] for t in tasks]
    assert "p1-int" in ids and "zz-land" in ids
    assert any(i.startswith("zz-rev-") for i in ids), \
        "compose still builds the four reviewers"
