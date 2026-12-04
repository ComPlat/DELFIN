"""A swarm role's model comes from a measured table, and a moved alias is caught.

Measured 2026-12-03 over 168 packages: arms chosen by a one-shot answer
benchmark committed in 10 % of their seats (``qwen3.8``) and 4 %
(``muse-spark``), while ``deepseek-v4.1-flash-at-hzdr`` committed in 84 %.
Nothing in the product compared a role's model with a role's result:
``compose.compose()`` copied ``{provider, model}`` from whoever wrote the
spec, ``wave.validate_tasks()`` and ``wave.start()`` never looked at the
model, and ``guard.held()`` keys holds by the model STRING -- so an alias
that silently changed which model it serves (``alias-large`` became an
alias of ``qwen3.8``) was invisible to every one of them.

RED on the base, GREEN here. What each test pins, and what makes it fail on
``origin/main``:

  (a) ``compose`` naming a not-admitted model raises, naming the best --
      on the base it composes the task on that model;
  (b) the same with ``model_override`` (until in the future) composes, the
      override is on the tasks, and one ``model_override`` event is
      recorded -- on the base no such event is ever written;
  (c) ``until`` in the past -> ``validate_tasks`` refuses -- on the base
      the identical task list validates;
  (d) the table says a row resolves to A, the resolver answers B ->
      ``start()`` puts the task in ``held`` as ``alias-drift`` and launches
      nothing -- on the base the member starts;
  (e) three commits with dropped lines rank BELOW one commit with kept
      lines (the anti-commit-count case) -- on the base there is no
      measure to run at all;
  (f) with no table the composed list and the start are exactly what the
      base did, plus one notice -- the control that makes the rest a
      change and not a break;
  (g) ``"auto"`` arms get the table's best, and ``wave status`` lists that
      model -- on the base the model is the literal string "auto".
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import compose, wave


def _adm():
    """The module under test, imported when a test needs it.

    Not at module level on purpose: on the base the whole file would then
    fail to COLLECT, and every case would read as red for one reason (a
    missing module) instead of the reason it names -- compose composing an
    unmeasured model, start launching a drifted alias, and so on. Imported
    here, each test fails on its own behaviour on the base.
    """
    from delfin.agent.swarm import admission
    return admission

def _reset_prober(monkeypatch) -> None:
    """Start an alias probe pass with a fresh budget.

    Guarded because the attribute is this change's: a test that patches it
    unguarded fails on the base for the missing attribute rather than for the
    behaviour it names, which is a red for the wrong reason. Where there is
    no ``_PROBER`` there is no probe cache either, and nothing to reset.
    """
    if hasattr(wave, "_PROBER"):
        monkeypatch.setattr(wave, "_PROBER", None)


_M = {"glm": {"provider": "blablador", "model": "alias-glm-5.3-flash"},
      "ds": {"provider": "kit", "model": "kit.deepseek-v4-flash"}}

_PK = [{"id": "p1", "title": "one", "body": "do one"}]


def _table(**rows) -> dict:
    """A fixture table with one measured row per (role, model) in ``rows``:
    ``_table(arm={...}, integrator={...})``.

    Every role a wave names must be measured, so the roles a test does not
    care about get a row for the spec's own models: a table that measured
    only ``arm`` would (rightly) refuse the lander and the reviewer, and the
    test would then be measuring that refusal instead of its own case.
    """
    out: dict = {"version": 1, "window_days": 14, "measured_at": "2026-12-03T00:00:00"}
    caller = {}
    for role, got in rows.items():
        out[role] = [dict({"provider": "kit", "model": "m", "resolved_id": "",
                           "score": 1.0, "n": 10}, **r)
                     for r in (got if isinstance(got, list) else [got])]
    for role in _adm().ROLES:
        if role in out:
            continue
        caller[role] = [dict({"provider": m["provider"], "model": m["model"],
                              "resolved_id": "", "score": 50.0, "n": 20})
                        for m in (_M["ds"], _M["glm"])]
    out.update(caller)
    return out


@pytest.fixture()
def table_at(tmp_path, monkeypatch):
    """Point ``agent.swarm.admission_table`` at a fixture file in tmp, and
    give the run a root of its own: no host value reaches these tests."""
    root = tmp_path / "waves"
    root.mkdir()
    path = tmp_path / "admission.json"
    cfg = dict(wave._DEFAULTS, waves_root=str(root), admission_table=str(path),
               min_available_gb=0, max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))

    def put(table: dict | None) -> None:
        if table is None:
            path.unlink(missing_ok=True)
        else:
            path.write_text(json.dumps(table))

    return {"path": path, "root": root, "put": put, "cfg": cfg}


# -- (a) a not-admitted model is refused, naming the measured best ----------------

def test_compose_refuses_a_not_admitted_arm_and_names_the_best(table_at):
    """On the base this composes a task on ``mystery-model`` and returns it."""
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "blablador", "model": "alias-glm-5.3-flash",
                                 "score": 80.0, "n": 40}]))
    spec = dict(arms=[{"provider": "kit", "model": "mystery-model"}],
                integrator=_M["ds"], lander=_M["ds"], reviewer=_M["glm"], fixer=_M["ds"])
    with pytest.raises(wave.WaveError) as err:
        compose.compose("w1", list(_PK), base="origin/main", **spec)
    text = str(err.value)
    assert "mystery-model" in text, text
    assert "kit.deepseek-v4-flash" in text, ("the refusal must name the measured "
                                             f"best, got: {text}")


def test_an_admitted_arm_composes_unchanged(table_at):
    """Control: the rule refuses the unmeasured one, not measurement itself."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    tasks = compose.compose("w1", list(_PK), base="origin/main",
                            arms=[_M["ds"]], integrator=_M["ds"], lander=_M["ds"],
                            reviewer=_M["glm"], fixer=_M["ds"])
    arm = next(t for t in tasks if t["id"] == "p1-a1")
    assert arm["model"] == "kit.deepseek-v4-flash"
    assert "model_override" not in arm


# -- (b) an override carries it through, and is recorded ------------------------

def test_an_override_composes_records_the_event_and_rides_on_the_task(table_at):
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    until = time.strftime("%Y-%m-%d", time.localtime(time.time() + 86400 * 30))
    override = {"why": "the new model is the only one with the long context we need",
                "evidence": "scratch/arms/run1/compare.md",
                "until": until}
    tasks = compose.compose("w2", list(_PK), base="origin/main",
                            arms=[{"provider": "kit", "model": "mystery-model",
                                   "model_override": override}],
                            integrator=_M["ds"], lander=_M["ds"],
                            reviewer=_M["glm"], fixer=_M["ds"])
    arm = next(t for t in tasks if t["id"] == "p1-a1")
    assert arm["model"] == "mystery-model"
    assert arm["model_override"]["until"] == until
    assert arm["model_override"]["why"] == override["why"]

    events = [json.loads(line) for line in
              (table_at["root"] / "w2" / "events.jsonl").read_text().splitlines()]
    got = [e for e in events if e.get("kind") == "model_override"]
    assert len(got) == 1, events
    assert got[0]["model"] == "mystery-model" and got[0]["role"] == "arm"
    assert got[0]["until"] == until


def test_an_override_without_its_parts_is_not_an_override(table_at):
    """``{why, evidence, until}`` is the whole form: a bare ``{"why": ...}``
    is a wish, and it is refused with the missing keys named."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    with pytest.raises(wave.WaveError) as err:
        compose.compose("w3", list(_PK), base="origin/main",
                        arms=[{"provider": "kit", "model": "mystery-model",
                               "model_override": {"why": "because"}}],
                        integrator=_M["ds"], lander=_M["ds"],
                        reviewer=_M["glm"], fixer=_M["ds"])
    assert "evidence" in str(err.value) and "until" in str(err.value), str(err.value)


# -- (c) an expired override is refused at validation ----------------------------

def _task(tid: str, model: str, **kw) -> dict:
    return dict({"id": tid, "brief": "work", "base": "main",
                 "provider": "kit", "model": model}, **kw)


def test_validate_tasks_refuses_an_override_past_its_until(table_at):
    """On the base the same list validates cleanly: nothing looks at a model."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    past = time.strftime("%Y-%m-%d", time.localtime(time.time() - 86400 * 2))
    task = _task("p1-a1", "mystery-model",
                 model_override={"why": "w", "evidence": "e", "until": past})
    with pytest.raises(wave.WaveError) as err:
        wave.validate_tasks([task])
    assert "run out" in str(err.value), str(err.value)


def test_validate_tasks_allows_an_override_still_in_force(table_at):
    """Control for (c): a live override validates, so the refusal above is
    the date and not "any override is refused"."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    future = time.strftime("%Y-%m-%d", time.localtime(time.time() + 86400 * 7))
    task = _task("p1-a1", "mystery-model",
                 model_override={"why": "w", "evidence": "e", "until": future})
    assert wave.validate_tasks([task]) == [task]


def test_validate_tasks_refuses_a_named_model_with_no_override_at_all(table_at):
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    with pytest.raises(wave.WaveError) as err:
        wave.validate_tasks([_task("p1-a1", "mystery-model")])
    assert "not admitted" in str(err.value), str(err.value)
    assert "kit.deepseek-v4-flash" in str(err.value), str(err.value)


# -- (d) alias drift holds the launch -------------------------------------------

@pytest.fixture()
def repo(tmp_path):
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
    return repo


@pytest.fixture()
def startable(table_at, repo, monkeypatch):
    """``wave.start`` with the host gates and the member launch faked: the
    question here is which tasks it decides to start, not whether a session
    can run."""
    from delfin.agent.swarm import member_files  # noqa: F401  (imported for real)
    launched: list[dict] = []

    def fake_launch(run, task, repo_path, session=""):
        launched.append({"id": task["id"], "model": task.get("model")})
        return {"pid": 0, "branch": f"wave/{run}/{task['id']}",
                "worktree": str(table_at["root"] / run / task["id"]),
                "log": str(table_at["root"] / run / f"{task['id']}.log"),
                "key": "", "started": time.time(), "task": task}

    monkeypatch.setattr(wave, "_launch", fake_launch)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    monkeypatch.setattr(wave, "_room", lambda cfg: (True, ""))
    monkeypatch.setattr(wave, "live_members", lambda *a, **k: [])
    monkeypatch.setattr(wave, "alive", lambda pid: False)
    monkeypatch.setattr(wave, "_queue_providers", lambda: set())
    monkeypatch.setattr(wave, "refresh_harness", lambda cfg=None: {})
    return {"launched": launched, "repo": repo}


def test_an_alias_that_changed_model_holds_the_launch(table_at, startable, monkeypatch):
    """The table measured ``alias-large`` as ``qwen3.8``; the provider now
    answers with a different model for the same alias. On the base the
    member starts on the alias and nobody finds out."""
    table_at["put"](_table(arm={"provider": "blablador", "model": "alias-large",
                                "resolved_id": "qwen3.8", "score": 50.0, "n": 20}))
    monkeypatch.setattr(_adm(), "_probe_model",
                        lambda provider, model, **kw: "some-other-model")
    _reset_prober(monkeypatch)          # a fresh pass: one probe
    monkeypatch.setattr(wave, "_attention", lambda *a, **k: None)

    res = wave.start("r1", [_task("p1-a1", "alias-large", provider="blablador")],
                     startable["repo"], wait=False)
    assert res["started"] == [], res
    assert "p1-a1" in res["waiting"], res
    assert res["held"]["p1-a1"]["kind"] == "alias-drift", res["held"]
    assert "qwen3.8" in res["held"]["p1-a1"]["reason"], res["held"]
    assert startable["launched"] == [], "a member was launched on a drifted alias"
    assert wave.load_state("r1")["agents"] == {}


def test_a_matching_alias_starts_normally(table_at, startable, monkeypatch):
    """Control for (d): the resolver answering what the table recorded starts
    the member, so the hold above is the mismatch and not the probe itself."""
    table_at["put"](_table(arm={"provider": "blablador", "model": "alias-large",
                                "resolved_id": "qwen3.8", "score": 50.0, "n": 20}))
    monkeypatch.setattr(_adm(), "_probe_model",
                        lambda provider, model, **kw: "qwen3.8")
    _reset_prober(monkeypatch)
    res = wave.start("r2", [_task("p1-a1", "alias-large", provider="blablador")],
                     startable["repo"], wait=False)
    assert res["started"] == ["p1-a1"], res
    assert res.get("held") in (None, {}), res


def test_a_not_admitted_model_is_held_at_start_not_only_at_compose(table_at,
                                                                 startable,
                                                                 monkeypatch):
    """A task list written before the table existed still cannot slip in:
    ``start`` holds it with the table row as the reason."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    _reset_prober(monkeypatch)
    res = wave.start("r3", [_task("p1-a1", "mystery-model")], startable["repo"],
                     wait=False)
    assert res["started"] == [], res
    assert res["held"]["p1-a1"]["kind"] == "not-admitted", res["held"]
    assert "kit.deepseek-v4-flash" in res["held"]["p1-a1"]["reason"]
    assert wave.load_state("r3")["agents"] == {}


def test_a_resume_goes_through_the_same_gate(table_at, startable, monkeypatch):
    """A resume is the other door into a launch: a member started before the
    table changed must not come back through it."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    _reset_prober(monkeypatch)
    wave.start("r4", [_task("p1-a1", "mystery-model")], startable["repo"], wait=False)
    # The task list is what it always was; write the member into the state by
    # hand, as a run started on the base would have left it.
    st = wave.load_state("r4")
    st["agents"]["p1-a1"] = {"pid": 0, "branch": "wave/r4/p1-a1",
                             "worktree": str(table_at["root"] / "r4" / "p1-a1"),
                             "log": str(table_at["root"] / "r4" / "p1-a1.log"),
                             "key": "", "started": time.time(),
                             "task": _task("p1-a1", "mystery-model")}
    wave._save_state("r4", st)
    got = wave.resume("r4", "p1-a1", wait_for_room=False)
    assert got["resumed"] is False, got
    assert got["held"]["kind"] == "not-admitted", got


# -- (e) the score is kept lines, not commits -----------------------------------

def _commit(path: Path, name: str, lines: list[str], msg: str) -> None:
    (path / name).write_text("\n".join(lines) + "\n")
    subprocess.run(["git", "add", name], cwd=path, check=True)
    subprocess.run(["git", "commit", "-qm", msg], cwd=path, check=True)


def test_kept_lines_outrank_commit_count(tmp_path, table_at, monkeypatch):
    """Arm X commits three times and the integrator drops all of it; arm Y
    commits once with 200 lines the integrator keeps. Y must rank above X.

    The anti-commit-count case: on the base there is no measure at all, so
    this test cannot even import ``admission`` there -- which is what makes
    it red, and what this module is for.
    """
    repo = tmp_path / "r"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    main_sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, check=True,
                              text=True, capture_output=True).stdout.strip()

    # Arm X: three commits, each with work the integrator does not keep.
    subprocess.run(["git", "checkout", "-q", "-b", "wave/s1/p1-a1"], cwd=repo, check=True)
    for i in range(3):
        _commit(repo, f"dropped{i}.py", [f"print('the integrator dropped line {i}-{j}')"
                                         for j in range(5)], f"x{i}")
    x_tip = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, check=True,
                           text=True, capture_output=True).stdout.strip()

    # Arm Y: one commit with 200 long lines.
    subprocess.run(["git", "checkout", "-q", "-b", "wave/s1/p1-a2", main_sha], cwd=repo,
                   check=True)
    kept = [f"def kept_function_{i}(value):  # a real line of work" for i in range(200)]
    _commit(repo, "kept.py", kept, "y")
    y_tip = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, check=True,
                           text=True, capture_output=True).stdout.strip()

    # The integrator keeps Y's lines and none of X's.
    subprocess.run(["git", "checkout", "-q", "-b", "wave/s1/p1-int", main_sha], cwd=repo,
                   check=True)
    _commit(repo, "kept.py", kept, "integrate")

    run = table_at["root"] / "s1"
    run.mkdir()
    (run / "tasks.json").write_text(json.dumps([
        {"id": "p1-a1", "brief": "b", "provider": "kit", "model": "model-x"},
        {"id": "p1-a2", "brief": "b", "provider": "kit", "model": "model-y"},
        {"id": "p1-int", "brief": "b", "provider": "kit", "model": "model-int"},
    ]))
    began = time.time() - 3600
    agents = {}
    for tid, model, tip in (("p1-a1", "model-x", x_tip), ("p1-a2", "model-y", y_tip),
                            ("p1-int", "model-int", None)):
        log = run / f"{tid}.log"
        log.write_text('{"type": "result", "stop_reason": "done", "session_id": "s", '
                       '"tool_calls": [{"name": "bash"}]}\n')
        os.utime(log, (began, time.time()))
        agents[tid] = {"pid": 0, "branch": f"wave/s1/{tid}",
                       "worktree": str(run / tid), "log": str(log), "key": "",
                       "started": began, "task": {"id": tid, "provider": "kit",
                                                  "model": model, "brief": "b"}}
    (run / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    table_at["put"](None)

    table = _adm().measure(table_at["root"], days=14)
    by = {r["model"]: r for r in table["arm"]}
    assert by["model-y"]["kept"] == 200, by
    assert by["model-x"]["kept"] == 0, by
    assert by["model-y"]["score"] > by["model-x"]["score"], by
    # The prediction in scratch/PREDICTION.md: more than 100:1 with the same
    # seat time. A commit count would put X (3 commits) above Y (1).
    assert by["model-x"]["score"] == 0.0
    assert by["model-y"]["score"] >= 100.0, by


def test_an_arm_that_ended_empty_counts_zero_not_missing(tmp_path, table_at):
    """Two seats of the same model: one produced kept work, one ran out of
    time with nothing. The empty one is a measurement (a 0), so ``n`` is 2
    and the empty share is 1/2 -- not a row that silently vanishes."""
    repo = tmp_path / "r2"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    run = table_at["root"] / "s2"
    run.mkdir()
    began = time.time() - 1800
    agents = {}
    tasks = []
    for tid, stop in (("p1-a1", "done"), ("p2-a1", "timeout")):
        log = run / f"{tid}.log"
        # The shape wave._last_result reads: a stream-json result line.
        log.write_text(json.dumps({"type": "result", "stop_reason": stop,
                                   "session_id": "s",
                                   "tool_calls": ([{"name": "bash"}]
                                                  if stop == "done" else [])}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/s2/{tid}", "worktree": str(run / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": "m-empty",
                                "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": "m-empty"})
    (run / "tasks.json").write_text(json.dumps(tasks))
    (run / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    table_at["put"](None)

    table = _adm().measure(table_at["root"], days=14)
    row = next(r for r in table["arm"] if r["model"] == "m-empty")
    assert row["n"] == 2, row
    assert row["empty_timeout_share"] == 0.5, row


# -- (f) no table: exactly the base's behaviour --------------------------------

def test_no_table_composes_as_the_base_did(table_at):
    """The control the rest depends on: nothing measured, nothing changed."""
    table_at["put"](None)
    spec = dict(arms=[_M["glm"], _M["ds"]], integrator=_M["ds"], lander=_M["ds"],
                reviewer=_M["glm"], fixer=_M["ds"])
    tasks = compose.compose("w9", list(_PK), base="origin/main", **spec)
    by = {t["id"]: t for t in tasks}
    assert by["p1-a1"]["model"] == _M["glm"]["model"]
    assert by["p1-a2"]["model"] == _M["ds"]["model"]
    assert by["p1-int"]["model"] == _M["ds"]["model"]
    assert by["zz-land"]["model"] == _M["ds"]["model"]
    assert by["zz-fix"]["model"] == _M["ds"]["model"]
    assert all("model_override" not in t for t in tasks)
    assert all("admission" not in t for t in tasks)


def test_no_table_starts_as_the_base_did(table_at, startable, monkeypatch):
    table_at["put"](None)
    _reset_prober(monkeypatch)
    res = wave.start("r9", [_task("p1-a1", "anything-at-all")], startable["repo"],
                     wait=False)
    assert res["started"] == ["p1-a1"], res
    assert res.get("held") in (None, {}), res


def test_the_cli_says_there_is_no_table(tmp_path, table_at, capsys):
    """The verb a person runs first says what is missing and how to fix it,
    through ``cli.main`` -- not a traceback."""
    table_at["put"](None)
    rc = cli.main(["swarm", "wave", "table"])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "no admission table" in out, out
    assert "--measure" in out, out


# -- (g) 'auto' is filled from the table, and status shows it -------------------

def test_auto_arms_take_the_tables_best(table_at):
    """On the base the arm's model is the literal string "auto", which no
    provider serves."""
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "blablador", "model": "alias-glm-5.3-flash",
                                 "score": 40.0, "n": 40}]))
    tasks = compose.compose("w7", list(_PK), base="origin/main",
                            arms=[{"model": "auto"}], integrator=_M["ds"],
                            lander=_M["ds"], reviewer=_M["glm"], fixer=_M["ds"])
    arm = next(t for t in tasks if t["id"] == "p1-a1")
    assert arm["model"] == "kit.deepseek-v4-flash", arm
    assert arm["provider"] == "kit", arm


def test_an_empty_spec_is_filled_like_auto(table_at):
    table_at["put"](_table(integrator={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                       "score": 300.0, "n": 30}))
    tasks = compose.compose("w8", list(_PK), base="origin/main",
                            arms=[_M["ds"]], integrator={}, lander=_M["ds"],
                            reviewer=_M["glm"], fixer=_M["ds"])
    assert next(t for t in tasks if t["id"] == "p1-int")["model"] == "kit.deepseek-v4-flash"


def test_auto_without_a_table_is_refused_rather_than_launched_as_a_literal(table_at):
    table_at["put"](None)
    with pytest.raises(wave.WaveError) as err:
        compose.compose("w6", list(_PK), base="origin/main", arms=[{"model": "auto"}],
                        integrator=_M["ds"], lander=_M["ds"], reviewer=_M["glm"],
                        fixer=_M["ds"])
    assert "auto" in str(err.value) and "--measure" in str(err.value), str(err.value)


def test_status_lists_the_model_each_member_runs(table_at, startable, monkeypatch):
    """``wave status`` through the CLI names the table's model per member --
    what a person checks after composing with 'auto'."""
    table_at["put"](_table(arm={"provider": "kit", "model": "kit.deepseek-v4-flash",
                                "score": 84.0, "n": 40}))
    _reset_prober(monkeypatch)
    tasks = compose.compose("w5", list(_PK), base="origin/main",
                            arms=[{"model": "auto"}], integrator=_M["ds"],
                            lander=_M["ds"], reviewer=_M["glm"], fixer=_M["ds"],
                            stages=("arms",))
    wave.start("w5", tasks, startable["repo"], wait=False)
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = cli.main(["swarm", "wave", "status", "w5"])
    assert rc == 0, buf.getvalue()
    st = json.loads(buf.getvalue())
    row = next(m for m in st["members"] if m["id"] == "p1-a1")
    assert row["model"] == "kit.deepseek-v4-flash", row


# -- the rule itself, on every id shape compose produces ----------------------

def test_role_of_covers_every_id_shape_compose_produces():
    """One function the whole package reuses: a misread id is a role that is
    measured against the wrong rows."""
    cases = {"p1-a1": "arm", "my-pkg-a12": "arm", "p1-int": "integrator",
             "zz-land": "lander", "zz-rev-behaviour": "reviewer",
             "zz-rev-tests": "reviewer", "zz-fix": "fixer"}
    for tid, want in cases.items():
        assert _adm().role_of(tid) == want, (tid, _adm().role_of(tid))
    # And what compose actually produces, for a package named like a role.
    ids = {t["id"] for t in compose.compose(
        "w4", [{"id": "weird-name-a2", "title": "t", "body": "b"}],
        base="origin/main", arms=[_M["ds"]], integrator=_M["ds"], lander=_M["ds"],
        reviewer=_M["glm"], fixer=_M["ds"])}
    for tid in ids:
        assert _adm().role_of(tid) in _adm().ROLES, tid
    assert "weird-name-a2-a1" in ids


# -- admission rule: unproven is not bad --------------------------------------

def test_a_row_under_n_min_is_unproven_not_refused_as_bad(table_at):
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "kit", "model": "new-model",
                                 "score": 90.0, "n": 2}]))
    table = _adm().load()
    ok, why = _adm().admitted("arm", "kit", "new-model", table=table,
                                 table_loaded=True)
    assert ok is False
    assert why.startswith("new-model: unproven"), why
    assert "bad" not in why, why


def test_exploration_gives_one_arm_in_ten_to_an_unproven_row(table_at):
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "kit", "model": "new-model",
                                 "score": 90.0, "n": 2}]))
    table = _adm().load()
    got = [_adm().explorer(table, "arm", seat) for seat in range(1, 21)]
    picked = [r["model"] if r else None for r in got]
    assert picked.count("new-model") == 2, picked       # seats 10 and 20
    assert picked[0] == "kit.deepseek-v4-flash" is not None or picked[0] is None
    # Never a lander or a fixer: one seat a wave, and a wrong one is the bundle.
    assert _adm().explorer(table, "lander", 10) is None
    assert _adm().explorer(table, "fixer", 10) is None


def test_a_row_far_below_the_best_is_demoted(table_at):
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "kit", "model": "slow-model",
                                 "score": 20.0, "n": 40}]))
    table = _adm().load()
    ok, why = _adm().admitted("arm", "kit", "slow-model", table=table,
                                 table_loaded=True)
    assert ok is False
    assert why.startswith("slow-model: demoted"), why


def test_more_than_30_percent_empty_by_timeout_demotes(table_at):
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "kit", "model": "idle-model",
                                 "score": 80.0, "n": 10,
                                 "empty_timeout_share": 0.4}]))
    table = _adm().load()
    ok, why = _adm().admitted("arm", "kit", "idle-model", table=table,
                                 table_loaded=True)
    assert ok is False and "demoted" in why, why


def test_a_broken_table_is_an_error_and_not_read_as_no_table(table_at):
    """Silence here would admit every model while a person believed the
    opposite -- the one failure mode this must never have."""
    table_at["path"].write_text("{not json")
    with pytest.raises(_adm().AdmissionError):
        _adm().load()


# -- the table renders with more rows than the display cap ---------------------

def test_the_printed_table_counts_the_rows_it_did_not_show(table_at, capsys):
    """A truncation that does not say so reads as a complete table."""
    rows = [{"provider": "kit", "model": f"model-{i:02d}", "score": 100.0 - i,
             "n": 20} for i in range(30)]
    table_at["put"](_table(arm=rows))
    rc = cli.main(["swarm", "wave", "table"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "model-00" in out
    assert "and 10 more row(s) not shown" in out, out


def test_a_limit_of_zero_still_says_how_many_there_are(table_at, capsys):
    rows = [{"provider": "kit", "model": f"model-{i:02d}", "score": 100.0 - i,
             "n": 20} for i in range(5)]
    table_at["put"](_table(arm=rows))
    rc = cli.main(["swarm", "wave", "table", "--limit", "0"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "and 5 more row(s) not shown" in out, out


# -- the provider cap path -----------------------------------------------------

def test_a_capped_provider_falls_to_the_next_admitted_row_not_to_any(table_at):
    table_at["put"](_table(arm=[{"provider": "kit", "model": "kit.deepseek-v4-flash",
                                 "score": 84.0, "n": 40},
                                {"provider": "blablador", "model": "alias-glm-5.3-flash",
                                 "score": 80.0, "n": 40}]))
    cfg = dict(table_at["cfg"], provider_caps={"kit": 0})
    import types
    got = _adm().fill("arm", {"model": "auto"}, table=_adm().load(),
                         table_loaded=True, caps=cfg["provider_caps"])
    assert got["provider"] == "blablador", got
    assert got["model"] == "alias-glm-5.3-flash", got
