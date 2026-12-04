"""A swarm role's model is admitted by what ran, and no member can score itself.

REWORK of the first admission landing. That rule produced the right ORDER on
the real run dirs (229 per seat-hour for one arm model, 57, 49 and 44 for the
others) and decided it in six ways that the review measured on copies of those
106 directories, each reproduced here as a case with the real table's shape:

  (a) the yardstick was the maximum of ALL rows, unproven ones included, so one
      arm row measured ONCE at 326 refused an arm row at 229 measured 203
      times -- and every other model with it. `fill` then refused `auto`, so
      `compose` refused the wave and the gate held every arm on start/resume.
  (b) a reviewer's confirmation was read from its own REVIEW.md prose: a row
      containing the word "done" confirmed itself.
  (c) a seat was credited to the model in `tasks.json`, a file an operator
      edits, not to the model in the launch record.
  (d) an alias probe budget of one per PROCESS meant a long-lived guard loop
      probed once and reported "no drift" for everything after.
  (e) the per-file line cap covered arms and integrators only; a lander was
      credited `sum(len(v))` of a merge that contains every integrator's work.
  (f) a corrupt table held every launch with an error message, before the
      documented `model_override` was consulted.
  (g) a member a person stopped, and one that ended with no result line, were
      counted "empty by timeout" -- the opposite of what the code's own
      docstring said the rule was.

Every case drives the product: `cli.main(["swarm", "wave", "table", ...])`,
`compose.compose`, `wave.start` / `wave.resume` / `wave.status`,
`admission.measure`. The numbers are the review's; the run directories and the
git repositories are made here, so nothing reads this machine's swarm.

The anti-farming constants (the per-file cap, the minimum line length, the
skipped directories) have a case each, and each was checked by mutating the
rule and watching this file fail -- a rule no test can break is a rule the next
refactor removes silently.

RED on origin/land/w126 for the reason each case names. On origin/main the
module does not exist at all, so the file fails there on import -- which the
land gate reads as red for the package.
"""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import admission, compose, wave

#: The real table's shape, from the review's measurement of 106 run dirs:
#: one row measured once, at the top of the role; four models that ran enough
#: seats to be judged. Only the numbers are the real ones -- the run
#: directories below are made here.
_HZDR = {"provider": "kit", "model": "deepseek-v4.1-flash-at-hzdr",
         "score": 229.0, "n": 203}
_GLM53 = {"provider": "blablador", "model": "glm-5.3-flash", "score": 57.0, "n": 90}
_MUSE = {"provider": "blablador", "model": "muse-spark", "score": 49.0, "n": 60}
_QWEN = {"provider": "blablador", "model": "qwen3.8-flash-next", "score": 44.0, "n": 70}
#: The outlier: one seat, the highest score in the table.
_OUTLIER = {"provider": "kit", "model": "kit.glm-5.3-flash", "score": 326.0, "n": 1}

_PK = [{"id": "p1", "title": "one", "body": "do one"}]

#: One spec per role a wave names: ``_table`` measures a row of the same name
#: for each, so no case measures a refusal it did not ask about. Every role's
#: provider is kit, like _HZDR's.
_ROLE_SPEC = {role: {"provider": "kit", "model": name} for role, name in (
    ("arm", "arm-model"), ("integrator", "integrator-model"),
    ("lander", "land-model"), ("reviewer", "review-model"),
    ("fixer", "fixer-model"))}
_M = _ROLE_SPEC["integrator"]


def _table(**rows) -> dict:
    """A table with the real shape, and a measured row for every role a wave
    names, so no case measures a refusal it did not ask about."""
    out: dict = {"version": 1, "window_days": 14, "measured_at": "2026-12-04T00:00:00"}
    for role, got in rows.items():
        out[role] = [dict(r) for r in (got if isinstance(got, list) else [got])]
    for role in admission.ROLES:
        if role in out:
            continue
        out[role] = [dict(_HZDR, model=_ROLE_SPEC[role]["model"]),
                     dict(_GLM53, model=f"{role}-other")]
    return out


@pytest.fixture()
def table_at(tmp_path, monkeypatch):
    """The table and the swarm root are this test's, not the host's."""
    root = tmp_path / "waves"
    root.mkdir()
    path = tmp_path / "admission.json"
    cfg = dict(wave._DEFAULTS, waves_root=str(root), admission_table=str(path),
               min_available_gb=0, max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice", admission_n_min=8)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))

    def put(table: dict | None) -> None:
        if table is None:
            path.unlink(missing_ok=True)
        else:
            path.write_text(json.dumps(table))

    return {"path": path, "root": root, "put": put, "cfg": cfg}


@pytest.fixture()
def repo(tmp_path):
    """A repository with a ``main`` every branch can start from."""
    r = tmp_path / "repo"
    r.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=r, check=True)
    (r / "README").write_text("r\n")
    (r / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=r, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=r, check=True)
    return r


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", *args], cwd=repo, check=True, text=True,
                          capture_output=True).stdout


def _branch(repo: Path, name: str, base: str = "main") -> None:
    _git(repo, "checkout", "-q", "-B", name, base)


def _commit(repo: Path, path: str, lines: list[str], msg: str) -> None:
    p = repo / path
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\n".join(lines) + "\n")
    # -f: the fixture's .gitignore excludes scratch/, and a member's report is
    # a real file on its branch whether or not the repository tracks the folder.
    _git(repo, "add", "-f", path)
    _git(repo, "commit", "-qm", msg)


def _merge(repo: Path, branch: str, msg: str) -> None:
    _git(repo, "merge", "-q", "--no-ff", "-m", msg, branch)


# -- (a) the yardstick is a PROVEN row -----------------------------------------

def test_an_unproven_outlier_does_not_demote_the_role_it_belongs_to(table_at):
    """The CRITICAL finding, on the table's real shape.

    One arm row measured ONCE at 326 per seat-hour is the maximum of the role.
    The row at 229 over 203 seats is the one a wave should run. On the base the
    comparison takes the 326 and refuses 229 for being under 85 % of it, and
    ``fill`` then refuses ``auto`` for the whole role -- so a wave composed
    against this table cannot start a single arm.
    """
    table_at["put"](_table(arm=[_OUTLIER, _HZDR, _GLM53, _MUSE, _QWEN]))
    ok, why = admission.admitted("arm", "kit", _HZDR["model"],
                                 table=admission.load(), table_loaded=True)
    assert ok is True, why
    assert "229" in why, why
    # 326 must not be quoted to the person as the bar this row missed.
    assert "326" not in why, why


def test_auto_is_filled_with_the_proven_best_arm_not_the_outlier(table_at):
    """``{"model": "auto"}`` through ``compose``: the wave's own entry point."""
    table_at["put"](_table(arm=[_OUTLIER, _HZDR, _GLM53, _MUSE, _QWEN]))
    tasks = compose.compose("w1", list(_PK), base="origin/main",
                            arms=[{"model": "auto"}],
                            integrator=dict(_ROLE_SPEC["integrator"]),
                            lander=dict(_ROLE_SPEC["lander"]),
                            reviewer=dict(_ROLE_SPEC["reviewer"]),
                            fixer=dict(_ROLE_SPEC["fixer"]))
    by = {t["id"]: t for t in tasks}
    assert by["p1-a1"]["model"] == _HZDR["model"], by["p1-a1"]
    assert by["p1-a1"]["provider"] == _HZDR["provider"], by["p1-a1"]


def test_a_role_with_no_proven_row_admits_instead_of_stalling(table_at):
    """A wave's first seats are young. Refusing every model because nobody is
    proven yet stalls the stage that would have measured them -- the "no
    table" rule, applied to the one role.

    Green on the base only if the base admitted a young row, which it did not:
    ``n < n_min`` was ``unproven`` and ``unproven`` was not admitted, so
    ``compose(arms=[...])`` on a role with nothing but young rows raised.
    """
    young_a = {"provider": "kit", "model": "young-a", "score": 3.0, "n": 2}
    young_b = {"provider": "kit", "model": "young-b", "score": 1.0, "n": 1}
    table_at["put"](_table(arm=[young_a, young_b]))
    ok, why = admission.admitted("arm", "kit", "young-a",
                                 table=admission.load(), table_loaded=True)
    assert ok is True, why
    assert "no row of this role is proven" in why, why


def test_a_row_below_a_proven_best_is_still_demoted(table_at):
    """The control for (a): the rule still has teeth. With a proven best of
    229, a row at 44 over 70 seats is far under half of it."""
    table_at["put"](_table(arm=[_HZDR, _GLM53, _MUSE, _QWEN]))
    ok, why = admission.admitted("arm", "blablador", _QWEN["model"],
                                 table=admission.load(), table_loaded=True)
    assert ok is False, why
    assert "demoted" in why, why


def test_a_row_that_mostly_ended_empty_is_demoted_whatever_its_n(table_at):
    """The other half of the proof test is never waived for a young row: a
    model that answers nothing must not be admitted for being too new."""
    idle = {"provider": "kit", "model": "idle", "score": 400.0, "n": 2,
            "empty_timeout_share": 0.5}
    table_at["put"](_table(arm=[idle, _HZDR]))
    ok, why = admission.admitted("arm", "kit", "idle",
                                 table=admission.load(), table_loaded=True)
    assert ok is False, why
    assert "empty" in why, why


# -- (b) a reviewer cannot confirm itself --------------------------------------

def _reviewer_run(table_at, repo: Path, run: str, findings: dict[str, list[str]],
                  fixer: list[str] | None) -> Path:
    """A run dir with reviewer worktrees, their REVIEW.md, and a fixer branch
    that changed ``fixer``'s files. ``findings`` is reviewer id -> rows."""
    d = table_at["root"] / run
    d.mkdir(parents=True, exist_ok=True)
    (repo / "engine.py").write_text("x = 1\n")
    _commit(repo, "engine.py", ["x = 1  # a real line of code"], "base")
    if fixer:
        _branch(repo, f"wave/{run}/zz-fix")
        for path in fixer:
            _commit(repo, path, [f"# fixed: a real line in {path}"], f"fix {path}")
        _branch(repo, "main")
    began = time.time() - 3600
    agents, tasks = {}, []
    for tid, rows in findings.items():
        wt = d / tid
        wt.mkdir()
        (wt / "scratch").mkdir()
        body = ["REVIEW rev: 2 findings", "", "| severity | file:line | wrong | fix |",
                "|---|---|---|---|"]
        body += rows
        (wt / "scratch" / "REVIEW.md").write_text("\n".join(body) + "\n")
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/{run}/{tid}", "worktree": str(wt),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": "rev-model",
                                "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": "rev-model"})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    return d


def test_a_reviewer_that_writes_done_does_not_confirm_itself(table_at, repo):
    """The finding's own words are not evidence about the finding.

    On 165 real REVIEW.md files a reviewer scored 4 of 5 confirmed off a
    ``blocks`` finding whose prose contained the word "fixed". The fixer's
    branch here touches neither file the rows name, so nothing is confirmed.
    """
    _reviewer_run(table_at, repo, "r1",
                  {"zz-rev-a": ["| blocks | engine.py:12 | off by one | fixed |"],
                   "zz-rev-b": ["| note | other.py:3 | style | done |"]},
                  fixer=["unrelated.py"])
    table = admission.measure(table_at["root"], days=14)
    row = next(r for r in table["reviewer"] if r["model"] == "rev-model")
    assert row["kept"] == 0, row
    assert row["n"] == 2, row


def test_a_reviewer_whose_finding_the_fixer_changed_is_confirmed(table_at, repo):
    """The control: the same table, one row naming the file the fixer's own
    branch changed. Confirmation comes from the harness's observation."""
    _reviewer_run(table_at, repo, "r2",
                  {"zz-rev-a": ["| blocks | engine.py:12 | off by one | fixed |"],
                   "zz-rev-b": ["| note | other.py:3 | style | done |"]},
                  fixer=["engine.py"])
    table = admission.measure(table_at["root"], days=14)
    row = next(r for r in table["reviewer"] if r["model"] == "rev-model")
    assert row["kept"] == 1, row
    # Two findings from each of the two reviewers: the denominator is the
    # whole role's, and it is reported beside the ratio.
    assert row["raised"] == 4, row
    assert row["score"] == 0.25, row


# -- (c) the seat belongs to the model that ran it ------------------------------

def test_a_seat_is_credited_to_the_launch_record_not_an_edited_tasks_json(table_at):
    """52 of 1,455 real members differ between the two files: an operator edits
    ``tasks.json`` and the seat moves to a model that never ran it.

    Here 8 arm seats ran on ``ran-on-this`` while tasks.json names
    ``typed-into-tasks-json``; the split must follow the launch record.
    """
    d = table_at["root"] / "s3"
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    for i in range(1, 9):
        tid = f"p{i}-a1"
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/s3/{tid}", "worktree": str(d / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": "ran-on-this",
                                "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit",
                      "model": "typed-into-tasks-json"})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": ""}))
    table = admission.measure(table_at["root"], days=14)
    models = {r["model"]: r["n"] for r in table["arm"]}
    assert models.get("ran-on-this") == 8, models
    assert "typed-into-tasks-json" not in models, models


def test_a_member_that_never_launched_still_takes_its_name_from_the_task_list(table_at):
    """Control for (c): with no launch record the task list is all there is,
    and a run whose state was written by hand still measures."""
    d = table_at["root"] / "s4"
    d.mkdir()
    began = time.time() - 3600
    log = d / "p1-a1.log"
    log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
    (d / "tasks.json").write_text(json.dumps(
        [{"id": "p1-a1", "brief": "b", "provider": "kit", "model": "only-in-tasks"}]))
    (d / "state.json").write_text(json.dumps({"agents": {
        "p1-a1": {"pid": 0, "branch": "wave/s4/p1-a1", "worktree": str(d / "p1-a1"),
                  "log": str(log), "key": "", "started": began}}, "repo": ""}))
    table = admission.measure(table_at["root"], days=14)
    assert [r["model"] for r in table["arm"]] == ["only-in-tasks"], table["arm"]


# -- (d) an alias is probed again next pass ------------------------------------

def _prober(monkeypatch, wave_mod, answers):
    """A resolver for the alias probes, and a count of how often one ran.

    Returns ``(install, calls)``: ``install(admission.Prober)`` is called by the
    test to make every prober it builds use the answer table. ``measure()``
    builds its own prober, so patching the module global would measure nothing
    there -- the seam is ``Prober(resolver=...)``.
    """
    calls: list[str] = []

    def resolver(provider, model):
        calls.append(model)
        return answers.get(model, "")

    def install(cls, cache_path=None):
        real = cls.__init__

        def init(self, *a, **kw):
            kw["resolver"] = resolver
            if cache_path is not None:
                kw["path"] = cache_path
            real(self, *a, **kw)

        monkeypatch.setattr(cls, "__init__", init)
        monkeypatch.setattr(wave_mod, "_PROBER", None)

    return install, calls


def test_measure_resolves_the_alias_of_every_row_it_writes(table_at, monkeypatch):
    """One arm row resolved and twelve empty is a table that cannot report
    drift at all: ``resolved_id`` empty for a row means ``drift`` abstains.

    Through the CLI, which is the door a person uses to build the table.
    """
    answers = {_OUTLIER["model"]: "resolved-outlier", _HZDR["model"]: "resolved-hzdr",
               _GLM53["model"]: "resolved-glm", _MUSE["model"]: "resolved-muse",
               _QWEN["model"]: "resolved-qwen"}
    install, calls = _prober(monkeypatch, wave, answers)
    install(admission.Prober, table_at["root"] / ".alias_probe.json")
    d = table_at["root"] / "s5"
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    for i, row in enumerate([_OUTLIER, _HZDR, _GLM53, _MUSE, _QWEN], 1):
        tid = f"p{i}-a1"
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/s5/{tid}", "worktree": str(d / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": row["provider"],
                                "model": row["model"], "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": row["provider"],
                      "model": row["model"]})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": ""}))
    rc = cli.main(["swarm", "wave", "table", "--measure", "--root",
                   str(table_at["root"]), "--json"])
    assert rc == 0
    table = json.loads(table_at["path"].read_text())
    arm = {r["model"]: r for r in table["arm"]}
    assert len(calls) == 5, calls
    assert all(arm[m]["resolved_id"] for m in answers), arm


def test_a_second_start_pass_probes_the_alias_again(table_at, repo, monkeypatch):
    """The budget is per PASS, not per process.

    A guard loop runs for days. On the base the module-global prober spent its
    one probe in the first tick and every later tick reported no drift, so an
    alias that changed model in between was never caught.
    """
    table_at["put"](_table(arm=[dict(_HZDR, resolved_id="resolved-hzdr")]))
    answers = {_HZDR["model"]: "resolved-hzdr"}
    install, calls = _prober(monkeypatch, wave, answers)
    install(admission.Prober, table_at["root"] / ".alias_probe.json")
    # Every cached answer is stale, so a pass that HAS a probe spends it and a
    # pass that has none cannot see the change. That is the defect in one
    # number, with the cache taken out of the question.
    monkeypatch.setattr(admission, "PROBE_TTL_S", 0.0)

    def launch(run, task, repo_path, session=""):
        return {"pid": 0, "branch": f"wave/{run}/{task['id']}",
                "worktree": str(table_at["root"] / run / task["id"]),
                "log": str(table_at["root"] / run / f"{task['id']}.log"),
                "key": "", "started": time.time(), "task": task}

    monkeypatch.setattr(wave, "_launch", launch)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    task = {"id": "p1-a1", "brief": "b", "base": "main",
            "provider": _HZDR["provider"], "model": _HZDR["model"]}
    first = wave.start("r1", [dict(task)], str(repo), wait=False)
    assert first["started"] == ["p1-a1"], first
    assert calls == [_HZDR["model"]], calls
    # The alias moved between two passes. The second pass must probe again --
    # it has its own budget -- and hold the launch.
    answers[_HZDR["model"]] = "somebody-else"
    second = wave.start("r1b", [dict(task, id="p2-a1")], str(repo), wait=False)
    assert calls == [_HZDR["model"], _HZDR["model"]], (
        "the second pass spent no probe, so it could not see the moved alias",
        calls)
    assert second["held"]["p2-a1"]["kind"] == "alias-drift", second


# -- (e) every role is capped, and the lander owns only its own lines ----------

def test_the_lander_is_not_credited_with_the_integrators_lines(table_at, repo):
    """A lander's branch is a merge. Counting its diff scored every
    integrator's line a second time, for the lander."""
    run = "s6"
    _branch(repo, f"wave/{run}/p1-a1")
    _commit(repo, "work.py", [f"def kept_{i}():  # an integrator line {i}"
                              for i in range(200)], "arm")
    _branch(repo, f"wave/{run}/p1-int", f"wave/{run}/p1-a1")
    _branch(repo, f"wave/{run}/zz-land", "main")
    _merge(repo, f"wave/{run}/p1-int", "merge the integrator")
    _branch(repo, "main")
    d = table_at["root"] / run
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    for tid, role_model in (("p1-a1", "arm-model"), ("p1-int", "int-model"),
                            ("zz-land", "land-model")):
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/{run}/{tid}", "worktree": str(d / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": role_model,
                                "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": role_model})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    table = admission.measure(table_at["root"], days=14)
    lander = next(r for r in table["lander"] if r["model"] == "land-model")
    integrator = next(r for r in table["integrator"] if r["model"] == "int-model")
    assert integrator["kept"] == 200, integrator
    assert lander["kept"] == 0, lander


def test_a_members_own_report_and_evidence_are_not_credit(table_at, repo):
    """SKIP_DIRS, pinned: lines under a member's own scratch/, test-evidence/
    and experiments/ say nothing about kept work.

    Without this, an arm that writes a 300-line report scores the same as one
    that writes 300 lines of code -- and the report is about itself.
    """
    run = "s8"
    _branch(repo, f"wave/{run}/p1-a1")
    work = [f"def real_work_{i}():  # a line of actual code {i}" for i in range(40)]
    _commit(repo, "real.py", work, "the work")
    # The same arm also writes its own report and evidence, long lines each.
    for rel in ("scratch/REPORT.md", "test-evidence/run.md", "experiments/x.py"):
        _commit(repo, rel, [f"a long line of self reported text {i}" for i in range(40)],
                f"write {rel}")
    _branch(repo, f"wave/{run}/p1-int", f"wave/{run}/p1-a1")
    _branch(repo, "main")
    d = table_at["root"] / run
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    for tid, model in (("p1-a1", "arm-model"), ("p1-int", "int-model")):
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/{run}/{tid}", "worktree": str(d / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": model, "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": model})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    table = admission.measure(table_at["root"], days=14)
    arm = next(r for r in table["arm"] if r["model"] == "arm-model")
    assert arm["kept"] == 40, arm


def test_a_short_line_is_not_credit(table_at, repo):
    """MIN_LINE, pinned: a brace, a blank or a bare import is not work.

    Without it a reformatting arm outranked an arm that wrote a feature.
    """
    run = "s9"
    _branch(repo, f"wave/{run}/p1-a1")
    _commit(repo, "real.py", [f"def real_work_{i}():  # a line of actual code {i}"
                              for i in range(30)], "the work")
    _commit(repo, "noise.py", ["}", "{", "x", "import os", "pass", "    y = 1",
                               "]", ")", "(", "return"],
            "punctuation")
    _branch(repo, f"wave/{run}/p1-int", f"wave/{run}/p1-a1")
    _branch(repo, "main")
    d = table_at["root"] / run
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    for tid, model in (("p1-a1", "arm-model"), ("p1-int", "int-model")):
        log = d / f"{tid}.log"
        log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
        agents[tid] = {"pid": 0, "branch": f"wave/{run}/{tid}", "worktree": str(d / tid),
                       "log": str(log), "key": "", "started": began,
                       "task": {"id": tid, "provider": "kit", "model": model, "brief": "b"}}
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": model})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": str(repo)}))
    table = admission.measure(table_at["root"], days=14)
    arm = next(r for r in table["arm"] if r["model"] == "arm-model")
    assert arm["kept"] == 30, arm


def test_every_role_is_capped_per_file(table_at, repo):
    """One generated blob is one file's worth of credit, for every role.

    The cap covered arms and integrators only: a fixer adding 1,000 long lines
    in one file was credited all 1,000.
    """
    run = "s7"
    _branch(repo, f"wave/{run}/zz-fix")
    _commit(repo, "generated.py", [f"GENERATED_ROW_{i} = 'a long generated line'"
                                   for i in range(1000)], "fixer")
    _branch(repo, "main")
    d = table_at["root"] / run
    d.mkdir()
    began = time.time() - 3600
    log = d / "zz-fix.log"
    log.write_text(json.dumps({"type": "result", "stop_reason": "done"}) + "\n")
    (d / "tasks.json").write_text(json.dumps(
        [{"id": "zz-fix", "brief": "b", "provider": "kit", "model": "fix-model"}]))
    (d / "state.json").write_text(json.dumps({"agents": {
        "zz-fix": {"pid": 0, "branch": f"wave/{run}/zz-fix", "worktree": str(d / "zz-fix"),
                   "log": str(log), "key": "", "started": began,
                   "task": {"id": "zz-fix", "provider": "kit", "model": "fix-model",
                            "brief": "b"}}}, "repo": str(repo)}))
    table = admission.measure(table_at["root"], days=14)
    fixer = next(r for r in table["fixer"] if r["model"] == "fix-model")
    assert fixer["kept"] == admission.CAP_PER_FILE, fixer


# -- (g) a stop and an unknown ending are not timeouts -------------------------

def test_a_stopped_member_and_one_with_no_result_line_are_not_timeouts(table_at):
    """The docstring said a stop and a dead endpoint do not count against the
    model. The code matched an ABSENT stop_reason as a timeout and never read
    the state's ``stopped`` record, so both did count."""
    d = table_at["root"] / "s10"
    d.mkdir()
    began = time.time() - 3600
    agents, tasks = {}, []
    cases = {
        # stopped by a person, no result line in its log at all
        "p1-a1": {"stop": None, "stopped": {"at": began, "by": "a person"}},
        # ended with nothing and no result line: the ending is unknown
        "p2-a1": {"stop": None, "stopped": None},
        # the real timeout: a result line that says so
        "p3-a1": {"stop": "timeout", "stopped": None},
    }
    for tid, how in cases.items():
        log = d / f"{tid}.log"
        if how["stop"]:
            log.write_text(json.dumps({"type": "result", "stop_reason": how["stop"]}) + "\n")
        else:
            log.write_text("")
        rec = {"pid": 0, "branch": f"wave/s10/{tid}", "worktree": str(d / tid),
               "log": str(log), "key": "", "started": began,
               "task": {"id": tid, "provider": "kit", "model": "arm-model", "brief": "b"}}
        if how["stopped"]:
            rec["stopped"] = how["stopped"]
        agents[tid] = rec
        tasks.append({"id": tid, "brief": "b", "provider": "kit", "model": "arm-model"})
    (d / "tasks.json").write_text(json.dumps(tasks))
    (d / "state.json").write_text(json.dumps({"agents": agents, "repo": ""}))
    table = admission.measure(table_at["root"], days=14)
    row = next(r for r in table["arm"] if r["model"] == "arm-model")
    assert row["n"] == 3, row
    # One of the three ended by its time running out; the other two did not.
    assert row["empty_timeout_share"] == round(1 / 3, 4), row


# -- (f) a corrupt table names its exit, and an override still runs ------------

def test_a_corrupt_table_names_the_only_exit(table_at, repo, monkeypatch):
    """Held, with the one action a person can take: move the file away."""
    table_at["path"].write_text("{not json")
    from delfin.agent.swarm import member_files  # noqa: F401
    monkeypatch.setattr(wave, "_launch", lambda *a, **k: pytest.fail("launched"))
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    res = wave.start("r9", [{"id": "p1-a1", "brief": "b", "base": "main",
                             "provider": "kit", "model": "m"}], str(repo), wait=False)
    assert res["started"] == [], res
    why = res["held"]["p1-a1"]["reason"]
    assert "Move the table away" in why, why
    assert "measure" in why, why


def test_a_documented_override_runs_even_when_the_table_is_corrupt(table_at, repo,
                                                                  monkeypatch):
    """The override is the person's answer to the question the table asks, so
    it is read BEFORE the table is trusted.

    On the base the ``AdmissionError`` branch ran first and held the task
    whatever its override said, which made the documented route unreachable
    at exactly the moment it was needed.
    """
    table_at["path"].write_text("{not json")
    launched: list[str] = []

    def launch(run, task, repo_path, session=""):
        launched.append(task["id"])
        return {"pid": 0, "branch": f"wave/{run}/{task['id']}",
                "worktree": str(table_at["root"] / run / task["id"]),
                "log": str(table_at["root"] / run / f"{task['id']}.log"),
                "key": "", "started": time.time(), "task": task}

    monkeypatch.setattr(wave, "_launch", launch)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    until = time.strftime("%Y-%m-%d", time.gmtime(time.time() + 86400 * 7))
    res = wave.start("r10", [{"id": "p1-a1", "brief": "b", "base": "main",
                              "provider": "kit", "model": "mystery",
                              "model_override": {"why": "w", "evidence": "e",
                                                 "until": until}}],
                     str(repo), wait=False)
    assert res["started"] == ["p1-a1"], res
    assert launched == ["p1-a1"], launched


def test_status_keeps_the_admission_hold_visible(table_at, repo, monkeypatch):
    """A run that looks queued forever is the state this must not produce."""
    table_at["put"](_table(arm=[_HZDR]))
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    wave.start("r11", [{"id": "p1-a1", "brief": "b", "base": "main",
                        "provider": "kit", "model": "never-measured"}],
               str(repo), wait=False)
    got = wave.status("r11")
    assert "p1-a1" in got["admission_holds"], got["admission_holds"]
    assert "not-admitted" == got["admission_holds"]["p1-a1"]["kind"], got["admission_holds"]


# -- what status says about an alias -------------------------------------------

def test_status_says_an_unprobed_alias_is_unknown_not_fine(table_at, repo, monkeypatch,
                                                          capsys):
    """``drift`` collapsed three answers into a boolean. A person reading
    ``wave status`` needs the third: nobody asked the provider this pass."""
    table_at["put"](_table(arm=[dict(_HZDR, resolved_id="resolved-hzdr")]))
    install, _calls = _prober(monkeypatch, wave, {})   # every probe answers ""
    install(admission.Prober, table_at["root"] / ".alias_probe.json")
    from delfin.agent.swarm import member_files  # noqa: F401

    def launch(run, task, repo_path, session=""):
        return {"pid": 0, "branch": f"wave/{run}/{task['id']}",
                "worktree": str(table_at["root"] / run / task["id"]),
                "log": str(table_at["root"] / run / f"{task['id']}.log"),
                "key": "", "started": time.time(), "task": task}

    monkeypatch.setattr(wave, "_launch", launch)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    wave.start("r12", [{"id": "p1-a1", "brief": "b", "base": "main",
                        "provider": _HZDR["provider"], "model": _HZDR["model"]}],
               str(repo), wait=False)
    # Through the real parser and handler a person's `wave status` runs, not the
    # helper underneath it: the field has to reach the printed JSON.
    args = cli.build_parser().parse_args(["swarm", "wave", "status", "r12"])
    from delfin.agent import cli_swarm
    assert args.func is cli_swarm.run_args
    rc = args.func(args)
    assert rc == 0
    printed = json.loads(capsys.readouterr().out)
    row = next(r for r in printed["members"] if r["id"] == "p1-a1")
    assert row["alias"] == "unknown", row


# -- the printed table counts what it did not show -----------------------------

def test_the_table_report_shows_every_role_the_real_data_populates(table_at, capsys):
    """More rows than any display cap, and the printed table says what it left
    out. 30 arm rows against the default --limit of 20."""
    table_at["put"](_table(arm=[{"provider": "kit", "model": f"arm-{i:02d}",
                                 "score": 300.0 - i, "n": 20} for i in range(30)]))
    rc = cli.main(["swarm", "wave", "table"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "and 10 more row(s) not shown" in out, out
    assert "admit" in out, out


# -- the override's last day --------------------------------------------------

def test_a_date_only_until_lasts_to_the_end_of_its_utc_day(table_at):
    """``until: 2026-12-31`` means through the 31st. It expired at local
    midnight, which is a day early and machine-dependent."""
    today = time.strftime("%Y-%m-%d", time.gmtime())
    parsed = admission._until(today)
    assert parsed is not None
    now = time.time()
    assert parsed > now, (today, parsed, now)
    assert parsed - now < 86400 + 1, (today, parsed, now)


def test_an_override_on_its_last_day_validates(table_at):
    """The product path: ``validate_tasks`` is what ``start`` calls."""
    table_at["put"](_table(arm=[_HZDR]))
    today = time.strftime("%Y-%m-%d", time.gmtime())
    task = {"id": "p1-a1", "brief": "b", "base": "main", "provider": "kit",
            "model": "mystery",
            "model_override": {"why": "w", "evidence": "e", "until": today}}
    assert wave.validate_tasks([task]) == [task]


# -- what the port changed: the advice, the second door, one read, real names -

def test_the_refusal_advises_lowering_n_min_not_raising_it(table_at):
    """The old text sent a person the wrong way: raising ``n_min`` admits
    FEWER rows, and the defect it was printed for was that too few were
    admitted. RED on the base, whose message says "raise".

    Every row here mostly ended empty, so none is admitted and the role's
    ``auto`` cannot be filled: the refusal is the one a person reads.
    """
    idle = [dict(_HZDR, model="idle-a", empty_timeout_share=0.9),
            dict(_HZDR, model="idle-b", empty_timeout_share=0.8)]
    table_at["put"](_table(arm=idle))
    from delfin.agent.swarm import admission as adm
    with pytest.raises(wave.WaveError) as err:
        adm.fill("arm", {"model": "auto"}, table=adm.load(), table_loaded=True)
    text = str(err.value)
    assert "admission_n_min" in text, text
    assert "Lower" in text or "lower" in text, text
    # The advice, not its opposite: no sentence tells a person to raise it.
    assert "raise agent.swarm.admission_n_min" not in text, text


def test_the_task_list_door_names_the_same_exit_as_the_gate(table_at, repo,
                                                            monkeypatch):
    """``add_tasks`` validates through ``_admission_problems`` and raises what
    that returns: with a corrupt table this door used to raise the bare parse
    error (``admission: <exc>``), so a person adding a stage's tasks never saw
    the one action that clears it -- which the start gate's text names.

    RED on the base: the refusal holds no route.
    """
    run = "r20"
    first = {"id": "p1-a1", "brief": "b", "base": "main", "provider": "kit",
             "model": _HZDR["model"]}
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    d = wave.run_dir(run)
    d.mkdir(parents=True, exist_ok=True)
    (d / "tasks.json").write_text(json.dumps([first]))
    table_at["path"].write_text("{not json")
    with pytest.raises(wave.WaveError) as err:
        wave.add_tasks(run, [{"id": "p1-a2", "brief": "b", "base": "main",
                              "provider": "kit", "model": "m"}])
    text = str(err.value)
    assert "Move the table away" in text, text
    assert "admission.json" in text, text


def test_a_pass_with_many_queued_tasks_reads_the_events_once(table_at, repo,
                                                             monkeypatch):
    """O(tasks x events): ``_held_recorded`` re-opened the run's
    ``events.jsonl`` to see whether a hold was already recorded, once per
    queued task on every tick -- so two hundred waiting tasks read a growing
    file two hundred times a minute.

    Twelve tasks, all held by the table, and the pass READS the log once.
    Counting read attempts, not successful reads: the first read happens
    before the pass has written anything, so the file need not exist yet.
    RED on the base, which attempts one read per task.
    """
    table_at["put"](_table(arm=[_HZDR]))
    tasks = [{"id": f"p{i}-a1", "brief": "b", "base": "main", "provider": "kit",
              "model": "never-measured"} for i in range(1, 13)]
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "denied_tracked_files", lambda *a, **k: [])
    monkeypatch.setattr(wave, "_launch", lambda *a, **k: pytest.fail("launched"))
    events = str(wave._events_path("r21"))
    reads: list[str] = []
    real_open = open

    def counting(file, mode="r", *a, **kw):
        if str(file) == events and "r" in str(mode):
            reads.append(str(mode))
        return real_open(file, mode, *a, **kw)

    monkeypatch.setattr("builtins.open", counting)
    res = wave.start("r21", tasks, str(repo), wait=False)
    assert len(res.get("held") or {}) == 12, res.get("held")
    assert len(reads) == 1, (len(reads), reads)


def test_the_timeout_reasons_are_the_ones_the_engine_writes(table_at):
    """``_empty_by_timeout`` used to accept ``"ceiling"``, which nothing in
    this repository writes, and any reason containing "turn" -- and it did not
    accept ``budget``, the mapped name of every run-budget stop.

    The set is DERIVED here from the vocabulary: the names ``classify`` can
    emit for an engine reason that means the allowance ran out, taken from
    ``_ENGINE_STOP``'s VALUES (the classified names) restricted to
    ``STOP_REASONS``. A renaming there fails this case, which is the point.
    RED on the base, whose tuple has ``ceiling`` and lacks ``budget``.
    """
    from delfin.agent import turn_outcome
    ran_out = {"timeout", "max_turns", "budget"}
    assert ran_out <= set(turn_outcome.STOP_REASONS), turn_outcome.STOP_REASONS
    derived = {mapped for mapped in turn_outcome._ENGINE_STOP.values()
               if mapped in ran_out}
    # The log carries the CLASSIFIED name, so the engine's raw keys are not
    # accepted and the three mapped names are: the set is exactly derived.
    assert set(admission._ALLOWANCE_RAN_OUT) == derived, (
        set(admission._ALLOWANCE_RAN_OUT) ^ derived)
    assert "ceiling" not in admission._ALLOWANCE_RAN_OUT
    # Every accepted name is one classify() can emit, so a name nothing
    # writes cannot sit here unmeasured.
    assert admission._ALLOWANCE_RAN_OUT <= set(turn_outcome.STOP_REASONS)
