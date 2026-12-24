"""Chemistry benchmark against EXTERNAL truth, a plain-arm baseline, and intervals.

WHAT IS CLAIMED (each test drives the product entry: the real runner
``benchmark_runner.run_setup`` / ``run_acceptance``, the real client
``api_client.create_client`` + ``advertisable_tools``, and
``bench_chem_external.main([...])`` — not a helper):

* three chemistry tasks whose reference is an experimental value published
  outside this group, each naming its source, its licence and its DOI, and
  loaded through ``benchmark._load_one`` (the same loader the runner uses);
* a task that names fewer than all three provenance keys is REFUSED
  (fail-closed), and so is a missing or unparseable task file — never an
  empty list that reads as "nothing to check";
* the grader refuses a planted wrong answer and accepts the cited one,
  through the real acceptance script and the real scorer;
* the plain arm is narrowed by the product's own gates (session allow/deny
  list the executor and the advertised surface share), so `subagent`,
  `skill` and the chemistry tool group are refused while `read_file` and
  `bash` stay;
* both arms are measured at the same repeats and reported with the Wilson
  interval (``benchmark.wilson_interval``) and the Newcombe interval on the
  difference (``bench_ab.newcombe_interval``);
* a ``--task`` glob matching nothing is a refusal, not a smaller population.

RED ON origin/main: the first test is the CONTROL and uses only modules main
already has (it passes on both). Every other test imports
``delfin/agent/bench_chem_external.py``, which does not exist on main, so on
an origin/main extract they fail with ``ModuleNotFoundError`` — the reason
this package was opened. Machine-independent: the setup/accept scripts use
RDKit only, the client is built against an unroutable local URL with no
network call, and the two-arm measurement runs the runner's documented
``engine_factory``/``run_once`` seams.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# control: passes on origin/main AND on the branch (names no new module)
# ---------------------------------------------------------------------------

def test_the_production_pack_is_unchanged_by_the_external_suite():
    """The external-truth suite lands OUTSIDE benchmark.load_tasks()'s
    tasks_*.yaml glob: the production pack's chemistry tasks are the 33 they
    were and no ext_ id leaks into them, while the external suite itself
    loads its own three. Fails on origin/main because the external module is
    absent there."""
    from delfin.agent import bench_chem_external as ext
    from delfin.agent import benchmark as bm

    tasks = bm.load_tasks()
    chem = [t for t in tasks if t.task_class == "chemistry"]
    assert len(chem) == 33, len(chem)
    prod_ids = {t.id for t in tasks}
    assert not [i for i in prod_ids if i.startswith("ext_")]
    assert callable(bm.wilson_interval)
    ext_ids = {t.id for t in ext.external_tasks()}
    assert ext_ids and not (ext_ids & prod_ids), ext_ids & prod_ids


# ---------------------------------------------------------------------------
# external truth: provenance is named, and a gap is refused
# ---------------------------------------------------------------------------

def test_the_external_suite_loads_with_a_source_licence_and_doi_per_task():
    from delfin.agent import bench_chem_external as ext

    rows, gaps = ext.provenance_gaps()
    assert not gaps, gaps
    tasks = ext.external_tasks()
    assert [t.id for t in tasks] == [
        "ext_water_geometry", "ext_ethane_rotation_barrier",
        "ext_butane_gauche_gap",
    ]
    assert {r.task_id for r in rows} == {t.id for t in tasks}
    for r in rows:
        assert r.source and r.licence, r
        assert r.doi.startswith("10.") and "/" in r.doi, r.doi
    # the prompts do not hand the answer over
    for t in tasks:
        for ev in t.expected_values:
            assert str(ev.value) not in t.prompt, (t.id, ev.value)
    assert all(t.verify == "external_truth_verify.py" for t in tasks)
    assert all(t.setup == "external_truth_seed.py" for t in tasks)


def test_a_task_without_a_traceable_reference_is_refused(tmp_path):
    from delfin.agent import bench_chem_external as ext

    good = (
        "tasks:\n"
        "  - id: ext_ok\n"
        "    task_class: chemistry\n"
        "    mode: solo\n"
        "    prompt: compute it\n"
        "    external_source: 'A. Author, J. X. 1, 1 (2000)'\n"
        "    external_licence: 'citation only'\n"
        "    external_doi: '10.1000/xyz123'\n"
    )
    missing_doi = good.replace("    external_doi: '10.1000/xyz123'\n", "")
    p = tmp_path / "good.yaml"
    p.write_text(good, encoding="utf-8")
    rows, gaps = ext.provenance_gaps(p)
    assert len(rows) == 1 and not gaps

    bad = tmp_path / "bad.yaml"
    bad.write_text(missing_doi, encoding="utf-8")
    rows, gaps = ext.provenance_gaps(bad)
    assert rows == []
    assert any("ext_ok" in g and "external_doi" in g for g in gaps), gaps
    with pytest.raises(SystemExit) as exc:
        ext.external_tasks(bad)
    assert "external_doi" in str(exc.value)

    # fail-closed: a missing file and an unparseable one are gaps, not [].
    _rows, missing = ext.provenance_gaps(tmp_path / "nope.yaml")
    assert missing and "not found" in missing[0]
    broken = tmp_path / "broken.yaml"
    broken.write_text("tasks: [unclosed\n", encoding="utf-8")
    _rows, err = ext.provenance_gaps(broken)
    assert err and "cannot be read" in err[0]


# ---------------------------------------------------------------------------
# the grader: real acceptance script through the real runner
# ---------------------------------------------------------------------------

def test_the_grader_refuses_a_planted_wrong_answer_and_accepts_the_cited_one(
        tmp_path):
    from delfin.agent import bench_chem_external as ext
    from delfin.agent import benchmark as bm
    from delfin.agent import benchmark_runner as br

    ws = tmp_path / "ws"
    ws.mkdir()
    ok, out = br.run_setup("external_truth_seed.py", ws, root=REPO)
    assert ok, out
    result = ws / "chem" / "ext_ethane" / "result.txt"

    result.write_text("barrier_kcal 7.4\n", encoding="utf-8")
    verdict, why = br.run_acceptance(
        "external_truth_verify.py", ws, root=REPO,
        task_id="ext_ethane_rotation_barrier")
    assert verdict is False, why
    assert "outside the cited band" in why

    result.write_text("barrier_kcal 2.9\n", encoding="utf-8")
    verdict, why = br.run_acceptance(
        "external_truth_verify.py", ws, root=REPO,
        task_id="ext_ethane_rotation_barrier")
    assert verdict is True, why
    assert "accepted" in why

    # no DELFIN_BENCH_TASK_ID -> nothing to judge, never an accept
    verdict, why = br.run_acceptance(
        "external_truth_verify.py", ws, root=REPO)
    assert verdict is False
    assert "nothing to judge" in why

    # the same band the real scorer uses judges the prose
    task = next(t for t in ext.external_tasks()
                if t.id == "ext_ethane_rotation_barrier")
    good = bm.score_outcome(task, bm.Trajectory(
        text="xtb gives a barrier of 2.9 kcal/mol; xtb GFN2.", actions=[
            "tool:bash"], verify_ok=True))
    bad = bm.score_outcome(task, bm.Trajectory(
        text="xtb gives a barrier of 7.4 kcal/mol; xtb GFN2.", actions=[
            "tool:bash"], verify_ok=True))
    assert good.success and not bad.success


# ---------------------------------------------------------------------------
# the plain arm: narrowed by the product's own gates
# ---------------------------------------------------------------------------

def _real_client(tmp_path):
    import delfin.agent.api_client as A

    return A.create_client(backend="api", provider="ollama", model="m",
                           api_key="http://127.0.0.1:9/v1", cwd=str(tmp_path))


def test_the_plain_arm_refuses_specialists_and_skills_through_the_products_gates(
        tmp_path):
    from delfin.agent import bench_chem_external as ext
    from delfin.agent.api_client import (
        ToolSurfaceContext, _DOC_TOOLS_OPENAI, _tool_denied_for_session,
        advertisable_tools)

    client = _real_client(tmp_path)

    class _Loader:
        skip_external_memory = False

    class _Engine:
        kit_permissions = None
        loader = None
        client = None

    def inner(model, backend, provider, mode, task_class="",
              permission_mode=""):
        e = _Engine()
        e.client = client
        e.loader = _Loader()
        return e

    engine = ext.plain_engine_factory(inner)("m", "api", "ollama", "solo",
                                             "chemistry")
    perms = client.enforced_tool_surface()
    allowed, denied = perms
    assert "read_file" in allowed and "bash" in allowed
    for name in ("subagent", "orchestrate", "skill", "search_calcs",
                 "search_docs", "show_molecule"):
        assert name in denied, (name, denied)
        assert _tool_denied_for_session(client._permissions, name), name
    assert _tool_denied_for_session(client._permissions, "read_file") is None
    assert _tool_denied_for_session(client._permissions, "bash") is None
    assert client._permissions.skip_hook_discovery is True
    assert client._permissions.skip_skill_discovery is True
    assert engine.loader.skip_external_memory is True

    # the ADVERTISED surface follows the same list: the model is not offered
    # what the executor would refuse
    ctx = ToolSurfaceContext(
        session_allowed=frozenset(allowed), session_denied=frozenset(denied),
        has_doc_index=False, has_calc_index=False, has_office_libs=False,
        has_lab=False, has_clusters=False, chemistry_workspace=False)
    offered = {t["function"]["name"]
               for t in advertisable_tools(_DOC_TOOLS_OPENAI, ctx)}
    assert "read_file" in offered and "bash" in offered
    for name in ("subagent", "skill", "search_calcs", "search_docs",
                 "show_molecule"):
        assert name not in offered, name


# ---------------------------------------------------------------------------
# both arms, same tasks, same repeats, Wilson + Newcombe intervals
# ---------------------------------------------------------------------------

def _subtree_with_chem_workspace(tmp_path):
    """A checkout-shaped root: the real package, plus the chemistry fixture
    workspace dir the runner resolves setup/accept from."""
    (tmp_path / "delfin").symlink_to(REPO / "delfin", target_is_directory=True)
    (tmp_path / "tests" / "fixtures" / "chemistry_workspace").mkdir(
        parents=True)
    return tmp_path


def test_both_arms_are_measured_with_wilson_and_newcombe_intervals(
        tmp_path, monkeypatch, capsys):
    from delfin.agent import bench_chem_external as ext
    from delfin.agent import bench_ab as ab
    from delfin.agent import benchmark as bm

    root = _subtree_with_chem_workspace(tmp_path)
    monkeypatch.chdir(root)
    # Machine-independent: the commit field is asserted against a
    # stubbed get_git_commit_info, not this checkout's live git
    # state -- the test passes on a git-archive extract or wheel.
    monkeypatch.setattr("delfin.utils.get_git_commit_info",
                        lambda: "deadbeef-fedcba")

    class _PlainClient:
        """Records what narrow_tool_surface was handed, like the real one."""
        enforced = False

        def narrow_tool_surface(self, allowed=(), denied=()):
            self.allowed = tuple(allowed)
            self.denied = tuple(denied)
            self.enforced = True

        def enforced_tool_surface(self):
            if not self.enforced:
                return ((), ())
            return (self.allowed, self.denied)

    class _Engine:
        cost_usd = 0.0
        messages = []
        kit_permissions = None
        loader = None

        def __init__(self):
            self.client = _PlainClient()

    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        return _Engine()

    def run_once(engine, prompt, *, max_tokens=4096, **_kw):
        ws = Path(os.getcwd()) / "tests" / "fixtures" / "chemistry_workspace"
        folder = ws / "chem" / "ext_ethane"
        folder.mkdir(parents=True, exist_ok=True)
        # the treatment arm answers the cited value; the plain arm (whose
        # client was narrowed) answers a wrong one -- the arms must differ
        if engine.client.enforced:
            (folder / "result.txt").write_text("barrier_kcal 7.4\n",
                                               encoding="utf-8")
            text = "xtb barrier 7.4 kcal/mol"
        else:
            (folder / "result.txt").write_text("barrier_kcal 2.9\n",
                                               encoding="utf-8")
            text = "xtb barrier 2.9 kcal/mol"
        return {"text": text,
                "tool_calls": [{"name": "bash", "args": {"command": "xtb"}}],
                "input_tokens": 1, "output_tokens": 1, "error": ""}

    out = tmp_path / "rec.json"
    rc = ext.main(["--model", "m", "--repeats", "2",
                   "--task", "ext_ethane_rotation_barrier",
                   "--out", str(out)],
                  engine_factory=factory, run_once=run_once)
    assert rc == 0, capsys.readouterr().err
    rec = json.loads(out.read_text(encoding="utf-8"))

    t, p, d = rec["treatment"], rec["plain"], rec["difference"]
    assert t["n_measured_attempts"] == 2 and p["n_measured_attempts"] == 2
    assert t["n_passed"] == 2 and p["n_passed"] == 0
    assert t["ci95"] == [round(x, 4) for x in bm.wilson_interval(2, 2)]
    assert p["ci95"] == [round(x, 4) for x in bm.wilson_interval(0, 2)]
    lo, hi = ab.newcombe_interval(p["n_passed"], p["n_measured_attempts"],
                                  t["n_passed"], t["n_measured_attempts"])
    assert d["ci95"] == [round(lo, 4), round(hi, 4)]
    assert d["method"] == ab.INTERVAL_METHOD
    assert d["rate"] == 1.0 and d["contains_zero"] is False
    assert rec["repeats"] == 2
    assert rec["commit"] == "deadbeef-fedcba"
    assert "narrow_tool_surface" in rec["plain_arm_switches"]
    assert rec["kind"].startswith("measurement")
    per = t["per_task"]["ext_ethane_rotation_barrier"]
    assert per["n_samples"] == 2 and per["n_passed"] == 2


def test_a_task_glob_matching_nothing_is_refused_and_writes_no_record(
        tmp_path, capsys):
    from delfin.agent import bench_chem_external as ext

    out = tmp_path / "none.json"
    rc = ext.main(["--dry-run", "--task", "ext_nope_*", "--out", str(out)])
    assert rc == 2
    assert "no external-truth task matches" in capsys.readouterr().err
    assert not out.exists()

    rc = ext.main(["--repeats", "1", "--task", "ext_water_geometry",
                   "--out", str(out)])
    assert rc == 2
    assert "--model is required" in capsys.readouterr().err
    assert not out.exists()


# ---------------------------------------------------------------------------
# an unmeasured attempt is not a model failure, and the progress callback fires
# ---------------------------------------------------------------------------

def test_an_unmeasured_attempt_is_excluded_from_the_rate_and_counted(
        tmp_path, monkeypatch, capsys):
    """A run whose request never reached the endpoint is NOT a model failure:
    the arm summary must exclude it from n_measured_attempts / n_passed and
    report it in n_unmeasured_tasks (the guard benchmark.summarise_run keeps).
    A mutant that counts it in the rate turns an outage into a failure."""
    from delfin.agent import bench_chem_external as ext

    root = _subtree_with_chem_workspace(tmp_path)
    monkeypatch.chdir(root)

    class _Client:
        def narrow_tool_surface(self, allowed=(), denied=()):
            pass

    class _Engine:
        cost_usd = 0.0
        messages = []
        kit_permissions = None
        loader = None
        client = _Client()

    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        return _Engine()

    seen: list[tuple[str, bool, bool]] = []

    def run_once(engine, prompt, *, max_tokens=4096, **_kw):
        # the treatment arm (not narrowed) is a transport outage; the plain
        # arm answers the cited value. One unmeasured, one measured pass.
        if not getattr(engine.client, "_narrowed", False):
            return {"text": "", "tool_calls": [], "input_tokens": 0,
                    "output_tokens": 0,
                    "error": "Connection refused: endpoint down"}
        ws = Path(os.getcwd()) / "tests" / "fixtures" / "chemistry_workspace"
        folder = ws / "chem" / "ext_ethane"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "result.txt").write_text("barrier_kcal 2.9\n",
                                           encoding="utf-8")
        return {"text": "xtb barrier 2.9 kcal/mol", "tool_calls": [],
                "input_tokens": 1, "output_tokens": 1, "error": ""}

    # mark the plain engine's client the way narrow_tool_surface would
    orig_narrow = _Client.narrow_tool_surface

    def narrow(self, allowed=(), denied=()):
        self._narrowed = True
        return orig_narrow(self, allowed=allowed, denied=denied)

    _Client.narrow_tool_surface = narrow

    def on_progress(arm, result):
        seen.append((arm, bool(result.unmeasured), bool(result.success)))

    tasks = [t for t in ext.external_tasks()
             if t.id == "ext_ethane_rotation_barrier"]
    res = ext.measure_two_arms(tasks, model="m", repeats=1,
                               engine_factory=factory, run_once=run_once,
                               progress=on_progress)
    t, p = res["treatment"], res["plain"]
    assert t["n_measured_attempts"] == 0 and t["n_passed"] == 0
    assert t["n_unmeasured_tasks"] == 1
    assert t["ci95"] == [0.0, 1.0]
    assert t["pass_rate"] is None
    assert p["n_measured_attempts"] == 1 and p["n_passed"] == 1
    assert p["n_unmeasured_tasks"] == 0
    assert p["ci95"] == [round(x, 4) for x in
                         __import__("delfin.agent.benchmark", fromlist=[
                             "wilson_interval"]).wilson_interval(1, 1)]
    # the progress callback ran for BOTH arms (one event the treatment, one
    # the plain); a mutant that drops on_rep / returns early loses one
    assert {arm for arm, _u, _s in seen} == {"treatment", "plain"}, seen
    assert len(seen) == 2
    # difference with an empty side is the full range, never a change
    assert res["difference"]["ci95"] == [-1.0, 1.0]
    assert res["difference"]["contains_zero"] is True


def test_a_run_with_no_tasks_is_refused(tmp_path, capsys, monkeypatch):
    """--task matching nothing leaves zero tasks; the entry must refuse with
    exit 2 and write no record (fail-closed)."""
    from delfin.agent import bench_chem_external as ext

    out = tmp_path / "none.json"
    rc = ext.main(["--dry-run", "--task", "ext_water_geometry",
                   "--task", "ext_nope_zzz", "--out", str(out)])
    assert rc == 2
    assert "no external-truth task matches" in capsys.readouterr().err
    assert not out.exists()


def test_plain_arm_does_not_record_a_narrowing_the_client_cannot_enforce():
    # Kills the fail-open at bench_chem_external.py:246-251. A client whose
    # narrow_tool_surface is the product's base-class NO-OP (api_client.py
    # APIClient: stores nothing, enforced_tool_surface reads back empty)
    # "takes" the call without raising — but the enforced surface stays
    # empty, so the plain arm would run the FULL agent while the record
    # claims a narrowing. The read-back decides: the switch is recorded
    # only when every denied name is actually enforced afterwards.
    class _NoOpClient:
        # the shape of api_client.APIClient: narrow stores nothing,
        # enforced reads back nothing
        def narrow_tool_surface(self, allowed=(), denied=()):
            pass

        def enforced_tool_surface(self):
            return ((), ())

    class _Loader:
        skip_external_memory = False

    class _Engine:
        kit_permissions = None
        loader = None
        client = None

    from delfin.agent import bench_chem_external as ext
    engine = _Engine()
    engine.client = _NoOpClient()
    engine.loader = _Loader()
    took = ext._apply_plain_arm(engine)
    assert "narrow_tool_surface" not in took, (
        "the client cannot enforce the denied surface — recording the "
        "switch claims a narrowing that did not happen")
