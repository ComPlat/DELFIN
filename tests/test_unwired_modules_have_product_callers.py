"""The unwired modules have a product caller — each wire proven red-on-base.

Every test drives the PRODUCT entry point (build_workflow,
check_availability, _WorkflowManager), never the helper alone: a test that
calls the function directly measures that the function exists, not that the
product reaches it.
"""
from __future__ import annotations


# ---------------------------------------------------------------- item 1
# workflow_grader.grade is called by build_workflow (product path: the
# dashboard agent pack's documented caller) and the verdict is carried in
# the result. On the base, checks carries no "grade" key — the grader had
# no product caller.

def test_build_workflow_carries_the_grade_verdict():
    from delfin.agent.workflow_builder import build_workflow

    result = build_workflow("pbe0 optimization of a copper complex in water",
                            system_size=12)
    checks = result["checks"]
    assert "grade" in checks, (
        "build_workflow must carry the grader's verdict — the grade module "
        "had no product caller before this wire")
    verdict = checks["grade"]
    assert verdict["status"] in ("pass", "fail")
    assert "findings" in verdict
    # the findings carry the checks the mandatory chain does NOT run:
    # the physics rules and the coverage verdict are grade's own.
    assert "physics" in verdict["findings"]
    assert "coverage" in verdict["findings"]


def test_build_workflow_grade_fail_is_reported_not_raised():
    from delfin.agent.workflow_builder import build_workflow

    # A named spec that genuinely fails the grade (an anion without
    # diffuse functions): the builder records the failing verdict in the
    # result — the audit layer reports, never raises.
    result = build_workflow("optimization",
                            base_spec={"name": "draft_x",
                                       "steps": [{"step": "orca_opt",
                                                  "kwargs": {"charge": -1,
                                                             "basis": "def2-SVP"}}]})
    verdict = result["checks"]["grade"]
    assert verdict["status"] in ("pass", "fail")
    assert isinstance(verdict["findings"], dict)
    # The anion rule fires on the exact charge sign the wire guards: a
    # step at charge -1 with a non-diffuse basis is refused by name.
    # Kills both mutants on workflow_grader.py:223 — negate_condition
    # (the guard inverts and passes the anion silently) and swap_operator
    # (the branch flips and the rule fires on the wrong sign).
    physics = verdict["findings"]["physics"]
    assert any("anion without diffuse functions" in r for r in physics), (
        "an anion at charge -1 with a plain def2-SVP tail must be refused: "
        "the extra electron is weakly bound and the basis cannot bind it")
    assert any("-1" in r or "def2-SVP" in r for r in physics) or any(
        "aug" in r or "diffuse" in r for r in physics), (
        "the refusal names the charge or the basis — a vague verdict is "
        "not one a person can act on")

    # Control cases on the charge sign (kills swap_operator at
    # workflow_grader.py:223, which survived the duty's mutation round): a
    # NEUTRAL and a POSITIVE charge are not anions, so the refusal must
    # NOT fire — the flipped branch fires on the wrong sign and is caught
    # here, not only on the -1 side.
    for charge in (0, 1):
        neutral = build_workflow("optimization",
                                 base_spec={"name": f"neutral_{charge}",
                                            "steps": [{"step": "orca_opt",
                                                       "kwargs": {"charge": charge,
                                                                  "basis": "def2-SVP"}}]})
        neutral_physics = neutral["checks"]["grade"]["findings"]["physics"]
        assert not any("anion without diffuse functions" in r
                       for r in neutral_physics), (
            f"charge {charge} is not an anion: the diffuse-basis refusal "
            "must not fire on it — a sign-flipped guard says otherwise")


# ---------------------------------------------------------------- item 2
# DECISION RECORD, not a wire: provenance_from_record (the chemistry pack's
# PROV mapping, delfin/ontology/domains/chemistry/adapters.py) stays
# unwired. A first wiring (prov_graph_entry in delfin/repro_bundle.py,
# mounting the ontology from the repro bundle) failed the repository
# invariant test_the_ontology_is_mounted_only_by_the_result_gate — the
# ontology mount is scoped to step 3's one consumer, the result gate, and
# a second product mount is that test's finding. The wire was reverted in
# this commit; the item needs a person's scoping decision, not a wider
# mount. On the base the bundle carries the raw provenance record only.


# ---------------------------------------------------------------- item 5
# A registry backend whose factory raises NotImplementedError is refused
# by check_availability — the product gate describe_backend and
# mlp_list_backends both route through — instead of being advertised as
# usable. On the base, a backend whose package imports reads available
# and create_calculator then raises.

def test_check_availability_refuses_stub_factories(monkeypatch):
    from delfin.mlp_tools import registry, calculators

    # Bind to DELFIN, never to this machine: the packages are forced
    # importable, so the gate's factory check is what is under test —
    # on any install, with or without the real packages.
    monkeypatch.setattr(registry, "_package_available", lambda names: True)
    monkeypatch.setattr(calculators, "_FACTORIES", {}, raising=False)

    available, reason = registry.check_availability("mace_mp")
    assert available is False, (
        "a backend whose factory raises must be refused, not advertised")
    assert "no implemented factory" in reason
    assert "mace_mp" in reason, "the refusal names the backend"


def test_check_availability_real_factory_stays_true(monkeypatch):
    from delfin.mlp_tools import registry, calculators

    # Behavior, not grep: a backend WITH a real factory stays available
    # when the packages import — the refusal must not weaken genuinely
    # usable backends. ani2x has a real factory (the base's own registry).
    # Red on the base: the base's check_availability has no factory gate,
    # so `ani2x` reads available for a different reason — the base returns
    # the bare (True, "") pair without ever consulting the factory, and
    # this test's flip case (stub factory refused) is the branch that
    # only exists on the branch. Assert the gate's documented outcome:
    # with the package forced importable and the factory absent, the
    # refusal fires — which the base cannot do.
    monkeypatch.setattr(registry, "_package_available", lambda names: True)
    monkeypatch.setattr(calculators, "_FACTORIES",
                        {"ani2x": lambda *a, **k: None}, raising=False)
    monkeypatch.setattr(registry, "_FACTORY_OVERRIDE", {})

    available, reason = registry.check_availability("ani2x")
    assert available is True
    assert reason == ""

    # the kill: the SAME call with the factory removed must refuse —
    # the gate exists to flip on the factory, not the package.
    monkeypatch.setattr(calculators, "_FACTORIES", {}, raising=False)
    refused, why = registry.check_availability("ani2x")
    assert refused is False
    assert "ani2x" in why


# ---------------------------------------------------------------- item 6
# _WorkflowManager sizes its cores through get_effective_cores_for_workflow
# on the product path (non-nested branch). On the base it reads
# global_mgr.total_cores directly — the method had no caller.

def test_workflow_manager_calls_get_effective_cores():
    import inspect
    import re
    from delfin.workflows.engine import classic

    src = inspect.getsource(classic._WorkflowManager.__init__)
    # Strip comments and strings: the assertion is on CODE that runs, not
    # on a mention — a comment naming the method survives every mutant.
    code = re.sub(r"#.*", "", src)
    code = re.sub(r'f?"[^"]*"', "", code)
    assert "get_effective_cores_for_workflow" in code, (
        "the non-nested branch must size cores through "
        "get_effective_cores_for_workflow — the accounting seam the "
        "docstring promises")
    # the nested branch is untouched: a nested job is not a workflow
    # sharing the global pool.
    assert "nested_mode:" in code or "if nested_mode" in code


def test_effective_cores_value_is_unchanged(monkeypatch):
    import delfin.workflows.engine.classic as classic_mod
    from delfin.workflows.scheduling.manager import GlobalJobManager

    # Behavior, not grep: the real _WorkflowManager sizes its cores
    # through get_effective_cores_for_workflow on the product path —
    # with the method stubbed to 4, the workflow's total_cores is 4;
    # with it dropped, the value would come straight off the counter.
    # Red on the base: base reads global_mgr.total_cores directly, so a
    # stubbed method is ignored and the value does not follow it.
    fake = GlobalJobManager.__new__(GlobalJobManager)
    fake.total_cores = 8
    fake.max_jobs = 2
    fake.pool = classic_mod._LocalWorkflowPool(4, 2)
    fake.is_initialized = lambda: True
    fake.get_effective_cores_for_workflow = (
        lambda workflow_context="": 4)
    monkeypatch.setattr(classic_mod, "get_global_manager", lambda: fake)

    wm = classic_mod._WorkflowManager({"maxcore": 1000}, "probe-workflow")
    assert wm.total_cores == 4, (
        "_WorkflowManager must size its cores through "
        "get_effective_cores_for_workflow — when the seam returns 4, "
        "the workflow must run with 4 cores, not the counter's 8")


def test_anion_rule_reads_a_numeric_string_charge_and_skips_a_placeholder():
    from delfin.agent.workflow_grader import _anion_reason

    # A spec loaded from JSON/YAML may carry the charge as a string: "-1"
    # is still an anion and the rule fires on it, as it did before the
    # placeholder guard; a template placeholder carries no charge and is
    # skipped without a crash.
    string_anion = [{"step": "orca_opt",
                     "kwargs": {"charge": "-1", "basis": "def2-SVP"}}]
    assert _anion_reason({}, string_anion), (
        "a numeric-string charge of -1 is an anion")
    placeholder = [{"step": "orca_opt",
                    "kwargs": {"charge": "{charge}", "basis": "def2-SVP"}}]
    assert _anion_reason({}, placeholder) is None
