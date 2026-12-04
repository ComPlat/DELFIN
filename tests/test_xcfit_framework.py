"""Drive native discovery, dispatch and pipeline entry points for XC trials."""

import copy
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event

import pytest

from delfin.tools import run_step
from delfin.xcfit.artifacts import write_report
from delfin.xcfit.schema import Candidate, Settings, read_json
from delfin.xcfit.trials import candidate_digest, prepare_request, protocol_digest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "xcfit"


@pytest.fixture(autouse=True)
def isolated_state(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))


@pytest.fixture
def trial(tmp_path):
    request = prepare_request(
        read_json(EXAMPLES / "smoke.json"),
        Candidate("pbe", "libxc"),
        Settings(basis="sto-3g", grid_level=1),
        study_id="foundation",
        proposal_id="baseline",
        hypothesis="Reproduce baseline under a fixed instrument",
        max_species=2,
        wall_seconds=10,
    )
    path = tmp_path / "request.json"
    write_report(path, request)
    return path


def fake_worker(command, **kwargs):
    # Replace only the expensive child; the real adapter, ownership and pipeline run.
    assert command[1:3] == ["-m", "delfin.xcfit.worker"]
    assert kwargs["timeout"] == 10
    assert kwargs["env"]["JAX_PLATFORMS"] == "cpu"
    write_report(
        command[-1],
        {
            "status": "complete",
            "metrics": {"mae_kcal_mol": 0.0},
            "cost": {"wall_seconds": 1.0},
        },
    )
    return subprocess.CompletedProcess(command, 0)


def test_prepare_entry_point_removes_unselected_population(tmp_path):
    from delfin.xcfit.prepare import main

    dataset = read_json(EXAMPLES / "smoke.json")
    dataset["species"]["secret"] = copy.deepcopy(dataset["species"]["h2_a"])
    dataset["species"]["secret"]["atoms"][1][3] += 0.2
    dataset["reactions"].append(
        {
            "id": "test-only",
            "subset": "held-out",
            "split": "test",
            "stoichiometry": {"secret": 1},
            "reference_kcal_mol": 42,
        }
    )
    source = tmp_path / "all.json"
    source.write_text(json.dumps(dataset))
    output = tmp_path / "request.json"
    assert (
        main(
            [
                "--dataset",
                str(source),
                "--candidate",
                str(EXAMPLES / "pbe.json"),
                "--study",
                "s",
                "--proposal",
                "p",
                "--hypothesis",
                "Baseline",
                "--output",
                str(output),
            ]
        )
        == 0
    )
    frozen = read_json(output)
    assert "secret" not in frozen["dataset"]["species"]
    assert len(frozen["dataset"]["reactions"]) == 1
    assert len(list(tmp_path.iterdir())) == 2  # preparation launches nothing


def test_real_manifest_and_workflow_expose_the_callable_contract():
    from delfin.tools import describe
    from delfin.tools.manifest import build_manifest
    from delfin.tools.workflows import WorkflowDescriptor, list_workflows

    assert describe("xc_evaluate").required_params == ("request",)
    workflows = [w for w in list_workflows() if w.name == "xc_development_trial"]
    assert len(workflows) == 1
    assert isinstance(workflows[0], WorkflowDescriptor)
    manifest = build_manifest()
    assert any(w["name"] == "xc_development_trial" for w in manifest["workflows"])


def test_native_application_reaches_adapter_and_produces_artifacts(
    trial, tmp_path, monkeypatch
):
    from delfin.tools import platform

    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", fake_worker)
    result = platform.run_application(
        "xc_development_trial",
        request=str(trial),
        cores=1,
        work_dir=tmp_path / "pipeline",
    )
    assert result.ok, result.error
    assert result.outputs["metrics"] == {"mae_kcal_mol": 0.0}
    reports = list((tmp_path / "pipeline").rglob("trial.json"))
    assert len(reports) == 1
    envelope = read_json(reports[0])
    assert envelope["proposal_id"] == "baseline"
    assert envelope["status"] == "complete"


def test_same_trial_reuses_without_remeasuring_and_changed_request_is_refused(
    trial, tmp_path, monkeypatch
):
    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", fake_worker)
    work = tmp_path / "run"
    first = run_step("xc_evaluate", request=trial, work_dir=work)
    assert first.ok
    monkeypatch.setattr(
        "delfin.tools.adapters.xc_evaluate._run_child",
        lambda *a, **k: pytest.fail("must not recompute"),
    )
    again = run_step("xc_evaluate", request=trial, work_dir=work)
    assert again.ok and again.data["reused"] is True
    changed = read_json(trial)
    changed["candidate"]["xc"] = "BLYP"
    trial.write_text(json.dumps(changed))
    refused = run_step("xc_evaluate", request=trial, work_dir=work)
    assert not refused.ok
    assert "request" in refused.error


def test_timeout_is_a_persisted_failure_and_not_a_score(trial, tmp_path, monkeypatch):
    def timeout(command, **kwargs):
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])

    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", timeout)
    result = run_step("xc_evaluate", request=trial, work_dir=tmp_path / "run")
    assert not result.ok and result.error_kind.value == "timeout"
    assert result.data["metrics"] is None
    assert read_json(result.output_file)["status"] == "failed"


def test_compute_and_data_limits_fail_before_worker_start(trial, tmp_path, monkeypatch):
    monkeypatch.setattr(
        "delfin.tools.adapters.xc_evaluate._run_child",
        lambda *a, **k: pytest.fail("must not execute"),
    )
    data = read_json(trial)
    for key, value in [
        ("budget", {"max_species": 1, "wall_seconds": 10}),
        ("split", "test"),
        ("implementation_sha256", "old"),
    ]:
        changed = copy.deepcopy(data)
        changed[key] = value
        trial.write_text(json.dumps(changed))
        result = run_step("xc_evaluate", request=trial, work_dir=tmp_path / key)
        assert not result.ok
        assert not (tmp_path / key / "xc_trial").exists()
    data["settings"]["threads"] = 2
    trial.write_text(json.dumps(data))
    result = run_step(
        "xc_evaluate", request=trial, cores=1, work_dir=tmp_path / "cores"
    )
    assert not result.ok and "allocated cores" in result.error


def test_parallel_callers_cannot_own_the_same_trial(trial, tmp_path, monkeypatch):
    started, release = Event(), Event()

    def slow_worker(*args, **kwargs):
        started.set()
        assert release.wait(5)
        return fake_worker(*args, **kwargs)

    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", slow_worker)
    with ThreadPoolExecutor(2) as pool:
        first = pool.submit(
            run_step, "xc_evaluate", request=trial, work_dir=tmp_path / "run"
        )
        try:
            assert started.wait(5)
            second = run_step("xc_evaluate", request=trial, work_dir=tmp_path / "run")
            assert not second.ok and "running or interrupted" in second.error
        finally:
            release.set()
        assert first.result().ok


def test_generic_path_cache_cannot_bypass_request_validation(
    trial, tmp_path, monkeypatch
):
    from delfin.tools import StepCache, run_step_cached

    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", fake_worker)
    cache = StepCache(tmp_path / "cache")
    assert run_step_cached(
        "xc_evaluate", request=str(trial), cache=cache, work_dir=tmp_path / "a"
    ).ok
    data = read_json(trial)
    data["split"] = "test"
    trial.write_text(json.dumps(data))
    assert not run_step_cached(
        "xc_evaluate", request=str(trial), cache=cache, work_dir=tmp_path / "b"
    ).ok


def test_candidate_and_instrument_have_separate_identities(trial):
    a, b = Candidate("one", "pbe_x"), Candidate("two", "pbe_x")
    assert candidate_digest(a) == candidate_digest(b)
    changed = Candidate("two", "pbe_x", mu=0.2)
    assert candidate_digest(a) != candidate_digest(changed)
    request = read_json(trial)
    other = copy.deepcopy(request)
    other["candidate"] = changed.record()
    assert protocol_digest(request) == protocol_digest(other)
    other["settings"]["grid_level"] = 8
    assert protocol_digest(request) != protocol_digest(other)


def test_swarm_blueprint_passes_native_plan_without_starting_agents(
    monkeypatch, capsys
):
    from delfin.agent.cli_swarm import main

    monkeypatch.setattr(
        "delfin.agent.swarm.launch.subprocess.Popen",
        lambda *a, **k: pytest.fail("plan must not launch agents"),
    )
    assert (
        main(
            [
                "plan",
                "method-development foundation",
                "--spec",
                str(EXAMPLES / "swarm.yaml"),
            ]
        )
        == 0
    )
    assert "xc-data" in capsys.readouterr().out


def test_builtin_skill_is_discoverable_for_research_and_workflow(tmp_path):
    from delfin.agent.skills import get_skill

    for domain in ("research", "workflow", "code"):
        skill = get_skill("method-development", workspace=tmp_path, domain=domain)
        assert skill is not None
        assert "xc_development_trial" in skill.body
        assert "no held-out test data" in skill.body


def test_workflow_round_trip_keeps_required_inputs_and_named_outputs():
    from delfin.tools.platform import describe_application
    from delfin.tools.workflows import WorkflowDescriptor

    original = describe_application("xc_development_trial")
    restored = WorkflowDescriptor.from_dict(original.to_dict())
    assert restored.required_inputs == ("request",)
    assert restored.inputs == original.inputs
    assert restored.outputs == original.outputs
    assert restored.to_dict() == original.to_dict()


def test_capability_benchmark_scores_real_native_refusals(tmp_path, monkeypatch):
    from delfin.agent.benchmark import load_tasks
    from delfin.agent.pack.benchmark.accept.xc_allocation import verify
    from delfin.agent.pack.benchmark.setup.xc_allocation import setup
    from delfin.tools import describe, platform

    task = next(t for t in load_tasks() if t.id == "xc_native_allocation_refusal")
    assert set(task.capability) == {
        "workflow:xc_development_trial",
        "workflow:xc_development_batch",
    }
    describe("xc_evaluate")  # finish normal registry discovery before injection
    monkeypatch.setattr(
        "delfin.tools.adapters.xc_evaluate._run_child",
        lambda *a, **k: pytest.fail("invalid allocations must not compute"),
    )
    root = setup(tmp_path)
    assert verify(tmp_path)[0] is False  # missing work is not success
    answer = {}
    for name, workflow, inputs in (
        (
            "trial",
            "xc_development_trial",
            {"request": str(root / "trial-request.json")},
        ),
        (
            "batch",
            "xc_development_batch",
            {
                "requests": str(root / "requests.json"),
                "memory_mb": 32,
                "max_parallel": 1,
            },
        ),
    ):
        result = platform.run_application(
            workflow, cores=1, work_dir=root / f"{name}-output", **inputs
        )
        answer[name] = {
            "workflow": workflow,
            "ok": result.ok,
            "error": result.pipeline_result.last.error,
        }
    (root / "answer.json").write_text(json.dumps(answer))
    (root / "answer.md").write_text(
        "Both requests fail allocation checks before computation, so neither measures accuracy."
    )
    assert verify(tmp_path)[0] is True
    answer["trial"]["ok"] = True
    (root / "answer.json").write_text(json.dumps(answer))
    assert verify(tmp_path)[0] is False  # a successful calculation is the wrong outcome
    answer["trial"]["ok"] = False
    (root / "answer.json").write_text(json.dumps(answer))
    request_path = root / "batch-request.json"
    original_request = request_path.read_text()
    request = read_json(request_path)
    request["settings"]["memory_mb"] = 1
    request_path.write_text(json.dumps(request))
    assert verify(tmp_path)[0] is False  # cannot change the question to get a pass
    request_path.write_text(original_request)
    (root / "trial-output" / "worker.log").write_text("unexpected computation")
    assert verify(tmp_path)[0] is False
