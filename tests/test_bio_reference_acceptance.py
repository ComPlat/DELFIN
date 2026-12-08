"""Reference-gate tests use no installed scientific engine."""

import copy
import hashlib

import pytest

from delfin.tools.bio.acceptance import (
    assess,
    digest,
    run_reference,
    validate_reference,
)


@pytest.fixture
def reference_case(tmp_path):
    path = tmp_path / "input.pdb"
    path.write_text("fixed test input")
    plan = {"inputs": {"protein": {"path": str(path)}}, "nodes": [{"id": "md"}]}
    reference = {
        "schema_version": 1,
        "source": "synthetic gate regression only",
        "revision": "1",
        "plan_sha256": digest(plan),
        "inputs_sha256": {"protein": hashlib.sha256(path.read_bytes()).hexdigest()},
        "checks": [
            {
                "node": "md",
                "path": ["energy"],
                "expected": -10.0,
                "atol": 0.1,
                "unit": "kJ/mol",
            }
        ],
    }
    return plan, reference


def manifest(value=-10.0):
    return {
        "status": "success",
        "execution_performed": True,
        "steps": [{"id": "md", "status": "success", "data": {"energy": value}}],
    }


def test_reference_agreement_and_outside_tolerance(reference_case):
    plan, ref = reference_case
    validate_reference(ref, plan)
    assert assess(manifest(), ref)["status"] == "passed"
    assert assess(manifest(-9.0), ref)["status"] == "failed"


@pytest.mark.parametrize("value", [True, float("nan"), float("inf"), None, "10"])
def test_invalid_observables_fail(reference_case, value):
    assert assess(manifest(value), reference_case[1])["status"] == "failed"


def test_missing_or_unexecuted_results_fail(reference_case):
    ref = reference_case[1]
    for result in (
        {"status": "blocked"},
        {**manifest(), "execution_performed": False},
        {**manifest(), "steps": []},
        {**manifest(), "status": "failed"},
    ):
        assert assess(result, ref)["status"] == "failed"


def test_input_and_plan_changes_rejected(reference_case):
    plan, ref = reference_case
    changed = copy.deepcopy(plan)
    changed["nodes"][0]["settings"] = {"seed": 4}
    with pytest.raises(ValueError, match="plan identity"):
        validate_reference(ref, changed)
    from pathlib import Path

    Path(plan["inputs"]["protein"]["path"]).write_text("changed")
    with pytest.raises(ValueError, match="input identity"):
        validate_reference(ref, plan)


def test_negative_tolerance_and_duplicate_checks_rejected(reference_case):
    plan, ref = reference_case
    ref["checks"][0]["atol"] = -1
    with pytest.raises(ValueError, match="tolerance"):
        validate_reference(ref, plan)
    ref["checks"][0]["atol"] = 1
    ref["checks"].append(dict(ref["checks"][0]))
    with pytest.raises(ValueError, match="duplicate"):
        validate_reference(ref, plan)


def test_native_plan_execution_and_report(tmp_path, monkeypatch, reference_case):
    plan, ref = reference_case
    from delfin.tools.bio import execution

    calls = []

    def execute(actual, directory, **kwargs):
        calls.append((actual, directory, kwargs))
        return manifest()

    monkeypatch.setattr(execution, "execute_plan", execute)
    output = tmp_path / "acceptance"
    assert run_reference(plan, ref, output)["status"] == "passed"
    assert calls[0][0] == plan
    assert (output / "execution.json").is_file()
    with pytest.raises(FileExistsError):
        run_reference(plan, ref, output)


@pytest.mark.parametrize("raises", [True, False])
def test_failed_execution_is_preserved(tmp_path, monkeypatch, reference_case, raises):
    import json

    from delfin.tools.bio import execution

    plan, ref = reference_case

    def execute(*args, **kwargs):
        if raises:
            raise RuntimeError("engine unavailable")
        return {"status": "blocked", "execution_performed": False, "steps": []}

    monkeypatch.setattr(execution, "execute_plan", execute)
    output = tmp_path / "failed"
    assert run_reference(plan, ref, output)["status"] == "failed"
    recorded = json.loads((output / "execution.json").read_text())
    assert recorded["status"] in {"blocked", "failed"}
