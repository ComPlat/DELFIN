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


@pytest.fixture
def settings_reference(tmp_path):
    from delfin.tools.bio.acceptance import input_snapshot

    ligand = tmp_path / "ligand.sdf"
    charges = tmp_path / "charges.json"
    forcefield = tmp_path / "forcefield.offxml"
    ligand.write_text("synthetic identity fixture; no engine input")
    charges.write_text('{"charges": [0.0]}')
    forcefield.write_text('<SMIRNOFF version="0.3"/>')
    plan = {
        "schema_version": 1,
        "inputs": {"ligand": {"type": "ligand", "path": str(ligand)}},
        "nodes": [
            {
                "id": "md",
                "backend": "ligand_parameterize",
                "inputs": {"ligand": "inputs.ligand"},
                "settings": {
                    "charges_file": str(charges),
                    "forcefield_file": str(forcefield),
                    "python": "/runtime/not-required-for-snapshot",
                },
            }
        ],
    }
    reference = {
        **input_snapshot(plan),
        "source": "synthetic identity regression",
        "revision": "1",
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


def test_snapshot_uses_declared_files_without_runtime_probe(
    settings_reference, monkeypatch
):
    from delfin.tools.bio import execution
    from delfin.tools.bio.acceptance import input_snapshot

    monkeypatch.setattr(
        execution,
        "preflight_plan",
        lambda *a, **k: pytest.fail("must not probe runtime"),
    )
    monkeypatch.setattr(
        execution, "execute_plan", lambda *a, **k: pytest.fail("must not execute")
    )
    plan, ref = settings_reference
    snapshot = input_snapshot(plan)
    assert snapshot["settings_sha256"] == ref["settings_sha256"]
    assert set(snapshot["settings_sha256"]["md"]) == {"charges_file", "forcefield_file"}
    validate_reference(ref, plan)


@pytest.mark.parametrize("parameter", ["charges_file", "forcefield_file"])
def test_same_path_changed_settings_file_refused_before_execution(
    settings_reference, tmp_path, monkeypatch, parameter
):
    from pathlib import Path

    from delfin.tools.bio import execution

    plan, ref = settings_reference
    target = Path(plan["nodes"][0]["settings"][parameter])
    target.write_text("{}" if target.suffix == ".json" else "changed forcefield")
    monkeypatch.setattr(
        execution,
        "execute_plan",
        lambda *a, **k: pytest.fail("changed input reached engine"),
    )
    with pytest.raises(ValueError, match="settings file identity"):
        run_reference(plan, ref, tmp_path / "refused")
    assert not (tmp_path / "refused").exists()


@pytest.mark.parametrize("change", ["missing", "extra", "wrong"])
def test_settings_reference_requires_exact_coverage(settings_reference, change):
    plan, ref = settings_reference
    if change == "missing":
        del ref["settings_sha256"]["md"]["charges_file"]
    elif change == "extra":
        ref["settings_sha256"]["unknown_node"] = {}
    else:
        ref["settings_sha256"]["md"]["charges_file"] = "0" * 64
    with pytest.raises(ValueError, match="settings file identity"):
        validate_reference(ref, plan)


def test_runtime_changes_are_covered_by_plan_identity(settings_reference):
    plan, ref = settings_reference
    plan["nodes"][0]["settings"]["python"] = "/different/runtime"
    with pytest.raises(ValueError, match="plan identity"):
        validate_reference(ref, plan)


@pytest.mark.parametrize("parameter", ["typo_file", "ligand_file"])
def test_snapshot_refuses_unknown_and_overridden_inputs(settings_reference, parameter):
    from delfin.tools.bio.acceptance import input_snapshot

    plan, _ = settings_reference
    plan["nodes"][0]["settings"][parameter] = "/missing"
    with pytest.raises(ValueError, match="unknown or input-overriding"):
        input_snapshot(plan)


def test_post_run_mismatch_keeps_native_execution_evidence(
    settings_reference, tmp_path, monkeypatch
):
    import json
    from pathlib import Path

    from delfin.tools.bio import execution

    plan, ref = settings_reference

    def execute(*args, **kwargs):
        Path(plan["nodes"][0]["settings"]["charges_file"]).write_text(
            '{"charges": [1.0]}'
        )
        return manifest()

    monkeypatch.setattr(execution, "execute_plan", execute)
    output = tmp_path / "changed-during-run"
    report = run_reference(plan, ref, output)
    assert report["status"] == "failed"
    assert "settings file identity" in report["reference_validation_error"]
    recorded = json.loads((output / "execution.json").read_text())
    assert recorded["execution_performed"] is True
    assert recorded["steps"][0]["data"]["energy"] == -10.0


def test_snapshot_cli_writes_no_reference_values_or_execution(
    settings_reference, tmp_path, monkeypatch
):
    import json

    from delfin.tools.bio import execution
    from delfin.tools.bio.acceptance import main

    plan, _ = settings_reference
    source = tmp_path / "plan.json"
    source.write_text(json.dumps({"plan": plan}))
    target = tmp_path / "identities.json"
    monkeypatch.setattr(
        execution, "execute_plan", lambda *a, **k: pytest.fail("snapshot executed plan")
    )
    assert main(["--plan", str(source), "--snapshot", "--output", str(target)]) == 0
    saved = json.loads(target.read_text())
    assert saved["schema_version"] == 2
    assert "checks" not in saved
    assert "source" not in saved
    with pytest.raises(FileExistsError):
        main(["--plan", str(source), "--snapshot", "--output", str(target)])


def test_v1_reports_limited_input_coverage(reference_case):
    assert (
        assess(manifest(), reference_case[1])["input_coverage"]
        == "top_level_files_only"
    )


@pytest.mark.parametrize("native_status", ["running", "success"])
def test_exception_preserves_the_persisted_native_journal(
    reference_case, tmp_path, monkeypatch, native_status
):
    import json

    from delfin.tools.bio import execution
    from delfin.tools.bio.artifacts import write_json

    plan, ref = reference_case
    native = {**manifest(), "status": native_status, "signature": "native-evidence"}

    def execute(_plan, directory, **kwargs):
        directory.mkdir()
        write_json(directory / "run.json", native)
        raise OSError("failure after checkpoint publication")

    monkeypatch.setattr(execution, "execute_plan", execute)
    output = tmp_path / "interrupted"
    report = run_reference(plan, ref, output)
    assert report["status"] == "failed"
    assert "failure after checkpoint publication" in report["execution_error"]
    recorded = json.loads((output / "execution.json").read_text())
    assert recorded == native
    assert json.loads((output / "run/run.json").read_text()) == native


def test_invalid_native_journal_is_reported_without_hiding_exception(
    reference_case, tmp_path, monkeypatch
):
    from delfin.tools.bio import execution

    plan, ref = reference_case

    def execute(_plan, directory, **kwargs):
        directory.mkdir()
        (directory / "run.json").write_text("{incomplete")
        raise OSError("native run interrupted")

    monkeypatch.setattr(execution, "execute_plan", execute)
    output = tmp_path / "broken-journal"
    report = run_reference(plan, ref, output)
    assert report["status"] == "failed"
    assert "native run interrupted" in report["execution_error"]
    assert "journal_error" in report
    assert (output / "run/run.json").read_text() == "{incomplete"


def test_out_of_range_numeric_observable_fails_without_losing_report(reference_case):
    assert assess(manifest(10**400), reference_case[1])["status"] == "failed"


def test_relative_tolerance_uses_reference_scale_and_defaults_to_zero(reference_case):
    plan, ref = reference_case
    check = ref['checks'][0]
    check.update(expected=100, atol=1)
    assert assess(manifest(102), ref)['status'] == 'failed'
    check['rtol'] = 0.02
    validate_reference(ref, plan)
    assert assess(manifest(103), ref)['status'] == 'passed'
    assert assess(manifest(103.01), ref)['status'] == 'failed'
    check.update(expected=0, atol=0.1, rtol=100)
    assert assess(manifest(0.11), ref)['status'] == 'failed'


@pytest.mark.parametrize('rtol', [-1, True, float('nan'), float('inf'), '0.1'])
def test_invalid_relative_tolerance_is_rejected(reference_case, rtol):
    plan, ref = reference_case
    ref['checks'][0]['rtol'] = rtol
    with pytest.raises(ValueError, match='tolerance'):
        validate_reference(ref, plan)


def test_overflowing_relative_tolerance_cannot_pass(reference_case):
    plan, ref = reference_case
    ref['checks'][0].update(expected=1e308, rtol=1e308)
    validate_reference(ref, plan)
    report = assess(manifest(-1e308), ref)
    assert report['status'] == 'failed'
    assert 'overflow' in report['checks'][0]['error']
