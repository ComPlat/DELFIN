"""Contracts and numerical acceptance tests for the optional XC draft."""

import copy
import json
import os
from pathlib import Path

import pytest
from conftest import child_env

from delfin.xcfit.__main__ import main
from delfin.xcfit.runner import run
from delfin.xcfit.schema import Candidate, Settings, read_json, validate_dataset

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "xcfit"


@pytest.fixture
def dataset():
    return read_json(EXAMPLES / "smoke.json")


def test_examples_validate_without_optional_engines():
    assert (
        main(
            [
                "--dataset",
                str(EXAMPLES / "smoke.json"),
                "--candidate",
                str(EXAMPLES / "pbe_x.json"),
                "--validate-only",
            ]
        )
        == 0
    )


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1, 0, True])
def test_invalid_parameters_are_rejected(value):
    with pytest.raises(ValueError):
        Candidate.parse(
            {"schema_version": 1, "name": "bad", "family": "pbe_x", "mu": value}
        )


def test_no_arbitrary_code_or_unknown_candidate_fields():
    with pytest.raises(ValueError):
        Candidate.parse(
            {
                "schema_version": 1,
                "name": "bad",
                "family": "pbe_x",
                "expression": "anything",
            }
        )


def test_duplicate_json_keys_rejected(tmp_path):
    path = tmp_path / "duplicate.json"
    path.write_text('{"mu": 0.1, "mu": 0.2}')
    with pytest.raises(ValueError, match="Duplicate"):
        read_json(path)


def test_cross_split_species_rejected(dataset):
    duplicate = copy.deepcopy(dataset["reactions"][0])
    duplicate.update(id="leak", split="test")
    dataset["reactions"].append(duplicate)
    with pytest.raises(ValueError, match="leaks"):
        validate_dataset(dataset)


def test_failed_species_cannot_improve_score(dataset):
    def failure(*args):
        raise RuntimeError("SCF did not converge")

    report = run(dataset, Candidate("pbe", "libxc"), Settings(), evaluator=failure)
    assert report["status"] == "failed"
    assert report["metrics"] is None
    assert report["cost"]["species_failed"] == 2
    assert report["reactions"][0]["status"] == "failed"


def test_test_split_requires_explicit_access_before_evaluation(dataset):
    dataset["reactions"][0]["split"] = "test"
    with pytest.raises(ValueError, match="final_test"):
        run(
            dataset,
            Candidate("pbe", "libxc"),
            Settings(),
            split="test",
            evaluator=lambda *a: pytest.fail("must not run"),
        )


def test_stoichiometry_units_and_protocol_hash(dataset):
    dataset["reactions"][0]["stoichiometry"]["h2_b"] = 2
    dataset["reactions"][0]["reference_kcal_mol"] = 1.0

    def energy(*args):
        return {"status": "ok", "energy_hartree": 0.01}

    candidate = Candidate("pbe", "libxc")
    report = run(dataset, candidate, Settings(), evaluator=energy)
    assert report["reactions"][0]["prediction_kcal_mol"] == pytest.approx(
        6.275094740631
    )
    assert report["metrics"]["mae_kcal_mol"] == pytest.approx(5.275094740631)
    second = run(dataset, candidate, Settings(), evaluator=energy)
    changed = run(dataset, candidate, Settings(grid_level=4), evaluator=energy)
    assert report["protocol_sha256"] == second["protocol_sha256"]
    assert report["protocol_sha256"] != changed["protocol_sha256"]


def test_output_cannot_be_overwritten(tmp_path):
    output = tmp_path / "result.json"
    output.write_text("existing")
    with pytest.raises(SystemExit):
        main(
            [
                "--dataset",
                str(EXAMPLES / "smoke.json"),
                "--candidate",
                str(EXAMPLES / "pbe.json"),
                "--output",
                str(output),
            ]
        )
    assert output.read_text() == "existing"


def test_candidate_round_trip():
    for name in ("pbe.json", "pbe_x.json"):
        candidate = Candidate.parse(read_json(EXAMPLES / name))
        assert Candidate.parse(candidate.record()) == candidate


def test_jax_exchange_matches_libxc_and_finite_differences():
    np = pytest.importorskip("numpy")
    pytest.importorskip("jax")
    libxc = pytest.importorskip("pyscf.dft.libxc")
    from delfin.xcfit.functionals import pbe_exchange

    evaluate = pbe_exchange(Candidate.mu, Candidate.kappa)
    rho = np.array([0.01, 0.1, 1.0, 3.0])
    sigma = np.array([0.0001, 0.01, 0.1, 2.0])
    descriptors = np.array([rho, np.sqrt(sigma), np.zeros(4), np.zeros(4)])
    exc, vxc, _, _ = libxc.eval_xc("GGA_X_PBE", descriptors, deriv=1)
    e, vrho, vsigma = evaluate(rho, sigma)
    np.testing.assert_allclose(e, rho * exc, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(vrho, vxc[0], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(vsigma, vxc[1], rtol=1e-9, atol=1e-11)
    for i, derivative in enumerate((vrho, vsigma)):
        args_plus, args_minus = [rho.copy(), sigma.copy()], [rho.copy(), sigma.copy()]
        step = args_plus[i] * 1e-5
        args_plus[i] += step
        args_minus[i] -= step
        finite_diff = (evaluate(*args_plus)[0] - evaluate(*args_minus)[0]) / (2 * step)
        np.testing.assert_allclose(derivative, finite_diff, rtol=1e-6, atol=1e-9)
    for array in evaluate(np.array([0.0, 1e-20]), np.array([0.0, 1e-10])):
        assert np.all(array == 0)


def test_pyscf_self_consistent_and_frozen_pbe_reproduction(dataset):
    pytest.importorskip("pyscf")
    pytest.importorskip("jax")
    from delfin.xcfit.engine import evaluate_species

    species = dataset["species"]["h2_a"]
    baseline = evaluate_species(
        species, Candidate("pbe", "libxc"), Settings(basis="sto-3g", grid_level=1)
    )
    custom = evaluate_species(
        species, Candidate("jax-pbe", "pbe_x"), Settings(basis="sto-3g", grid_level=1)
    )
    frozen = evaluate_species(
        species,
        Candidate("jax-pbe", "pbe_x"),
        Settings(basis="sto-3g", grid_level=1, mode="frozen"),
    )
    assert custom["energy_hartree"] == pytest.approx(
        baseline["energy_hartree"], abs=1e-8
    )
    assert frozen["energy_hartree"] == pytest.approx(
        baseline["energy_hartree"], abs=1e-8
    )
    assert custom["candidate_scf_converged"] is True
    assert frozen["candidate_scf_converged"] is None
    assert json.dumps(custom, allow_nan=False)


def test_reports_are_complete_and_exclusively_published(tmp_path):
    from delfin.xcfit.artifacts import write_report

    target = tmp_path / "report.json"
    write_report(target, {"status": "complete"})
    with pytest.raises(FileExistsError):
        write_report(target, {"status": "replaced"})
    assert json.loads(target.read_text()) == {"status": "complete"}
    assert list(tmp_path.iterdir()) == [target]


def test_screen_keeps_accuracy_speed_tradeoffs_and_excludes_failure(dataset, tmp_path):
    from delfin.xcfit.screen import pareto_frontier, screen

    def energy(species, candidate, settings):
        return {"status": "ok", "energy_hartree": 0.0}

    summary = screen(
        dataset,
        [Candidate("pbe", "libxc"), Candidate("custom", "pbe_x")],
        Settings(),
        tmp_path / "study",
        evaluator=energy,
    )
    assert summary["status"] == "complete"
    assert len(summary["candidates"]) == 2
    assert (tmp_path / "study" / "summary.json").exists()
    base = read_json(tmp_path / "study" / "candidate-000.json")
    reports = []
    for index, (mae, seconds) in enumerate([(1, 10), (2, 5), (3, 20)]):
        report = copy.deepcopy(base)
        report["protocol_sha256"] = str(index)
        report["metrics"]["mae_kcal_mol"] = mae
        report["cost"]["wall_seconds"] = seconds
        reports.append(report)
    assert pareto_frontier(reports) == ["0", "1"]
    reports[0]["settings"]["grid_level"] = 9
    with pytest.raises(ValueError, match="Cannot compare"):
        pareto_frontier(reports)
    with pytest.raises(ValueError, match="test split"):
        screen(
            dataset,
            [Candidate("pbe", "libxc")],
            Settings(),
            tmp_path / "test",
            split="test",
        )
    assert not (tmp_path / "test").exists()


def test_jax_pbe_has_uniform_limit_and_exchange_scaling():
    np = pytest.importorskip("numpy")
    pytest.importorskip("jax")
    from delfin.xcfit.functionals import pbe_exchange

    exchange = pbe_exchange(Candidate.mu, Candidate.kappa)
    rho = np.array([0.01, 0.1, 1.0])
    sigma = np.array([0.01, 0.2, 0.3])
    lda = -0.75 * (3 / np.pi) ** (1 / 3) * rho ** (4 / 3)
    np.testing.assert_allclose(exchange(rho, np.zeros(3))[0], lda, rtol=1e-12)
    factor = 1.7
    np.testing.assert_allclose(
        exchange(factor**3 * rho, factor**8 * sigma)[0],
        factor**4 * exchange(rho, sigma)[0],
        rtol=1e-12,
    )


def test_real_numerical_trial_through_delphin_application(tmp_path, monkeypatch):
    pytest.importorskip("pyscf")
    pytest.importorskip("jax")
    from delfin.tools.platform import run_application
    from delfin.xcfit.artifacts import write_report
    from delfin.xcfit.trials import prepare_request

    monkeypatch.setattr(os, "environ", child_env(tmp_path))
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    request = prepare_request(
        read_json(EXAMPLES / "smoke.json"),
        Candidate("jax-pbe", "pbe_x"),
        Settings(basis="sto-3g", grid_level=1),
        study_id="native-acceptance",
        proposal_id="pbe-control",
        hypothesis="Native dispatch reproduces the PBE control",
        max_species=2,
        wall_seconds=90,
    )
    path = tmp_path / "request.json"
    write_report(path, request)
    result = run_application(
        "xc_development_trial", request=str(path), cores=1, work_dir=tmp_path / "native"
    )
    assert result.ok, result.pipeline_result
    assert result.outputs["metrics"]["mae_kcal_mol"] < 1e-8
    (report_path,) = (tmp_path / "native").rglob("trial.json")
    report = read_json(report_path)
    assert report["evaluation"]["species"]["h2_a"]["candidate_scf_converged"] is True
    assert report["evaluation"]["species"]["h2_a"]["energy_hartree"] < -1
    assert report["proposal_id"] == "pbe-control"


def test_nonfinite_reaction_cannot_be_a_complete_trial(dataset):
    dataset["reactions"][0]["stoichiometry"] = {"h2_a": 1e308}
    result = run(
        dataset,
        Candidate("pbe", "libxc"),
        Settings(),
        evaluator=lambda *a: {"status": "ok", "energy_hartree": 2.0},
    )
    assert result["status"] == "failed"
    assert result["metrics"] is None
    assert result["reactions"][0]["status"] == "failed"
    json.dumps(result, allow_nan=False)


def test_boolean_energy_is_not_a_valid_evaluator_result(dataset):
    result = run(
        dataset,
        Candidate("pbe", "libxc"),
        Settings(),
        evaluator=lambda *a: {"status": "ok", "energy_hartree": True},
    )
    assert result["status"] == "failed"
    assert result["metrics"] is None
