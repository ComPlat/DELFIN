"""Resource isolation, solver policy, scientific identity and numerical parity."""

import copy
import json
import os
import subprocess
import sys
import threading
import time
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest
from conftest import child_env

from delfin.xcfit.schema import (
    Candidate,
    Settings,
    read_json,
    structure_digest,
    validate_dataset,
)

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "xcfit"


@pytest.fixture(autouse=True)
def isolated_state(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    monkeypatch.setenv("DELFIN_RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("DELFIN_CALC_DIR", str(tmp_path / "calc"))


@pytest.mark.parametrize(
    "settings",
    [
        {"workers": 0},
        {"threads": True},
        {"memory_mb": 0},
        {"solver": "magic"},
        {"fallback": "diis"},
        {"repeats": 21},
        {"warmup_runs": -1},
        {"damping": 1},
        {"level_shift": -1},
        {"density_fit": "yes"},
        {"auxbasis": "def2-universal-jkfit"},
        {"backend": "gpu", "workers": 2},
    ],
)
def test_invalid_execution_settings_fail(settings):
    with pytest.raises(ValueError):
        Settings(**settings)


def test_renamed_rotated_and_permuted_structures_cannot_cross_splits():
    data = read_json(EXAMPLES / "smoke.json")
    original = data["species"]["h2_a"]
    other = copy.deepcopy(original)
    other["atoms"] = [
        [a[0], a[3] + 4, a[1] - 3, a[2] + 2] for a in reversed(other["atoms"])
    ]
    assert structure_digest(original) == structure_digest(other)
    data["species"]["renamed"] = other
    data["reactions"].append(
        {
            "id": "leak",
            "subset": "heldout",
            "split": "test",
            "stoichiometry": {"renamed": 1},
            "reference_kcal_mol": 0,
        }
    )
    with pytest.raises(ValueError, match="Structure.*leaks"):
        validate_dataset(data)
    other["atoms"][0][1] += 0.1
    original["group"] = other["group"] = "hydrogen-family"
    with pytest.raises(ValueError, match="Chemical group"):
        validate_dataset(data)


def test_family_contract_and_capability_rejection(monkeypatch):
    from delfin.xcfit.families import (
        capabilities,
        get_family,
        registry,
        validate_execution,
    )

    pbe = get_family("pbe_x")
    assert pbe.derivative_order == 2
    assert (
        capabilities(Candidate("pbe", "pbe_x"))["expression_cost"]["exact_exchange"]
        is False
    )
    species = read_json(EXAMPLES / "smoke.json")["species"]["h2_a"]
    with pytest.raises(ValueError, match="gpu"):
        validate_execution(
            Candidate("pbe", "pbe_x"), Settings(backend="gpu"), [species]
        )
    with pytest.raises(ValueError, match="spin"):
        validate_execution(
            Candidate("pbe", "pbe_x"), Settings(), [{**species, "spin": 2}]
        )
    # A reviewed module can supply another family without editing Candidate.
    plugin = replace(
        pbe,
        name="reviewed_plugin",
        derivative_order=1,
        validate=lambda p: {"weight": float(p["weight"])},
        parameter_names=("weight",),
    )
    monkeypatch.setitem(registry(), "reviewed_plugin", plugin)
    candidate = Candidate.parse(
        {
            "schema_version": 1,
            "name": "trial",
            "family": "reviewed_plugin",
            "parameters": {"weight": 0.25},
        }
    )
    assert Candidate.parse(candidate.record()) == candidate
    with pytest.raises(ValueError, match="second XC derivatives"):
        validate_execution(candidate, Settings(fallback="newton"), [species])


def test_solver_fallback_retains_both_attempts_and_initial_density(monkeypatch):
    from delfin.xcfit import engine
    from delfin.xcfit.timing import Timings

    seen = []

    class MF:
        mo_coeff = object()

        def kernel(self, dm0=None):
            seen.append(dm0)
            self.converged = len(seen) == 2
            self.callback({"e_tot": -1, "norm_gorb": 0.01})
            return -1

        def make_rdm1(self):
            return "previous-density"

    monkeypatch.setattr(engine, "_mean_field", lambda *a: MF())
    monkeypatch.setattr(engine, "_solver", lambda mf, *a: mf)
    monkeypatch.setattr(Timings, "attach", lambda *a: None)
    energy, _, attempts, _ = engine.solve(
        None, Candidate("pbe", "libxc"), Settings(fallback="newton"), Timings()
    )
    assert energy == -1 and seen == [None, "previous-density"]
    assert [a["solver"] for a in attempts] == ["diis", "newton"]
    assert [a["converged"] for a in attempts] == [False, True]


def test_unconverged_solver_keeps_diagnostics(monkeypatch):
    from delfin.xcfit import engine
    from delfin.xcfit.parallel import evaluate_safe
    from delfin.xcfit.timing import Timings

    class MF:
        converged = False
        mo_coeff = None

        def kernel(self, **kw):
            self.callback({"e_tot": -1})
            return -1

    monkeypatch.setattr(engine, "_mean_field", lambda *a: MF())
    monkeypatch.setattr(engine, "_solver", lambda mf, *a: mf)
    monkeypatch.setattr(Timings, "attach", lambda *a: None)

    def failure(*args):
        return engine.solve(None, Candidate("p", "libxc"), Settings(), Timings())

    result = evaluate_safe({}, None, None, evaluator=failure)
    assert result["status"] == "failed"
    assert result["diagnostics"]["attempts"][0]["converged"] is False


def test_timeout_terminates_descendants(tmp_path):
    from delfin.xcfit.process import run_child

    pidfile = tmp_path / "pid"
    program = "import subprocess,sys,time,pathlib; p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']); pathlib.Path(sys.argv[1]).write_text(str(p.pid)); time.sleep(60)"
    with pytest.raises(subprocess.TimeoutExpired):
        run_child(
            [sys.executable, "-c", program, str(pidfile)],
            env=child_env(tmp_path),
            timeout=1,
            memory_mb=1024,
            workers=1,
            threads=1,
        )
    pid = int(pidfile.read_text())
    # A killed orphan can briefly remain a zombie awaiting init's reap.
    import psutil

    deadline = time.monotonic() + 2
    while True:
        try:
            if psutil.Process(pid).status() == psutil.STATUS_ZOMBIE:
                break
        except psutil.NoSuchProcess:
            break  # init can reap between the existence and status checks
        assert time.monotonic() < deadline, "descendant survived process-group timeout"
        time.sleep(0.01)


def test_native_guard_enforces_memory_budget(tmp_path, monkeypatch):
    from delfin.xcfit.process import ResourceExceeded, run_child

    # The guard runs in the parent; capture its audit event rather than writing
    # operator history when this file runs with --noconftest in numerical CI.
    breaches = []
    monkeypatch.setattr(
        "delfin.agent.process_budget.record_breach",
        lambda breach, **kwargs: breaches.append(breach),
    )

    with pytest.raises(ResourceExceeded):
        run_child(
            [
                sys.executable,
                "-c",
                "import time; x=bytearray(96*1024*1024); time.sleep(10)",
            ],
            env=child_env(tmp_path),
            timeout=5,
            memory_mb=48,
            workers=1,
            threads=1,
        )

    assert breaches and breaches[0].limit == "max_rss_mb"


def _requests(tmp_path, count=3, memory_mb=100, workers=1):
    from delfin.xcfit.artifacts import write_report
    from delfin.xcfit.trials import prepare_request

    paths = []
    for i in range(count):
        request = prepare_request(
            read_json(EXAMPLES / "smoke.json"),
            Candidate("pbe", "libxc"),
            Settings(memory_mb=memory_mb, workers=workers),
            study_id="batch",
            proposal_id=str(i),
            hypothesis="baseline",
        )
        path = tmp_path / f"r{i}.json"
        write_report(path, request)
        paths.append(str(path))
    return paths


def test_batch_admission_enforces_memory_and_cpu_and_keeps_failures(
    tmp_path, monkeypatch
):
    from delfin.xcfit.batch import run_batch

    active, peak, ids = 0, 0, set()
    lock = threading.Lock()
    barrier = threading.Barrier(2)

    def application(name, **kwargs):
        nonlocal active, peak
        assert name == "xc_development_trial"
        with lock:
            assert not ids.intersection(kwargs["cpu_ids"])
            ids.update(kwargs["cpu_ids"])
            active += 1
            peak = max(active, peak)
        request = read_json(kwargs["request"])
        if request["proposal_id"] != "2":
            barrier.wait(timeout=3)
        with lock:
            active -= 1
            ids.difference_update(kwargs["cpu_ids"])
        return SimpleNamespace(ok=request["proposal_id"] != "1", outputs={}, error=None)

    monkeypatch.setattr("delfin.tools.platform.run_application", application)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {0, 1, 2, 3})
    report = run_batch(
        _requests(tmp_path), tmp_path / "batch", cores=4, memory_mb=200, max_parallel=4
    )
    assert peak == 2  # memory, not cores, is binding
    assert report["status"] == "failed" and len(report["results"]) == 3
    assert len(list((tmp_path / "batch").glob("result-*.json"))) == 3


def test_oversized_batch_fails_before_launch(tmp_path, monkeypatch):
    from delfin.xcfit.batch import run_batch

    monkeypatch.setattr(
        "delfin.tools.platform.run_application",
        lambda *a, **kw: pytest.fail("must not launch"),
    )
    with pytest.raises(ValueError, match="allocation"):
        run_batch(_requests(tmp_path), tmp_path / "batch", cores=1, memory_mb=50)
    assert not (tmp_path / "batch").exists()


def test_native_batch_workflow_executes(tmp_path, monkeypatch):
    from delfin.tools import describe
    from delfin.tools.platform import run_application

    describe("xc_evaluate")
    from delfin.xcfit.artifacts import write_report

    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))

    def worker(command, **kw):
        write_report(command[-1], {"status": "complete", "metrics": {}, "cost": {}})
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr("delfin.tools.adapters.xc_evaluate._run_child", worker)
    manifest = tmp_path / "requests.json"
    manifest.write_text(json.dumps(_requests(tmp_path, count=1)))
    result = run_application(
        "xc_development_batch",
        requests=str(manifest),
        memory_mb=100,
        cores=1,
        work_dir=tmp_path / "pipeline",
    )
    assert result.ok, result.error
    assert result.outputs["batch"]["status"] == "complete"


def test_second_derivatives_match_libxc_and_finite_differences():
    np = pytest.importorskip("numpy")
    pytest.importorskip("jax")
    libxc = pytest.importorskip("pyscf.dft.libxc")
    from delfin.xcfit.functionals import callback, pbe_exchange

    rho = np.array([0.01, 0.1, 1.0])
    sigma = np.array([0.001, 0.01, 0.1])
    descriptors = np.array([rho, np.sqrt(sigma), np.zeros(3), np.zeros(3)])
    exc, vxc, fxc, _ = callback(Candidate("pbe", "pbe_x"))(None, descriptors, deriv=2)
    reference = libxc.eval_xc("PBE", descriptors, deriv=2)
    np.testing.assert_allclose(exc, reference[0], rtol=1e-10)
    for value, expected in zip(fxc, reference[2][:3], strict=True):
        np.testing.assert_allclose(value, expected, rtol=1e-8, atol=1e-9)
    first = pbe_exchange(Candidate.mu, Candidate.kappa)
    second = pbe_exchange(Candidate.mu, Candidate.kappa, order=2)(rho, sigma)
    for axis, outputs in ((0, (3, 4)), (1, (4, 5))):
        plus, minus = [rho.copy(), sigma.copy()], [rho.copy(), sigma.copy()]
        step = plus[axis] * 1e-5
        plus[axis] += step
        minus[axis] -= step
        for component, output in enumerate(outputs, 1):
            numerical = (first(*plus)[component] - first(*minus)[component]) / (
                2 * step
            )
            np.testing.assert_allclose(second[output], numerical, rtol=1e-6, atol=1e-7)


def test_real_newton_density_fitting_and_repeat_timings():
    pytest.importorskip("pyscf")
    pytest.importorskip("jax")
    from delfin.xcfit.engine import evaluate_species

    species = read_json(EXAMPLES / "smoke.json")["species"]["h2_a"]
    settings = Settings(
        basis="sto-3g",
        grid_level=1,
        solver="newton",
        density_fit=True,
        stability=True,
        warmup_runs=1,
        repeats=2,
    )
    baseline = evaluate_species(species, Candidate("pbe", "libxc"), settings)
    custom = evaluate_species(species, Candidate("pbe", "pbe_x"), settings)
    assert custom["energy_hartree"] == pytest.approx(
        baseline["energy_hartree"], abs=1e-8
    )
    assert custom["internal_stable"] is True
    assert len(custom["warmups"]) == 1 and len(custom["samples"]) == 2
    assert custom["samples"][0]["timing"]["seconds"]["xc"] > 0
    assert custom["samples"][0]["timing"]["seconds"]["scf"] > 0


def test_real_parallel_species_equal_serial():
    pytest.importorskip("pyscf")
    from delfin.xcfit.runner import run

    dataset = read_json(EXAMPLES / "smoke.json")
    settings = Settings(basis="sto-3g", grid_level=1)
    serial = run(dataset, Candidate("pbe", "libxc"), settings)
    parallel = run(dataset, Candidate("pbe", "libxc"), replace(settings, workers=2))
    assert parallel["status"] == "complete"
    for key in serial["species"]:
        assert serial["species"][key]["energy_hartree"] == pytest.approx(
            parallel["species"][key]["energy_hartree"], abs=1e-10
        )
    assert list(parallel["species"]) == sorted(parallel["species"])


def test_gpu_batch_reserves_device_indices_exclusively(tmp_path, monkeypatch):
    from delfin.xcfit.batch import run_batch

    paths = _requests(tmp_path)
    for i, path in enumerate(paths):
        request = read_json(path)
        request["settings"].update(backend="gpu", gpu_device=0 if i < 2 else 1)
        Path(path).write_text(json.dumps(request))
    active = set()
    lock = threading.Lock()
    barrier = threading.Barrier(2)

    def application(name, **kwargs):
        request = read_json(kwargs["request"])
        gpu = request["settings"]["gpu_device"]
        with lock:
            assert gpu not in active
            active.add(gpu)
        if request["proposal_id"] != "1":
            barrier.wait(timeout=3)
        with lock:
            active.remove(gpu)
        return SimpleNamespace(ok=True, outputs={}, error=None)

    monkeypatch.setattr("delfin.tools.platform.run_application", application)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {0, 1, 2, 3})
    report = run_batch(paths, tmp_path / "batch", cores=4, memory_mb=400)
    assert report["status"] == "complete"


def test_solver_exception_preserves_iteration_history(monkeypatch):
    from delfin.xcfit import engine
    from delfin.xcfit.timing import Timings

    class MF:
        def kernel(self, **kw):
            self.callback({"e_tot": -1})
            raise ArithmeticError("invalid matrix")

    monkeypatch.setattr(engine, "_mean_field", lambda *a: MF())
    monkeypatch.setattr(engine, "_solver", lambda mf, *a: mf)
    monkeypatch.setattr(Timings, "attach", lambda *a: None)
    with pytest.raises(engine.EvaluationFailure) as error:
        engine.solve(None, Candidate("pbe", "libxc"), Settings(), Timings())
    assert error.value.diagnostics["attempts"][0]["history"][0]["e_tot"] == -1
    assert "ArithmeticError" in error.value.diagnostics["attempts"][0]["error"]


def test_batch_progress_is_visible_before_execution_and_preserves_failures(tmp_path, monkeypatch):
    from delfin.xcfit.batch import run_batch

    output = tmp_path / 'batch'

    def application(name, **kwargs):
        events = [read_json(p) for p in sorted((output / 'progress').glob('*.json'))]
        assert events[0]['event'] == 'queued'
        assert len(events[0]['trials']) == 2
        assert events[-1]['event'] == 'started'
        assert events[-1]['cpu_ids'] == kwargs['cpu_ids']
        assert not (output / 'batch.json').exists()
        if read_json(kwargs['request'])['proposal_id'] == '1':
            raise RuntimeError('engine unavailable')
        return SimpleNamespace(ok=True, outputs={}, error=None)

    monkeypatch.setattr('delfin.tools.platform.run_application', application)
    monkeypatch.setattr(os, 'sched_getaffinity', lambda pid: {0})
    report = run_batch(_requests(tmp_path, count=2), output,
                       cores=1, memory_mb=200, max_parallel=1)
    events = [read_json(p) for p in sorted((output / 'progress').glob('*.json'))]
    assert [r['event'] for r in events] == ['queued', 'started', 'succeeded', 'started', 'failed']
    assert [r['sequence'] for r in events] == list(range(5))
    assert events[2]['trial_id'] == report['results'][0]['trial_id']
    assert events[4]['trial_id'] == report['results'][1]['trial_id']
    assert report['status'] == 'failed'
    assert read_json(output / 'result-001.json')['error'] == 'engine unavailable'
