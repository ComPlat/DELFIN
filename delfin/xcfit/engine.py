"""Bounded SCF strategies and repeatable CPU/GPU measurements using PySCF."""

from __future__ import annotations

import math
import statistics
import time
from contextlib import nullcontext

from .families import get_family, validate_execution
from .schema import Candidate
from .timing import Timings


class EvaluationFailure(RuntimeError):
    def __init__(self, message, diagnostics):
        super().__init__(message)
        self.diagnostics = diagnostics


def _mean_field(mol, candidate, settings):
    from pyscf import dft

    if settings.backend == "gpu":
        from gpu4pyscf.dft import rks, uks

        mf = uks.UKS(mol) if mol.spin else rks.RKS(mol)
    else:
        mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
    if candidate.family == "libxc":
        mf.xc = candidate.xc
    else:
        family = get_family(candidate.family)
        mf.define_xc_(family.callback(candidate), xctype=family.xctype)
    if settings.density_fit:
        mf = mf.density_fit(auxbasis=settings.auxbasis)
    mf.grids.level = settings.grid_level
    mf.conv_tol = settings.conv_tol
    mf.conv_tol_grad = settings.conv_tol_grad
    mf.max_cycle = settings.max_cycle
    mf.init_guess = settings.init_guess
    mf.damp = settings.damping
    mf.level_shift = settings.level_shift
    # Leave room for interpreter/JAX and the parent; RSS guard enforces the
    # total, whereas PySCF's max_memory is a working-memory hint only.
    mf.max_memory = max(1, settings.memory_mb * 0.7 / settings.workers)
    if getattr(mf, "with_df", None) is not None:
        mf.with_df.max_memory = mf.max_memory
    return mf


def _solver(mf, name, candidate):
    if name == "newton":
        if candidate.family == "libxc":
            from pyscf.dft import libxc

            if not libxc.test_deriv_order(candidate.xc, 2, raise_error=False):
                raise ValueError("Selected Libxc functional lacks second derivatives")
        return mf.newton()
    if name != "diis":
        from pyscf.scf import diis

        mf.DIIS = diis.EDIIS if name == "ediis" else diis.ADIIS
    return mf


def solve(mol, candidate, settings, timing):
    """At most two attempts; no silent change of tolerances or functional."""
    attempts, dm = [], None
    strategies = [settings.solver]
    if settings.fallback != "none":
        strategies.append(settings.fallback)
    for strategy in strategies:
        mf = _mean_field(mol, candidate, settings)
        timing.attach(mf)
        mf = _solver(mf, strategy, candidate)
        history = []

        def observe(env):
            row = {"iteration": len(history) + 1}
            for key in ("e_tot", "norm_gorb", "norm_ddm"):
                value = env.get(key)
                if value is not None:
                    value = float(value)
                    row[key] = value if math.isfinite(value) else None
            history.append(row)

        mf.callback = observe
        try:
            with timing.measure("scf"):
                energy = float(mf.kernel(dm0=dm))
        except Exception as exc:
            attempts.append(
                {
                    "solver": strategy,
                    "converged": False,
                    "cycles": len(history),
                    "history": history,
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
            raise EvaluationFailure(
                "SCF execution failed",
                {"attempts": attempts, "timing": timing.record()},
            ) from exc
        attempt = {
            "solver": strategy,
            "converged": bool(mf.converged),
            "cycles": len(history),
            "history": history,
            "energy_hartree": energy if math.isfinite(energy) else None,
        }
        attempts.append(attempt)
        if mf.converged and math.isfinite(energy):
            stable = None
            if settings.stability:
                with timing.measure("stability"):
                    _, _, stable, _ = mf.stability(
                        internal=True, external=False, return_status=True
                    )
                stable = bool(stable)
                if not stable:
                    raise EvaluationFailure(
                        "SCF solution is internally unstable",
                        {"attempts": attempts, "internal_stable": False},
                    )
            return energy, mf, attempts, stable
        if getattr(mf, "mo_coeff", None) is not None:
            dm = mf.make_rdm1()
    raise EvaluationFailure(
        "SCF did not converge within the fixed solver policy",
        {"attempts": attempts, "timing": timing.record()},
    )


def _sample(mol, candidate, settings):
    timing = Timings(settings.backend)
    start = time.perf_counter()
    reference_seconds = 0.0
    if settings.mode == "scf":
        energy, mf, attempts, stable = solve(mol, candidate, settings, timing)
        converged = True
    else:
        before = time.perf_counter()
        _, reference, attempts, stable = solve(
            mol,
            Candidate("reference", "libxc", settings.reference_xc),
            settings,
            timing,
        )
        reference_seconds = time.perf_counter() - before
        mf = _mean_field(mol, candidate, settings)
        timing.attach(mf)
        with timing.measure("frozen_energy"):
            energy = float(mf.energy_tot(dm=reference.make_rdm1()))
        converged = None
    if not math.isfinite(energy):
        raise EvaluationFailure("Nonfinite total energy", {"attempts": attempts})
    return {
        "energy_hartree": energy,
        "candidate_scf_converged": converged,
        "internal_stable": stable,
        "internal_stability_for": "candidate"
        if settings.mode == "scf"
        else "reference",
        "attempts": attempts,
        "scf_cycles": sum(a["cycles"] for a in attempts),
        "scf_cycles_for": "candidate" if settings.mode == "scf" else "reference",
        "wall_seconds": time.perf_counter() - start,
        "reference_seconds": reference_seconds,
        "timing": timing.record(),
    }


def evaluate_species(species, candidate, settings):
    validate_execution(candidate, settings, [species])
    start = time.perf_counter()
    from pyscf import gto, lib
    from pyscf.dft import libxc

    context = nullcontext()
    if settings.backend == "gpu":
        import cupy

        context = cupy.cuda.Device(settings.gpu_device)
    previous_threads = lib.num_threads()
    try:
        lib.num_threads(settings.threads)
        with context:
            backend_info = {
                "backend": settings.backend,
                "libxc_version": libxc.__version__,
            }
            if settings.backend == "gpu":
                properties = cupy.cuda.runtime.getDeviceProperties(settings.gpu_device)
                name = properties["name"]
                backend_info.update(
                    device=settings.gpu_device,
                    gpu_name=name.decode() if isinstance(name, bytes) else str(name),
                    vram_bytes=int(properties["totalGlobalMem"]),
                    cuda_runtime=int(cupy.cuda.runtime.runtimeGetVersion()),
                    cuda_driver=int(cupy.cuda.runtime.driverGetVersion()),
                )
            mol = gto.M(
                atom=[(a[0], a[1:]) for a in species["atoms"]],
                unit="Angstrom",
                basis=settings.basis,
                charge=species["charge"],
                spin=species["spin"],
                verbose=0,
            )
            setup_seconds = time.perf_counter() - start
            warmups, samples = [], []
            try:
                for _ in range(settings.warmup_runs):
                    warmups.append(_sample(mol, candidate, settings))
                for _ in range(settings.repeats):
                    samples.append(_sample(mol, candidate, settings))
            except EvaluationFailure as exc:
                raise EvaluationFailure(
                    str(exc),
                    {
                        "completed_warmups": warmups,
                        "completed_samples": samples,
                        "failed_sample": exc.diagnostics,
                    },
                ) from exc
            energies = [s["energy_hartree"] for s in warmups + samples]
            if max(energies) - min(energies) > max(1e-8, 10 * settings.conv_tol):
                raise EvaluationFailure(
                    "Repeated SCF energies disagree",
                    {"warmups": warmups, "samples": samples},
                )
            times = [s["wall_seconds"] for s in samples]
            return {
                **samples[-1],
                "status": "ok",
                "backend_info": backend_info,
                "wall_seconds": time.perf_counter() - start,
                "setup_seconds": setup_seconds,
                "warmups": warmups,
                "samples": samples,
                "timing_summary": {
                    "median_seconds": statistics.median(times),
                    "min_seconds": min(times),
                    "max_seconds": max(times),
                    "repeats": len(times),
                    "warmup_runs": len(warmups),
                    "scope": "Fresh SCF and grids per sample; process/JIT caches may be warm; no density carried between samples",
                },
            }
    finally:
        lib.num_threads(previous_threads)
