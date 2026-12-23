"""Isolated molecule workers inside one DELFIN-allocated trial."""

import multiprocessing
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed


def initialize_worker(threads, workers):
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        os.environ[key] = str(threads)
    os.environ["JAX_ENABLE_X64"] = "true"
    os.environ["JAX_PLATFORMS"] = "cpu"
    if hasattr(os, "sched_getaffinity"):
        allowed = sorted(os.sched_getaffinity(0))
        identity = multiprocessing.current_process()._identity
        rank = (identity[-1] - 1) % workers if identity else 0
        chosen = allowed[rank * threads : (rank + 1) * threads]
        if len(chosen) != threads:
            raise ValueError("Worker allocation exceeds CPU affinity")
        os.sched_setaffinity(0, chosen)


def evaluate_safe(species, candidate, settings, evaluator=None):
    import math

    if evaluator is None:
        from .engine import evaluate_species

        evaluator = evaluate_species
    start = time.perf_counter()
    try:
        result = evaluator(species, candidate, settings)
        if (
            result.get("status") != "ok"
            or isinstance(result.get("energy_hartree"), bool)
            or not math.isfinite(result["energy_hartree"])
        ):
            raise ValueError("Evaluator returned an invalid energy result")
        return result
    except Exception as exc:
        return {
            "status": "failed",
            "error": f"{type(exc).__name__}: {exc}",
            "wall_seconds": time.perf_counter() - start,
            "diagnostics": getattr(exc, "diagnostics", None),
        }


def evaluate_all(species, candidate, settings, evaluator=None, progress=None):
    results = {}

    def accept(key, result):
        results[key] = result
        if progress:
            progress(key, result)

    if settings.workers == 1:
        for key in sorted(species):
            accept(key, evaluate_safe(species[key], candidate, settings, evaluator))
    else:
        if evaluator is not None:
            raise ValueError("Custom in-process evaluators cannot use process workers")
        if hasattr(
            os, "sched_getaffinity"
        ) and settings.workers * settings.threads > len(os.sched_getaffinity(0)):
            raise ValueError("Requested worker threads exceed CPU affinity")
        with ProcessPoolExecutor(
            max_workers=settings.workers,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=initialize_worker,
            initargs=(settings.threads, settings.workers),
        ) as pool:
            futures = {
                pool.submit(evaluate_safe, species[key], candidate, settings): key
                for key in sorted(species)
            }
            for future in as_completed(futures):
                try:
                    result = future.result()
                except Exception as exc:
                    result = {"status": "failed", "error": f"Worker failure: {exc}"}
                accept(futures[future], result)
    return {key: results[key] for key in sorted(results)}
