"""Evaluation, failure accounting and provenance; no automated model selection."""

from __future__ import annotations

import math
import platform
import time
from dataclasses import asdict
from importlib.metadata import PackageNotFoundError, version

from .schema import HARTREE_TO_KCAL_MOL, Candidate, digest, validate_dataset


def score(reactions, results):
    rows = []
    for reaction in reactions:
        missing = [
            key for key in reaction["stoichiometry"] if results[key]["status"] != "ok"
        ]
        row = {"id": reaction["id"], "subset": reaction["subset"]}
        if missing:
            rows.append({**row, "status": "failed", "failed_species": missing})
            continue
        try:
            prediction = (
                math.fsum(
                    coeff * results[key]["energy_hartree"]
                    for key, coeff in reaction["stoichiometry"].items()
                )
                * HARTREE_TO_KCAL_MOL
            )
            error = prediction - reaction["reference_kcal_mol"]
            if not math.isfinite(prediction) or not math.isfinite(error):
                raise ValueError("Nonfinite reaction energy or error")
        except (ValueError, OverflowError) as exc:
            rows.append(
                {**row, "status": "failed", "error": f"{type(exc).__name__}: {exc}"}
            )
            continue
        rows.append(
            {
                **row,
                "status": "ok",
                "prediction_kcal_mol": prediction,
                "reference_kcal_mol": reaction["reference_kcal_mol"],
                "error_kcal_mol": error,
            }
        )
    complete = all(row["status"] == "ok" for row in rows)
    # Never reward failed calculations by silently dropping difficult reactions.
    metrics = None
    if complete:
        subsets = {}
        for row in rows:
            subsets.setdefault(row["subset"], []).append(row)
        metrics = {
            "mae_kcal_mol": math.fsum(
                abs(r["error_kcal_mol"]) / len(rows) for r in rows
            ),
            "max_abs_error_kcal_mol": max(abs(r["error_kcal_mol"]) for r in rows),
            "subset_mae_kcal_mol": {
                subset: math.fsum(
                    abs(r["error_kcal_mol"]) / len(subset_rows) for r in subset_rows
                )
                for subset, subset_rows in sorted(subsets.items())
            },
        }
    return rows, metrics


def run(
    dataset,
    candidate,
    settings,
    split="validation",
    final_test=False,
    evaluator=None,
    progress=None,
):
    validate_dataset(dataset)
    candidate = Candidate.parse(candidate.record())
    if split not in ("train", "validation", "test"):
        raise ValueError("Unknown split")
    if split == "test" and not final_test:
        raise ValueError("Test split requires explicit final_test=True / --final-test")
    reactions = [r for r in dataset["reactions"] if r["split"] == split]
    if not reactions:
        raise ValueError(f"No reactions in split {split}")
    from .families import capabilities, validate_execution
    from .parallel import evaluate_all

    needed = sorted({key for r in reactions for key in r["stoichiometry"]})
    validate_execution(candidate, settings, [dataset["species"][k] for k in needed])
    start = time.perf_counter()
    results = evaluate_all(
        {k: dataset["species"][k] for k in needed},
        candidate,
        settings,
        evaluator=evaluator,
        progress=progress,
    )
    rows, metrics = score(reactions, results)
    scoring_error = None
    if metrics is not None and "benchmark" in dataset:
        from .benchmark import weighted_metrics

        try:
            metrics["benchmark"] = weighted_metrics(rows, dataset["benchmark"])
        except (ValueError, OverflowError) as exc:
            scoring_error = f"{type(exc).__name__}: {exc}"
            metrics = None
    from .trials import implementation_digest

    implementation = implementation_digest()
    protocol = {
        "implementation_sha256": implementation,
        "candidate": candidate.record(),
        "settings": asdict(settings),
        "dataset_sha256": digest(dataset),
        "split": split,
    }
    return {
        "schema_version": 1,
        "protocol_sha256": digest(protocol),
        **protocol,
        "family_capabilities": capabilities(candidate),
        "dataset_name": dataset["name"],
        "dataset_source": dataset["source"],
        "status": "complete" if metrics is not None else "failed",
        "species": results,
        "reactions": rows,
        "metrics": metrics,
        **({"scoring_error": scoring_error} if scoring_error is not None else {}),
        "cost": {
            "wall_seconds": time.perf_counter() - start,
            "species_requested": len(needed),
            "species_failed": sum(r["status"] != "ok" for r in results.values()),
            "timing_scope": "Trial throughput includes setup, process pool and all warmups/repeats; per-species samples report nested XC/SCF timings",
            "workers": settings.workers,
            "threads_per_worker": settings.threads,
            "requested_memory_mb": settings.memory_mb,
            "species_per_second": len(needed) / max(time.perf_counter() - start, 1e-12),
        },
        "environment": {
            **environment_record(),
            "backend_details": list(
                {
                    digest(r["backend_info"]): r["backend_info"]
                    for r in results.values()
                    if "backend_info" in r
                }.values()
            ),
        },
        "limitations": [
            "No dispersion correction",
            "No full GMTKN55 coverage claim; weighted scores cover selected reactions only",
            "GPU supports Libxc DIIS only; custom JAX families require CPU",
            "Frozen-density results do not establish self-consistent accuracy",
        ],
    }


def environment_record():
    packages = {}
    for name in (
        "delfin-complat",
        "numpy",
        "scipy",
        "pyscf",
        "jax",
        "jaxlib",
        "gpu4pyscf",
        "gpu4pyscf-cuda12x",
        "gpu4pyscf-cuda11x",
        "cupy-cuda12x",
        "cupy-cuda11x",
    ):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = None
    import os

    cpu_model = platform.processor()
    try:
        from pathlib import Path

        cpu_model = next(
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        )
    except (OSError, StopIteration):
        pass
    return {
        "hostname": platform.node(),
        "cpu_model": cpu_model,
        "cpu_affinity": sorted(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity")
        else None,
        "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "processor": platform.processor(),
        "packages": packages,
    }
