"""Evaluation, failure accounting and provenance; no automated model selection."""

from __future__ import annotations

import math
import platform
import time
from dataclasses import asdict
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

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
        prediction = (
            math.fsum(
                coeff * results[key]["energy_hartree"]
                for key, coeff in reaction["stoichiometry"].items()
            )
            * HARTREE_TO_KCAL_MOL
        )
        error = prediction - reaction["reference_kcal_mol"]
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
        subsets = sorted({row["subset"] for row in rows})
        metrics = {
            "mae_kcal_mol": math.fsum(abs(r["error_kcal_mol"]) for r in rows)
            / len(rows),
            "max_abs_error_kcal_mol": max(abs(r["error_kcal_mol"]) for r in rows),
            "subset_mae_kcal_mol": {
                subset: math.fsum(
                    abs(r["error_kcal_mol"]) for r in rows if r["subset"] == subset
                )
                / sum(r["subset"] == subset for r in rows)
                for subset in subsets
            },
        }
    return rows, metrics


def run(
    dataset, candidate, settings, split="validation", final_test=False, evaluator=None
):
    validate_dataset(dataset)
    Candidate.parse(candidate.record())
    if split not in ("train", "validation", "test"):
        raise ValueError("Unknown split")
    if split == "test" and not final_test:
        raise ValueError("Test split requires explicit final_test=True / --final-test")
    reactions = [r for r in dataset["reactions"] if r["split"] == split]
    if not reactions:
        raise ValueError(f"No reactions in split {split}")
    if evaluator is None:
        from .engine import evaluate_species

        evaluator = evaluate_species
    needed = sorted({key for r in reactions for key in r["stoichiometry"]})
    results = {}
    start = time.perf_counter()
    for key in needed:
        species_start = time.perf_counter()
        try:
            result = evaluator(dataset["species"][key], candidate, settings)
            if result.get("status") != "ok" or not math.isfinite(
                result["energy_hartree"]
            ):
                raise ValueError("Evaluator returned an invalid energy result")
            results[key] = result
        except Exception as exc:
            results[key] = {
                "status": "failed",
                "error": f"{type(exc).__name__}: {exc}",
                "wall_seconds": time.perf_counter() - species_start,
            }
    rows, metrics = score(reactions, results)
    packages = {}
    for name in ("delfin-complat", "numpy", "scipy", "pyscf", "jax", "jaxlib"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = None
    implementation = digest(
        {p.name: p.read_text() for p in sorted(Path(__file__).parent.glob("*.py"))}
    )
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
        "dataset_name": dataset["name"],
        "dataset_source": dataset["source"],
        "status": "complete" if metrics is not None else "failed",
        "species": results,
        "reactions": rows,
        "metrics": metrics,
        "cost": {
            "wall_seconds": time.perf_counter() - start,
            "species_requested": len(needed),
            "species_failed": sum(r["status"] != "ok" for r in results.values()),
            "timing_scope": "CPU, setup and JAX compilation included; frozen includes reference SCF",
        },
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "processor": platform.processor(),
            "packages": packages,
        },
        "limitations": [
            "No dispersion correction",
            "No WTMAD-2 claim",
            "No GPU backend",
            "Frozen-density results do not establish self-consistent accuracy",
        ],
    }
