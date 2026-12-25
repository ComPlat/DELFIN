"""Versioned weighted benchmark metrics, independent of optional QC engines.

Normalizers come from a curated, frozen reference collection, never from the
candidate predictions or the subset of successfully converged calculations.
"""

import math

from .schema import digest, fields, label, number, version


def validate_benchmark(spec, reactions):
    fields(spec, ("schema_version", "source", "revision", "scale_kcal_mol", "subsets"))
    version(spec)
    label(spec["source"], "benchmark source")
    label(spec["revision"], "benchmark revision")
    number(spec["scale_kcal_mol"], "benchmark scale", positive=True)
    subsets = spec["subsets"]
    if not isinstance(subsets, dict) or not subsets:
        raise ValueError("benchmark subsets must be a nonempty mapping")
    for name, normalizer in subsets.items():
        label(name, "benchmark subset")
        number(normalizer, "mean absolute reference energy", positive=True)
    if not {r["subset"] for r in reactions} <= subsets.keys():
        raise ValueError("Missing benchmark subset normalizer")
    return spec


def weighted_metrics(rows, spec):
    """WTMAD-2 formula over the selected reactions; not a full-suite claim."""
    validate_benchmark(spec, rows)
    if not rows:
        raise ValueError("Cannot score an empty benchmark")
    if len({r["id"] for r in rows}) != len(rows):
        raise ValueError("Duplicate benchmark reaction")
    if any(r["status"] != "ok" for r in rows):
        return None
    errors = [number(r["error_kcal_mol"], "reaction error") for r in rows]
    scale = spec["scale_kcal_mol"]
    value = math.fsum(
        abs(error) * scale / spec["subsets"][row["subset"]]
        for row, error in zip(rows, errors, strict=True)
    ) / len(rows)
    if not math.isfinite(value):
        raise ValueError("Weighted benchmark metric overflow")
    return {
        "selected_wtmad2_kcal_mol": value,
        "benchmark_sha256": digest(spec),
        "source": spec["source"],
        "revision": spec["revision"],
        "scale_kcal_mol": scale,
        "reaction_count": len(rows),
        "subset_counts": {
            s: sum(r["subset"] == s for r in rows)
            for s in sorted({r["subset"] for r in rows})
        },
        "scope": "Selected reactions only; no full GMTKN55 coverage claim",
    }
