"""Explicit reference acceptance for native Bio plans.

A supplied, independently curated reference is required. Passing checks only
establishes agreement for those observables and that input/runtime combination.
No external engines are launched by importing this module or collecting tests.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
from pathlib import Path


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def validate_reference(reference, plan):
    required = {
        "schema_version",
        "source",
        "revision",
        "plan_sha256",
        "inputs_sha256",
        "checks",
    }
    if not isinstance(reference, dict) or set(reference) != required:
        raise ValueError("invalid reference fields")
    if type(reference["schema_version"]) is not int or reference["schema_version"] != 1:
        raise ValueError("unsupported reference schema")
    for key in ("source", "revision"):
        if not isinstance(reference[key], str) or not reference[key].strip():
            raise ValueError(f"reference {key} required")
    if reference["plan_sha256"] != digest(plan):
        raise ValueError("reference plan identity mismatch")
    inputs = reference["inputs_sha256"]
    if not isinstance(inputs, dict) or not inputs:
        raise ValueError("reference input hashes required")
    if set(inputs) != set(plan["inputs"]):
        raise ValueError("reference must cover every plan input")
    for name, checksum in inputs.items():
        actual = hashlib.sha256(
            Path(plan["inputs"][name]["path"]).read_bytes()
        ).hexdigest()
        if actual != checksum:
            raise ValueError(f"reference input identity mismatch: {name}")
    checks = reference["checks"]
    if not isinstance(checks, list) or not checks:
        raise ValueError("reference checks required")
    nodes = {node["id"] for node in plan["nodes"]}
    seen = set()
    for check in checks:
        if not isinstance(check, dict) or set(check) != {
            "node",
            "path",
            "expected",
            "atol",
            "unit",
        }:
            raise ValueError("invalid reference check")
        path = check["path"]
        if check["node"] not in nodes or not isinstance(path, list) or not path:
            raise ValueError("invalid reference node/path")
        if any(not isinstance(key, str) or not key for key in path):
            raise ValueError("reference paths contain nonempty dictionary keys")
        identity = (check["node"], tuple(path))
        if identity in seen:
            raise ValueError("duplicate reference check")
        seen.add(identity)
        if (
            not finite(check["expected"])
            or not finite(check["atol"])
            or check["atol"] < 0
        ):
            raise ValueError(
                "reference requires finite expectation and nonnegative tolerance"
            )
        if not isinstance(check["unit"], str) or not check["unit"].strip():
            raise ValueError(
                "explicit reference unit required (use dimensionless for counts)"
            )


def assess(manifest, reference):
    """Assess numeric observables in adapter data, never drop failed checks."""
    checks = []
    for check in reference["checks"]:
        actual = None
        try:
            rows = [r for r in manifest.get("steps", []) if r["id"] == check["node"]]
            row = rows[-1]
            if row["status"] != "success":
                raise ValueError("reference node failed")
            actual = row["data"]
            for key in check["path"]:
                actual = actual[key]
            if not finite(actual):
                raise ValueError("observable must be finite numeric data")
            passed = abs(actual - check["expected"]) <= check["atol"]
            error = None if passed else "outside reference tolerance"
        except (KeyError, IndexError, TypeError, ValueError) as exc:
            actual, passed, error = None, False, str(exc)
        checks.append({**check, "actual": actual, "passed": passed, "error": error})
    passed = (
        manifest.get("status") == "success"
        and manifest.get("execution_performed") is True
        and bool(checks)
        and all(c["passed"] for c in checks)
    )
    return {
        "schema_version": 1,
        "status": "passed" if passed else "failed",
        "reference_sha256": digest(reference),
        "source": reference["source"],
        "revision": reference["revision"],
        "checks": checks,
        "run_signature": manifest.get("signature"),
        "scope": "Only the declared observables, reference inputs and recorded runtime; not general scientific validation",
    }


def run_reference(plan, reference, output, *, cores=1):
    from .execution import execute_plan

    validate_reference(reference, plan)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    try:
        manifest = execute_plan(plan, output / "run", cores=cores)
        validate_reference(reference, plan)
    except Exception as exc:
        manifest = {
            "status": "failed",
            "execution_performed": False,
            "error": f"{type(exc).__name__}: {exc}",
            "steps": [],
        }
    report = assess(manifest, reference)
    report["environment"] = {
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
    # Persist the complete source protocol and native execution result, including
    # blocked preflight, so failure cannot masquerade as an absent run.
    for name, value in (
        ("reference", reference),
        ("plan", plan),
        ("execution", manifest),
        ("acceptance", report),
    ):
        (output / f"{name}.json").write_text(
            json.dumps(value, indent=2, allow_nan=False)
        )
    return report


def main(argv=None):
    from .artifacts import read_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args(argv)
    document = read_json(args.plan)
    report = run_reference(
        document.get("plan", document),
        read_json(args.reference),
        args.output,
        cores=args.cores,
    )
    print(json.dumps(report, indent=2))
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
