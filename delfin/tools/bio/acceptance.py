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
    try:
        return type(value) in (int, float) and math.isfinite(value)
    except OverflowError:
        return False


def input_snapshot(plan):
    """Fingerprint declared input files; no installation or engine execution.

    This is identity evidence, not a source of reference observable values.
    Nested assets remain subject to the owning adapter's manifest validation.
    """
    from delfin.tools._registry import get

    from .artifacts import file_hash
    from .execution import BINDINGS, settings_input_records
    from .workflows import validate_plan

    validation = validate_plan(plan)
    if not validation["valid"]:
        raise ValueError("invalid reference plan: " + "; ".join(validation["errors"]))
    settings = {}
    for node in plan["nodes"]:
        binding = BINDINGS.get(node["backend"])
        adapter = get(binding.adapter) if binding else None
        if adapter is None:
            raise ValueError(f"reference node has no executable binding: {node['id']}")
        values = node.get("settings", {})
        declared = {parameter.name for parameter in adapter.contract().params}
        if set(values) - declared or set(values) & set(binding.inputs.values()):
            raise ValueError(
                f"unknown or input-overriding reference settings: {node['id']}"
            )
        records = settings_input_records(adapter, values)
        settings[node["id"]] = {
            name: record["sha256"] for name, record in records.items()
        }
    return {
        "schema_version": 2,
        "plan_sha256": digest(plan),
        "inputs_sha256": {
            name: file_hash(Path(item["path"])) for name, item in plan["inputs"].items()
        },
        "settings_sha256": settings,
    }


def validate_reference(reference, plan):
    required = {
        "schema_version",
        "source",
        "revision",
        "plan_sha256",
        "inputs_sha256",
        "checks",
    }
    if not isinstance(reference, dict):
        raise ValueError("invalid reference fields")
    version = reference.get("schema_version")
    if type(version) is not int or version not in (1, 2):
        raise ValueError("unsupported reference schema")
    if version == 2:
        required.add("settings_sha256")
    if set(reference) != required:
        raise ValueError("invalid reference fields")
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
    from .artifacts import file_hash

    snapshot = input_snapshot(plan) if version == 2 else None
    for name, checksum in inputs.items():
        actual = (
            snapshot["inputs_sha256"][name]
            if snapshot
            else file_hash(Path(plan["inputs"][name]["path"]))
        )
        if actual != checksum:
            raise ValueError(f"reference input identity mismatch: {name}")
    if snapshot and reference["settings_sha256"] != snapshot["settings_sha256"]:
        raise ValueError("reference settings file identity mismatch")
    checks = reference["checks"]
    if not isinstance(checks, list) or not checks:
        raise ValueError("reference checks required")
    nodes = {node["id"] for node in plan["nodes"]}
    seen = set()
    for check in checks:
        if not isinstance(check, dict) or set(check) - {"rtol"} != {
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
            or not finite(check.get("rtol", 0))
            or check.get("rtol", 0) < 0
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
            tolerance = check["atol"] + check.get("rtol", 0) * abs(check["expected"])
            if not finite(tolerance):
                raise ValueError("reference tolerance overflow")
            passed = abs(actual - check["expected"]) <= tolerance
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
        "input_coverage": "declared_files_and_settings"
        if reference["schema_version"] == 2
        else "top_level_files_only",
        "scope": "Only the declared observables, reference inputs and recorded runtime; not general scientific validation",
    }


def run_reference(plan, reference, output, *, cores=1):
    from .artifacts import read_json, write_json
    from .execution import execute_plan

    validate_reference(reference, plan)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "reference.json", reference)
    write_json(output / "plan.json", plan)
    reference_error = None
    execution_error = None
    journal_error = None
    try:
        manifest = execute_plan(plan, output / "run", cores=cores)
    except Exception as exc:
        execution_error = f"{type(exc).__name__}: {exc}"
        manifest = {
            "status": "failed",
            "execution_performed": None,
            "error": execution_error,
            "steps": [],
        }
        journal = output / "run" / "run.json"
        if journal.exists():
            try:
                saved = read_json(journal)
                if not isinstance(saved, dict) or not isinstance(
                    saved.get("steps"), list
                ):
                    raise ValueError("native journal must contain a step list")
                manifest = saved
            except (ValueError, OSError) as problem:
                journal_error = f"{type(problem).__name__}: {problem}"
    # Persist native evidence before assessment; never replace the native journal.
    write_json(output / "execution.json", manifest)
    # Keep the native run evidence even if inputs changed during execution.
    try:
        validate_reference(reference, plan)
    except (ValueError, OSError) as exc:
        reference_error = f"{type(exc).__name__}: {exc}"
    report = assess(manifest, reference)
    if execution_error is not None:
        report.update(status="failed", execution_error=execution_error)
    if journal_error is not None:
        report["journal_error"] = journal_error
    if reference_error is not None:
        report.update(status="failed", reference_validation_error=reference_error)
    report["environment"] = {
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
    write_json(output / "acceptance.json", report)
    return report


def main(argv=None):
    from .artifacts import read_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--reference", type=Path)
    action.add_argument(
        "--snapshot",
        action="store_true",
        help="Write file identities only; do not execute the plan",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args(argv)
    document = read_json(args.plan)
    if args.snapshot:
        snapshot = input_snapshot(document.get("plan", document))
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(snapshot, stream, indent=2, allow_nan=False)
            stream.write("\n")
        return 0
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
