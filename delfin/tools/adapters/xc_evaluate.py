"""Native DELFIN step for one immutable, bounded XC development experiment."""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

from delfin.tools._base import StepAdapter
from delfin.tools._registry import register
from delfin.tools._spec import DataKeySpec, ParamSpec
from delfin.tools._types import ErrorKind, StepResult, StepStatus
from delfin.xcfit.artifacts import write_report
from delfin.xcfit.process import ResourceExceeded
from delfin.xcfit.process import run_child as _run_child
from delfin.xcfit.runner import environment_record
from delfin.xcfit.schema import Candidate, digest, integer, read_json
from delfin.xcfit.trials import (
    candidate_digest,
    implementation_digest,
    protocol_digest,
    validate_request,
)


class XCEvaluate(StepAdapter):
    name = "xc_evaluate"
    description = "Evaluate a fixed XC development request; preserve lineage, budgets, failures and report artifacts"
    category = "dft"
    produces_geometry = False
    cacheable = False
    produces = ("json_report",)
    params = (
        ParamSpec(
            "request",
            "path",
            required=True,
            description="Prepared trial JSON with selected data, candidate, settings, lineage and limits",
        ),
        ParamSpec(
            "cpu_ids",
            "list",
            default=[],
            description="CPU IDs assigned inside the DELFIN allocation",
        ),
    )
    data_keys = (
        DataKeySpec(
            "trial_id", "str", description="Content hash of the full experiment request"
        ),
        DataKeySpec(
            "candidate_sha256",
            "str",
            description="Method identity independent of its display name",
        ),
        DataKeySpec(
            "protocol_sha256",
            "str",
            description="Fixed measurement protocol excluding the candidate",
        ),
        DataKeySpec(
            "metrics", "dict", description="Reaction errors, or null on failure"
        ),
        DataKeySpec(
            "cost", "dict", description="Recorded runtime and failed species count"
        ),
        DataKeySpec(
            "reused",
            "bool",
            description="A completed identical trial was read; no new timing was measured",
        ),
    )
    # Libxc baselines require only PySCF; the request may additionally need JAX.
    requires_python = ("pyscf",)

    def validate_params(self, **kwargs):
        if (
            not isinstance(kwargs.get("request"), (str, Path))
            or not str(kwargs["request"]).strip()
        ):
            raise ValueError("request path is required")

    def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
        integer(cores, "cores", 1)
        start = time.monotonic()
        request = validate_request(read_json(Path(kwargs["request"]).resolve()))
        if request["implementation_sha256"] != implementation_digest():
            raise ValueError(
                "Evaluator changed since request preparation; prepare a new experiment"
            )
        if request["settings"]["threads"] * request["settings"]["workers"] > cores:
            raise ValueError(
                "Requested threads exceed the DELFIN step's allocated cores"
            )
        if kwargs.get("maxcore") is not None and request["settings"][
            "memory_mb"
        ] > cores * float(kwargs["maxcore"]):
            raise ValueError("Requested memory exceeds DELFIN allocation")
        cpu_ids = kwargs.get("cpu_ids", [])
        if cpu_ids:
            if not isinstance(cpu_ids, list) or any(
                type(c) is not int or c < 0 for c in cpu_ids
            ):
                raise ValueError("cpu_ids must be a list of CPU indices")
            if len(set(cpu_ids)) != len(cpu_ids) or len(cpu_ids) < cores:
                raise ValueError("CPU affinity does not cover allocated cores")
            if hasattr(os, "sched_getaffinity") and not set(
                cpu_ids
            ) <= os.sched_getaffinity(0):
                raise ValueError("CPU IDs are outside the process allocation")
        trial_id = digest(request)
        environment = environment_record()
        trial_dir = work_dir / "xc_trial"
        result_path = trial_dir / "trial.json"
        reused = False
        try:
            # Atomic ownership: concurrent callers cannot evaluate this trial twice.
            trial_dir.mkdir()
        except FileExistsError:
            if not result_path.is_file():
                raise ValueError(
                    "Trial is running or interrupted; inspect it and use a new work directory for a new attempt"
                ) from None
            envelope = read_json(result_path)
            if digest(read_json(trial_dir / "request.json")) != trial_id:
                raise ValueError("Stored trial request differs; refuse reuse")
            if (
                envelope["trial_id"] != trial_id
                or envelope["environment"] != environment
            ):
                raise ValueError(
                    "Existing trial belongs to a different request or environment"
                ) from None
            reused = True
        else:
            write_report(trial_dir / "request.json", request)
            report_path = trial_dir / "evaluation.json"
            log_path = trial_dir / "worker.log"
            threads = str(request["settings"]["threads"])
            env = dict(
                os.environ,
                OMP_NUM_THREADS=threads,
                OPENBLAS_NUM_THREADS=threads,
                MKL_NUM_THREADS=threads,
                JAX_PLATFORMS="cpu",
                JAX_ENABLE_X64="true",
            )
            # Preserve the package location for an uninstalled repository checkout.
            package_root = str(Path(__file__).resolve().parents[3])
            if cpu_ids:
                env["DELFIN_XCFIT_CPU_IDS"] = ",".join(map(str, cpu_ids))
            else:
                env.pop("DELFIN_XCFIT_CPU_IDS", None)
            env["PYTHONPATH"] = os.pathsep.join([package_root, *sys.path])
            error, kind, report = None, ErrorKind.NONE, None
            try:
                with log_path.open("x") as log:
                    child = _run_child(
                        [
                            sys.executable,
                            "-m",
                            "delfin.xcfit.worker",
                            str(trial_dir / "request.json"),
                            str(report_path),
                        ],
                        cwd=trial_dir,
                        env=env,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        timeout=request["budget"]["wall_seconds"],
                        memory_mb=request["settings"]["memory_mb"],
                        workers=request["settings"]["workers"],
                        threads=request["settings"]["threads"],
                        check=False,
                    )
                if report_path.is_file():
                    report = read_json(report_path)
                if (
                    child.returncode != 0
                    or report is None
                    or report["status"] != "complete"
                ):
                    error, kind = (
                        "Numerical evaluation failed; inspect evaluation.json and worker.log",
                        ErrorKind.TOOL_FAILED,
                    )
            except subprocess.TimeoutExpired:
                error, kind = (
                    "Trial exceeded its wall-time budget; worker terminated",
                    ErrorKind.TIMEOUT,
                )
            except (OSError, ResourceExceeded) as exc:
                error, kind = str(exc), ErrorKind.TOOL_FAILED
            envelope = {
                "schema_version": 1,
                "trial_id": trial_id,
                "candidate_sha256": candidate_digest(
                    Candidate.parse(request["candidate"])
                ),
                "protocol_sha256": protocol_digest(request),
                "study_id": request["study_id"],
                "proposal_id": request["proposal_id"],
                "parents": request["parents"],
                "hypothesis": request["hypothesis"],
                "status": "failed" if error else "complete",
                "error": error,
                "error_kind": kind.value,
                "environment": environment,
                "wall_seconds": time.monotonic() - start,
                "evaluation": report,
            }
            write_report(result_path, envelope)
        report = envelope["evaluation"] or {}
        return StepResult(
            step_name=self.name,
            status=StepStatus.SUCCESS
            if envelope["status"] == "complete"
            else StepStatus.FAILED,
            work_dir=work_dir,
            output_file=result_path,
            data={
                "trial_id": trial_id,
                "candidate_sha256": envelope["candidate_sha256"],
                "protocol_sha256": envelope["protocol_sha256"],
                "metrics": report.get("metrics"),
                "cost": report.get("cost"),
                "reused": reused,
            },
            artifacts={
                "json_report": result_path,
                "request": trial_dir / "request.json",
                "worker_log": trial_dir / "worker.log",
                "species_reports": trial_dir / "species",
            },
            error=envelope["error"],
            error_kind=ErrorKind(envelope["error_kind"]),
            elapsed_seconds=time.monotonic() - start,
        )


register(XCEvaluate())
