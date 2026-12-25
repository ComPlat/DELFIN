"""Finite parallel XC batches through the existing DELFIN application API."""

from pathlib import Path

from delfin.tools._base import StepAdapter
from delfin.tools._registry import register
from delfin.tools._spec import DataKeySpec, ParamSpec
from delfin.tools._types import StepResult, StepStatus
from delfin.xcfit.batch import run_batch
from delfin.xcfit.schema import integer, read_json


class XCBatch(StepAdapter):
    name = "xc_batch"
    description = "Run a finite batch of XC requests within one CPU/RAM allocation"
    category = "dft"
    produces_geometry = False
    cacheable = False
    produces = ("json_report",)
    params = (
        ParamSpec(
            "requests",
            "path",
            required=True,
            description="JSON list of absolute prepared request paths",
        ),
        ParamSpec(
            "memory_mb",
            "int",
            default=4096,
            description="Total batch RSS allocation in MiB",
        ),
        ParamSpec("max_parallel", "int", default=4),
    )
    data_keys = (
        DataKeySpec("batch", "dict", description="All results, including failures"),
    )

    def validate_params(self, **kwargs):
        if (
            not isinstance(kwargs.get("requests"), (str, Path))
            or not str(kwargs["requests"]).strip()
        ):
            raise ValueError("requests path is required")
        integer(kwargs.get("memory_mb", 4096), "memory_mb", 1)
        integer(kwargs.get("max_parallel", 4), "max_parallel", 1)

    def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
        if kwargs.get("maxcore") is not None and kwargs.get(
            "memory_mb", 4096
        ) > cores * float(kwargs["maxcore"]):
            raise ValueError("Batch memory exceeds DELFIN allocation")
        report = run_batch(
            read_json(kwargs["requests"]),
            work_dir / "xc_batch",
            cores=cores,
            memory_mb=kwargs.get("memory_mb", 4096),
            max_parallel=kwargs.get("max_parallel", 4),
        )
        path = work_dir / "xc_batch" / "batch.json"
        return StepResult(
            step_name=self.name,
            status=StepStatus.SUCCESS
            if report["status"] == "complete"
            else StepStatus.FAILED,
            work_dir=work_dir,
            output_file=path,
            data={"batch": report},
            artifacts={"json_report": path},
            error=None
            if report["status"] == "complete"
            else "One or more trials failed",
        )


register(XCBatch())
