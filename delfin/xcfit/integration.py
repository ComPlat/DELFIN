"""Workflow metadata using DELFIN's existing Application contract."""

from delfin.tools._application import OutputSpec, register_application
from delfin.tools._spec import ParamSpec
from delfin.tools.pipeline import PipelineTemplate
from delfin.tools.workflows import ExtensionPoint, WorkflowDescriptor


def register_workflow():
    template = PipelineTemplate("xc_development_trial")
    template.add(
        "xc_evaluate", label="evaluate", request="{request}", cpu_ids="{cpu_ids}"
    )
    workflow = WorkflowDescriptor(
        name="xc_development_trial",
        category="dft",
        kind="pipeline",
        description="Evaluate one frozen XC proposal under a fixed measurement protocol",
        purpose="Foundation for swarm-driven development of fast, accurate, compact functionals",
        entry="delfin.tools.platform.run_application('xc_development_trial', request=..., cores=...)",
        inputs=(
            ParamSpec(
                "request",
                "path",
                required=True,
                description="Prepared immutable trial request",
            ),
            ParamSpec(
                "cpu_ids",
                "list",
                default=[],
                description="Optional allocated CPU affinity IDs",
            ),
        ),
        outputs=(
            OutputSpec("trial_id", "evaluate", "trial_id", type="str"),
            OutputSpec("metrics", "evaluate", "metrics", type="dict"),
            OutputSpec("cost", "evaluate", "cost", type="dict"),
        ),
        spec=template.to_dict(),
        steps=(
            {
                "step": "xc_evaluate",
                "label": "evaluate",
                "kwargs": {"request": "{request}", "cpu_ids": "{cpu_ids}"},
            },
        ),
        artifacts=(
            "xc_trial/request.json",
            "xc_trial/trial.json",
            "xc_trial/evaluation.json",
            "xc_trial/worker.log",
        ),
        extension_points=(
            ExtensionPoint(
                "after",
                "evaluate",
                "json_report: trial result with lineage, metrics and costs",
            ),
        ),
        resume="Identical completed trial in the same step directory is read without recomputation; unfinished or mismatched trials are refused. A new attempt needs a new directory.",
        backend="CPU or optional Libxc GPU; use the existing platform job interface for dispatch, no independent scheduler",
    )
    register_application(workflow)
    batch = PipelineTemplate("xc_development_batch")
    batch.add(
        "xc_batch",
        label="batch",
        requests="{requests}",
        memory_mb="{memory_mb}",
        max_parallel="{max_parallel}",
    )
    register_application(
        WorkflowDescriptor(
            name="xc_development_batch",
            category="dft",
            kind="pipeline",
            description="Finite parallel XC trials with shared CPU/RAM and GPU-device admission",
            purpose="Bound parallel method evaluation inside an existing DELFIN allocation",
            entry="delfin.tools.platform.run_application('xc_development_batch', ...)",
            inputs=(
                ParamSpec("requests", "path", required=True),
                ParamSpec("memory_mb", "int", required=True),
                ParamSpec("max_parallel", "int", default=4),
            ),
            outputs=(OutputSpec("batch", "batch", "batch", type="dict"),),
            spec=batch.to_dict(),
            steps=tuple(batch.to_dict()["steps"]),
            artifacts=("xc_batch/batch.json",),
            resume="Per-trial results survive failure; a batch retry needs a fresh directory",
            backend="local bounded admission; cluster allocation via existing platform submit",
        )
    )
    return workflow
