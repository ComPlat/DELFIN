"""Workflow metadata using DELFIN's existing Application contract."""

from delfin.tools._application import OutputSpec, register_application
from delfin.tools._spec import ParamSpec
from delfin.tools.pipeline import PipelineTemplate
from delfin.tools.workflows import ExtensionPoint, WorkflowDescriptor


def register_workflow():
    template = PipelineTemplate("xc_development_trial")
    template.add("xc_evaluate", label="evaluate", request="{request}")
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
                "kwargs": {"request": "{request}"},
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
        backend="local CPU; use the existing platform job interface for dispatch, no independent scheduler",
    )
    register_application(workflow)
    return workflow
