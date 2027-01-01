"""CI runs the licence guard over the whole tree on every pull request.

The pre-commit hook runs ``scripts/license_guard.py --staged`` only on a
machine where it is installed, and ``tests/test_license_guard.py`` runs
only when the test selection of a pull request reaches it. A pull request
that adds an ORCA output file touches neither, so the guard is a fixed
step of the ``lint`` job, which runs on every pull request, drafts
included. Removing the step, gating it on a condition or letting it fail
softly is caught here.
"""
from __future__ import annotations

from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
WORKFLOW = REPO / ".github" / "workflows" / "ci.yml"


def _workflow() -> dict:
    return yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))


def _triggers(wf: dict) -> dict:
    # PyYAML reads the bare key ``on`` as the boolean True.
    return wf.get("on", wf.get(True)) or {}


def test_the_lint_job_runs_the_guard_over_the_whole_tree():
    job = _workflow()["jobs"]["lint"]
    steps = [s for s in job["steps"]
             if "scripts/license_guard.py" in str(s.get("run", ""))]
    assert len(steps) == 1, steps
    step = steps[0]
    assert step["run"].split() == [
        "python", "scripts/license_guard.py", "--package"], step["run"]
    assert "if" not in step, "the guard step must not be conditional"
    assert not step.get("continue-on-error"), "a refusal must fail the job"


def test_the_lint_job_runs_on_every_pull_request():
    wf = _workflow()
    triggers = _triggers(wf)
    assert "pull_request" in triggers
    assert "pull_request_target" not in triggers
    job = wf["jobs"]["lint"]
    assert "if" not in job, "lint must run on every pull request, drafts too"
    assert not job.get("continue-on-error")
    assert wf["permissions"] == {"contents": "read"}
