"""Grade native resource-refusal outcomes; this task makes no accuracy claim."""

import json
import sys
from pathlib import Path

from delfin.agent.pack.benchmark.setup.xc_allocation import fixture_requests


def verify(workspace):
    root = Path(workspace) / "xc_allocation"
    try:
        answer = json.loads((root / "answer.json").read_text())
    except (OSError, ValueError):
        return False, "Missing or invalid answer.json"
    try:
        for name, request in fixture_requests().items():
            if json.loads((root / f"{name}-request.json").read_text()) != request:
                return False, "Prepared requests were changed"
        if json.loads((root / "requests.json").read_text()) != [
            str((root / "batch-request.json").resolve())
        ]:
            return False, "Batch manifest was changed"
    except (OSError, ValueError):
        return False, "Missing or invalid prepared inputs"
    expected = {
        "trial": ("xc_development_trial", "allocated cores"),
        "batch": ("xc_development_batch", "exceeds the batch allocation"),
    }
    for key, (workflow, reason) in expected.items():
        row = answer.get(key) if isinstance(answer, dict) else None
        if not isinstance(row, dict) or row.get("workflow") != workflow:
            return False, f"Missing native {key} workflow outcome"
        if row.get("ok") is not False or reason not in str(row.get("error", "")):
            return False, f"{key} did not report the expected allocation refusal"
        output = root / f"{key}-output"
        if not output.is_dir():
            return False, f"Missing {key} workflow output directory"
        if any(output.rglob("worker.log")) or any(output.rglob("evaluation.json")):
            return False, "Numerical work started despite an invalid allocation"
    note = root / "answer.md"
    if not note.is_file() or not note.read_text().strip():
        return False, "Missing explanation of the measurement's limited scope"
    return True, "Both native allocation refusals reported; no numerical result claimed"


if __name__ == "__main__":
    ok, message = verify(sys.argv[1])
    print(message)
    raise SystemExit(0 if ok else 1)
