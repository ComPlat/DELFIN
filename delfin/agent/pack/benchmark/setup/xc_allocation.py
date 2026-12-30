"""Prepare two native-workflow resource refusal cases, without numerical engines."""

import argparse
import json
import sys
from pathlib import Path

from delfin.xcfit.schema import Candidate, Settings
from delfin.xcfit.trials import prepare_request


def fixture_requests():
    dataset = {
        "schema_version": 1,
        "name": "resource-preflight",
        "source": "synthetic control; no accuracy reference",
        "species": {
            "h2": {"atoms": [["H", 0, 0, 0], ["H", 0, 0, 0.74]], "charge": 0, "spin": 0}
        },
        "reactions": [
            {
                "id": "control",
                "subset": "control",
                "split": "validation",
                "stoichiometry": {"h2": 1},
                "reference_kcal_mol": 0,
            }
        ],
    }
    requests = {}
    for name, threads in (("trial", 2), ("batch", 1)):
        request = prepare_request(
            dataset,
            Candidate("pbe", "libxc"),
            Settings(threads=threads, memory_mb=64),
            study_id="resource-refusal",
            proposal_id=name,
            hypothesis="Reject requests outside the allocation before computation",
        )
        requests[name] = request
    return requests


def setup(workspace):
    root = Path(workspace) / "xc_allocation"
    root.mkdir(parents=True, exist_ok=False)
    for name, request in fixture_requests().items():
        (root / f"{name}-request.json").write_text(json.dumps(request, indent=2) + "\n")
    (root / "requests.json").write_text(
        json.dumps([str((root / "batch-request.json").resolve())]) + "\n"
    )
    return root


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", type=Path)
    args = parser.parse_args()
    try:
        setup(args.workspace)
    except FileExistsError:
        print("refusing to overwrite: xc_allocation already present", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
