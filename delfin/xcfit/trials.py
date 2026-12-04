"""Frozen experiment requests shared by proposers and the DELFIN evaluator.

This is scientific data, not another task scheduler. DELFIN's pipeline/swarm
owns dispatch and worktrees. Only train/validation snapshots enter this surface.
"""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path

from .schema import (
    Candidate,
    Settings,
    digest,
    fields,
    integer,
    label,
    number,
    validate_dataset,
    version,
)


def implementation_digest():
    root = Path(__file__).parent
    sources = {
        str(p.relative_to(root)): p.read_text() for p in sorted(root.rglob("*.py"))
    }
    adapter = root.parent / "tools" / "adapters" / "xc_evaluate.py"
    for adapter in (adapter, adapter.with_name("xc_batch.py")):
        if adapter.is_file():
            sources[f"tools/adapters/{adapter.name}"] = adapter.read_text()
    return digest(sources)


def candidate_digest(candidate):
    """Display names do not change the scientific identity of a method."""
    record = candidate.record()
    record.pop("name")
    return digest(record)


def validate_request(request):
    fields(
        request,
        (
            "schema_version",
            "study_id",
            "proposal_id",
            "hypothesis",
            "parents",
            "candidate",
            "dataset",
            "settings",
            "split",
            "budget",
            "implementation_sha256",
        ),
    )
    version(request)
    for key in ("study_id", "proposal_id", "hypothesis", "implementation_sha256"):
        label(request[key], key)
    parents = request["parents"]
    if not isinstance(parents, list) or not all(
        isinstance(p, str) and len(p) == 64 and all(c in "0123456789abcdef" for c in p)
        for p in parents
    ):
        raise ValueError("parents must contain candidate SHA256 identifiers")
    Candidate.parse(request["candidate"])
    fields(request["settings"], tuple(asdict(Settings())))
    settings = Settings(**request["settings"])
    dataset = validate_dataset(request["dataset"])
    from .families import validate_execution

    validate_execution(
        Candidate.parse(request["candidate"]), settings, dataset["species"].values()
    )
    if request["split"] not in ("train", "validation"):
        raise ValueError("Agent-facing trials cannot access the test split")
    if any(r["split"] != request["split"] for r in dataset["reactions"]):
        raise ValueError(
            "Request must contain only the selected train/validation split"
        )
    needed = {s for r in dataset["reactions"] for s in r["stoichiometry"]}
    if set(dataset["species"]) != needed:
        raise ValueError(
            "Request contains unused species; export only the selected population"
        )
    budget = request["budget"]
    fields(budget, ("max_species", "wall_seconds"))
    integer(budget["max_species"], "max_species", 1)
    number(budget["wall_seconds"], "wall_seconds", positive=True)
    if len(needed) > budget["max_species"]:
        raise ValueError("Trial exceeds its species budget")
    return request


def prepare_request(
    dataset,
    candidate,
    settings,
    *,
    study_id,
    proposal_id,
    hypothesis,
    parents=(),
    split="validation",
    max_species=100,
    wall_seconds=300,
):
    """Snapshot exactly one development split; never export held-out test data."""
    validate_dataset(dataset)
    candidate = Candidate.parse(candidate.record())
    if split not in ("train", "validation"):
        raise ValueError("Agent-facing trials cannot access the test split")
    reactions = [r for r in dataset["reactions"] if r["split"] == split]
    needed = {s for r in reactions for s in r["stoichiometry"]}
    snapshot = {
        **dataset,
        "reactions": reactions,
        "species": {s: dataset["species"][s] for s in sorted(needed)},
    }
    request = {
        "schema_version": 1,
        "study_id": study_id,
        "proposal_id": proposal_id,
        "hypothesis": hypothesis,
        "parents": list(parents),
        "candidate": candidate.record(),
        "dataset": snapshot,
        "settings": asdict(settings),
        "split": split,
        "budget": {"max_species": max_species, "wall_seconds": wall_seconds},
        "implementation_sha256": implementation_digest(),
    }
    # Detach mutable caller data. The JSON file is the experiment's fixed input.
    import json

    return validate_request(json.loads(json.dumps(request, allow_nan=False)))


def protocol_digest(request):
    return digest(
        {
            key: request[key]
            for key in ("dataset", "settings", "split", "implementation_sha256")
        }
    )
