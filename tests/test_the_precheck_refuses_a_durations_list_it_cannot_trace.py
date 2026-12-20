"""The precheck refuses a shard plan from an untraceable durations list.

CI plans every shard from ``.github/ci/test-durations.json``, and the
weights are only meaningful next to the measurement run they came from:
the artifact names that run as ``date`` and ``run_ids``. Shards met the
30-minute limit twice because the weights had gone stale and no reader
could tell how old they were.

``delfin-dev precheck --shard N`` runs CI's own shard over that artifact,
so it is the product entry point that reads it: an artifact with no date,
no run id, a non-ISO date, a non-numeric run id, a non-object payload or
no readable file is reported beside the shard verdict and fails the
precheck (exit 1). The committed artifact is the control: it carries the
provenance and the precheck passes it.

RED on the base: ``dev_precheck`` has no ``durations_provenance``, and the
precheck accepts an untraceable list with exit 0.
"""

from __future__ import annotations

import json

import pytest

import delfin.dev_cli as dev_cli
import delfin.dev_precheck as dev_precheck


def _precheck_with_durations(tmp_path, monkeypatch, payload):
    """Run ``precheck --shard 1`` against *payload* as the durations file."""
    ci_dir = tmp_path / ".github" / "ci"
    ci_dir.mkdir(parents=True)
    if payload is not None:
        (ci_dir / "test-durations.json").write_text(
            payload if isinstance(payload, str) else json.dumps(payload),
            encoding="utf-8")
    monkeypatch.setattr(dev_precheck, "REPO", tmp_path)
    monkeypatch.setattr(
        dev_precheck, "_run_ci_shard",
        lambda shard, exe, report_dir, failures: False)
    monkeypatch.setattr(dev_precheck, "_ci_jobs_not_run_here", lambda *a, **k: [])
    monkeypatch.setattr(
        dev_precheck, "clear_text_logging_warnings", lambda *a, **k: [])
    try:
        return dev_cli.main([
            "precheck", "--diff", "HEAD..HEAD", "--shard", "1",
            "--skip-invariants", "--skip-collection", "--skip-ruff"])
    except SystemExit as exc:
        return exc.code


@pytest.mark.parametrize("payload", [
    {"files": {}},                                  # no date, no run id
    {"date": "2026-12-15", "files": {}},            # no run id
    {"date": "not-a-date", "run_ids": [123], "files": {}},
    {"date": "2026-12-15", "run_ids": ["abc"], "files": {}},
    "[]",                                           # not a JSON object
    None,                                           # no file at all
])
def test_the_precheck_fails_a_durations_list_it_cannot_trace(
        tmp_path, monkeypatch, payload):
    """Every untraceable shape fails the entry point, not a silent pass."""
    code = _precheck_with_durations(tmp_path, monkeypatch, payload)
    assert code == 1, f"precheck accepted an untraceable durations list: {payload!r}"


def test_the_committed_durations_are_traceable_and_pass(tmp_path, monkeypatch):
    """Control: the committed artifact names its date and run and is accepted."""
    payload = json.loads(
        (dev_precheck.REPO / ".github" / "ci" / "test-durations.json"
         ).read_text(encoding="utf-8"))
    assert payload.get("date") and payload.get("run_ids"), payload.keys()
    code = _precheck_with_durations(tmp_path, monkeypatch, payload)
    assert code == 0, "the committed durations must pass the provenance check"
