"""A graded long-horizon run must record WHERE it came from, in the artifact.

Package C2 (R2): the baseline table in docs/LONG_HORIZON_BENCH.md is still
``_pending_`` and cannot be filled from a run artifact, because
``runner.main`` writes ``.longhorizon_metrics.json`` with only
``task_id``/``metrics``/``thresholds`` — no model id, no commit, no date.
The docs themselves demand "Method and commit are named with every number",
and a baseline is comparable only within one model/commit. A live run's
provenance existed only in the operator's memory, so the table could never
be filled honestly.

Red controls (all drive the operator's own entry point, ``runner.main``):
  * a run whose turn records carry a model id must show that model, the
    measured commit and the run date in ``provenance`` — on the base the
    key is absent entirely;
  * ``--commit`` / ``--date`` / ``--model`` overrides (for back-filling a
    run whose transcript predates this) are recorded verbatim;
  * turn records WITHOUT a model produce an EMPTY models list — the runner
    never fabricates an id (fail closed: the aggregator drops such a run
    with a named reason, it does not guess).

Deterministic; no model call; the record writers are redirected to tmp.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

MODEL = "kit.deepseek-v4-probe"
PROVIDER = "kit"


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    """Redirect the real record writers into a per-test store so replay
    writes and reads the same scratch dir (never the real ~/.delfin)."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


def _transcript(*, with_model: bool = True) -> list:
    """A short graded-shaped transcript: 20 turns (model-bearing when
    ``with_model``) + 24 tool records; enough for the metrics, irrelevant
    to the verdict this test reads (it asserts provenance, not accept)."""
    events: list = []
    for i in range(1, 21):
        turn = {"kind": "turn", "input_tokens": 1000, "output_tokens": 90,
                "cached_tokens": 800, "total_ms": 1200}
        if with_model:
            turn["provider"] = PROVIDER
            turn["model"] = MODEL
        events.append(turn)
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"src/mod_{i}.py", "output": ""})
    return events


def _write_transcript(tmp_path: Path, transcript: list) -> Path:
    tr = tmp_path / "transcript.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    return tr


def _metrics_json(ws: Path) -> dict:
    return json.loads((ws / ".longhorizon_metrics.json").read_text("utf-8"))


def _temp_checkout(root: Path) -> str:
    """A git checkout of our own, so the commit read is not bound to the
    repository the test runner happens to sit in. Returns its HEAD sha."""
    from delfin.agent import safe_git
    repo = root / "checkout"
    repo.mkdir()
    init = safe_git.run(["init", "-q"], str(repo), timeout=10)
    assert init.returncode == 0, init.stderr
    (repo / "a.txt").write_text("x\n", "utf-8")
    for args in (["-c", "user.name=t", "-c", "user.email=t@example.invalid",
                  "add", "a.txt"],
                 ["-c", "user.name=t", "-c", "user.email=t@example.invalid",
                  "commit", "-q", "-m", "seed"]):
        done = safe_git.run(args, str(repo), timeout=10)
        assert done.returncode == 0, done.stderr
    head = safe_git.out(str(repo), "rev-parse", "HEAD").strip()
    assert len(head) == 40
    return head


def test_run_records_model_provider_commit_and_date(redirected_store, tmp_path,
                                                    monkeypatch):
    """runner.main's artifact must carry a ``provenance`` object naming the
    model id(s) from the turn records, the providers, and a commit and an
    ISO date. On the base the key is missing: the table cannot name its
    method, which is exactly why it is still _pending_. The commit is read
    from a temporary checkout of the test's own, never from the live one."""
    import datetime

    import delfin.agent.longhorizon.runner as runner

    head = _temp_checkout(tmp_path)
    monkeypatch.setattr(runner, "_checkout_root",
                        lambda: tmp_path / "checkout")
    ws = tmp_path / "runws"
    ws.mkdir()
    tr = _write_transcript(tmp_path, _transcript())
    rc = runner.main(["lh-code-change-fact", str(tr), str(ws)])
    assert rc in (0, 1), f"run should grade, got rc={rc}"

    data = _metrics_json(ws)
    assert "provenance" in data, (
        "the graded artifact names no model, commit or date — the baseline "
        "row built from it could not state what it measured")
    prov = data["provenance"]
    assert prov.get("models") == [MODEL], (
        f"models must come from the turn records, got {prov.get('models')!r}")
    assert prov.get("providers") == [PROVIDER]
    # Commit: the checkout the run was graded against (the temporary one).
    assert prov.get("commit") == head, (
        f"commit must be the measured checkout HEAD {head}, "
        f"got {prov.get('commit')!r}")
    date = str(prov.get("date") or "")
    assert date == datetime.date.today().isoformat(), (
        f"date must be the ISO run date, got {date!r}")


def test_commit_date_model_flags_are_recorded_verbatim(redirected_store,
                                                       tmp_path):
    """Back-filling an older run: ``--commit``/``--date``/``--model`` must
    land in provenance exactly as given (the operator's stated provenance
    beats the auto-detected one; a silently ignored flag would fabricate
    today's date onto last month's run)."""
    import delfin.agent.longhorizon.runner as runner

    ws = tmp_path / "runws"
    ws.mkdir()
    tr = _write_transcript(tmp_path, _transcript(with_model=False))
    rc = runner.main(["lh-code-change-fact", str(tr), str(ws),
                      "--commit", "0" * 40, "--date", "2026-11-02",
                      "--model", "backfill.model-x"])
    assert rc in (0, 1)
    prov = _metrics_json(ws)["provenance"]
    assert prov.get("commit") == "0" * 40
    assert prov.get("date") == "2026-11-02"
    assert prov.get("models") == ["backfill.model-x"]
    # A transcript that records its model keeps it: the flag fills a gap,
    # it does not relabel a measured run as another model's.
    ws2 = tmp_path / "runws2"
    ws2.mkdir()
    tr2 = _write_transcript(tmp_path, _transcript())
    runner.main(["lh-code-change-fact", str(tr2), str(ws2),
                 "--model", "backfill.model-x"])
    assert _metrics_json(ws2)["provenance"].get("models") == [MODEL]


def test_accept_contract_keys_survive(redirected_store, tmp_path):
    """CONTROL (passes on the base AND the branch): the accept-script
    contract reads task_id/metrics/thresholds from the artifact — adding
    provenance must not drop or rename those keys. If this fails, the fix
    broke every existing graded run."""
    import delfin.agent.longhorizon.runner as runner

    ws = tmp_path / "runws"
    ws.mkdir()
    tr = _write_transcript(tmp_path, _transcript())
    rc = runner.main(["lh-code-change-fact", str(tr), str(ws)])
    assert rc in (0, 1)
    data = _metrics_json(ws)
    assert data["task_id"] == "lh-code-change-fact"
    assert isinstance(data["metrics"], dict)
    assert "turns" in data["metrics"]
    assert isinstance(data["thresholds"], dict)


def test_turn_records_without_model_record_no_models(redirected_store,
                                                     tmp_path):
    """No model in the records -> ``models`` is the EMPTY list, never a
    guessed or defaulted id. Fail closed: a run without a model id must be
    identifiable as such by whoever aggregates it."""
    import delfin.agent.longhorizon.runner as runner

    ws = tmp_path / "runws"
    ws.mkdir()
    tr = _write_transcript(tmp_path, _transcript(with_model=False))
    rc = runner.main(["lh-code-change-fact", str(tr), str(ws)])
    assert rc in (0, 1)
    prov = _metrics_json(ws)["provenance"]
    assert prov.get("models") == [], (
        f"no model was recorded; got {prov.get('models')!r}")
    assert prov.get("providers") == []
