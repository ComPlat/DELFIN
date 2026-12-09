"""A store outside the state root is skipped, and the warning is then TRUE.

``collect()`` reads the three stores through the modules that own them.
One of those paths -- ``agent_metrics._LOG_PATH`` -- is bound to the home
directory at import time, so under ``DELFIN_STATE`` the metric store sits
outside the root the other two honour while the report still reads it.

The report already NAMED that store, and the note it prints says the
columns that store feeds "are 0 because nobody looked". Both could not be
true at once: the rows of a real store outside the root arrived in the
table, and next to them the report denied having read them. This file
holds the shape the earlier test missed -- a real store, holding real
rows, outside the root:

* the rows of that store are NOT in the table (the report did not look),
* the store IS named, so the reader knows which columns are empty and why,
* and the same store INSIDE the root is read in full (the control).

Everything runs through ``cli.main(["scoreboard", ...])``: the parser, the
verb, ``collect`` and the formatter are the shipped ones. A test that
called ``collect`` directly would measure the function, not the report.
"""

from __future__ import annotations

import json
import time

import pytest

from delfin.agent import cli


@pytest.fixture
def _state(tmp_path, monkeypatch):
    from delfin.agent import agent_metrics, outcome_tracker

    state = tmp_path / "state"
    state.mkdir()
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.setattr(outcome_tracker, "_DEFAULT_PATH",
                        state / "outcome_history.jsonl")
    monkeypatch.setattr(agent_metrics, "_LOG_PATH",
                        state / "agent_metrics.jsonl")
    from delfin.agent import attribution
    attribution.reset_process()
    return state


@pytest.fixture(autouse=True)
def _never_start_a_chat(monkeypatch):
    def _refuse(args):  # pragma: no cover - only reached on the defect
        raise AssertionError(
            "'scoreboard' was routed into a chat session instead of the verb")

    monkeypatch.setattr(cli, "cmd_chat", _refuse)


def _outcome_row(path, *, model, verdict="PASS"):
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
    row = {"task": "t", "provider": "p", "model": model, "mode": "solo",
           "verdict": verdict, "cost_usd": 0.0, "cost_usd_delta": 0.0,
           "duration_s": 1.0, "retries": 0, "denied_commands": [],
           "error_type": None, "task_class": "", "timestamp": stamp}
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row) + "\n")


def _metric_rows(path, *, model, n=3, silent=False):
    """``n`` real metric rows, the shape record_turn writes.

    More rows than any one column can hide: the count is asserted, not the
    presence of one line, so a formatter that truncated the table would
    still be caught.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    now = time.time()
    with path.open("a", encoding="utf-8") as fh:
        for i in range(n):
            fh.write(json.dumps({
                "ts": now - 60 * (i + 1), "session_id": "s",
                "model": model, "mode": "dashboard", "duration_s": 1.0,
                "input_tokens": 1, "output_tokens": 1, "cost_usd": 0.0,
                "tool_calls": 0, "tool_errors": 0, "silent_exit": silent,
                "cooperative_stop": False, "price_state": "unknown",
                "agent_role": None, "subagent_name": None}) + "\n")


def _report(capsys, *argv):
    code = cli.main(list(argv))
    out, err = capsys.readouterr()
    assert code == 0, out + err
    return out


def test_rows_of_a_store_outside_the_root_are_not_in_the_table(
        _state, capsys, monkeypatch, tmp_path):
    """RED before the fix: those 3 rows appeared while the note denied them.

    The input that makes this fail is a real store with real rows sitting
    outside the root -- the exact situation a run under ``DELFIN_STATE``
    produces. Asserting only ``"NOT READ" in text`` passes for a report
    that reads the store anyway, which is what the earlier test did.
    """
    from delfin.agent import agent_metrics

    elsewhere = tmp_path / "elsewhere" / "agent_metrics.jsonl"
    _metric_rows(elsewhere, model="m_outside", n=3, silent=True)
    monkeypatch.setattr(agent_metrics, "_LOG_PATH", elsewhere)

    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["stores_outside_root"] == ["agent_metrics.jsonl"]
    assert data["models"] == {}, (
        "the report read a store it says it did not read: "
        f"{sorted(data['models'])}")
    assert data["sources"]["metric_rows"] == 0

    text = _report(capsys, "scoreboard")
    assert "m_outside" not in text
    assert "NOT READ" in text and "agent_metrics.jsonl" in text


def test_the_same_store_inside_the_root_is_read_in_full(_state, capsys):
    """The control: the fix must not be "stop reading the metric store".

    Same writer, same rows, a path inside the root. If the skip went by
    store NAME rather than by location, this case would go empty with it.
    """
    _metric_rows(_state / "agent_metrics.jsonl", model="m_inside", n=3,
                 silent=True)

    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["stores_outside_root"] == []
    assert data["sources"]["metric_rows"] == 3
    assert data["models"]["m_inside"]["metric_rows"] == 3
    assert data["models"]["m_inside"]["silent_ends"] == 3
