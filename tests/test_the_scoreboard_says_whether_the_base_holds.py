"""`delfin-agent scoreboard`: whether the base holds, from the stores.

The maintainer's rule (2026-11-27) is that no new integration lands until
the base is solid. "Solid" has to be a number somebody can read, and the
numbers were each computable and none of them was reported together: the
outcome log knows the failure class, the metric log knows the silent ends,
the session manifests are the only place two loop stops survive, and the
benchmark counted no empty turn, no identical round and no no-progress
stop at all.

Two properties are what these controls exist for, and each was a measured
defect elsewhere before it was written:

* **A `scoreboard` question must never become a billed chat turn.** On the
  tree before this verb, `scoreboard` is not in ``_subcommand_names()``,
  so ``_route_argv`` prepends ``chat`` and the invocation is answered by
  the model. The router test asserts on the parser and the routing
  function for that reason: a regression that un-registers the verb does
  not raise, it silently spends money.
* **A count is only honest with its population.** The three stores do not
  cover the same turns. ``turns``/``fail`` come from the outcome log,
  ``rows``/``silent`` from the metric log, and the loop columns count
  SESSIONS (a manifest carries one session's LAST turn, because
  ``turn_outcome.classify`` folds ``no_progress_loop`` into the generic
  "error" and no per-turn store keeps the specific reason). A test that
  let one store's denominator stand in for another's would pass while the
  report lied, so the populations are asserted, not just the numbers.

Every test drives ``delfin.agent.cli.main([...])`` -- parser, routing,
dispatch, exit code, stdout -- because a test that calls
``scoreboard.collect`` directly measures that the function exists, not
that a person can reach it. Nothing here reads or writes the person's own
stores: the whole file runs under ``DELFIN_STATE`` in a temporary root.
"""

from __future__ import annotations

import json
import time

import pytest

from delfin.agent import cli


@pytest.fixture(autouse=True)
def _own_state(tmp_path, monkeypatch):
    """A state root of this test's own, and never the real one.

    ``DELFIN_STATE`` is the documented switch (state_paths.state_root), and
    ``agent_metrics._LOG_PATH`` was written before it learned to honour it,
    so it is redirected explicitly as well -- the same two-step the other
    store tests use.
    """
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
    """Any route into chat fails loudly instead of billing a turn."""
    def _refuse(args):  # pragma: no cover - only reached on the defect
        raise AssertionError(
            "'scoreboard' was routed into a chat session instead of the "
            "verb -- the invocation became a billed prompt")
    monkeypatch.setattr(cli, "cmd_chat", _refuse)


# ---------------------------------------------------------------------------
# fixture stores
# ---------------------------------------------------------------------------

def _outcome(state, *, model, minutes_ago=1.0, verdict="PASS",
             error_type=None):
    """One outcome_history row, as engine.record_cycle_outcome writes it."""
    from datetime import datetime, timedelta
    stamp = (datetime.now() - timedelta(minutes=minutes_ago)).isoformat()
    row = {
        "task": "a task", "provider": "p", "model": model, "mode": "solo",
        "verdict": verdict, "cost_usd": 0.0, "cost_usd_delta": 0.0,
        "duration_s": 1.0, "retries": 0, "denied_commands": [],
        "error_type": error_type, "task_class": "", "timestamp": stamp,
    }
    with (state / "outcome_history.jsonl").open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row) + "\n")


def _metric(state, *, model, minutes_ago=1.0, silent=False, role=None,
            subagent=None):
    """One agent_metrics row, as record_turn/record_chat_turn writes it."""
    row = {
        "ts": time.time() - minutes_ago * 60, "session_id": "s",
        "model": model, "mode": "dashboard", "duration_s": 1.0,
        "input_tokens": 1, "output_tokens": 1, "cost_usd": 0.0,
        "tool_calls": 0, "tool_errors": 0, "silent_exit": silent,
        "cooperative_stop": False, "price_state": "unknown",
        "agent_role": role, "subagent_name": subagent,
    }
    with (state / "agent_metrics.jsonl").open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row) + "\n")


def _manifest(state, *, model, minutes_ago=1.0, termination=""):
    """One session manifest, as run_manifest.write stores it.

    The name is a counter, not a hash of the arguments: two manifests that
    differ in nothing had one path and the second overwrote the first --
    which made a two-loop fixture read as one loop.
    """
    from delfin.agent import run_manifest as rm

    _manifest.n = getattr(_manifest, "n", 0) + 1
    d = state / "session_reports"
    d.mkdir(parents=True, exist_ok=True)
    name = f"s{_manifest.n:04d}"
    man = {
        "schema": rm.SCHEMA,
        "written_at": time.time() - minutes_ago * 60,
        "run": {"session_id": name, "termination": termination or None,
                "wall_clock_s": 1.0, "label": None},
        "model": {"id": model},
        "unresolved": [],
    }
    (d / f"{name}.manifest.json").write_text(json.dumps(man),
                                            encoding="utf-8")
    return name


def _run(capsys, *argv):
    code = cli.main(list(argv))
    out, err = capsys.readouterr()
    return code, out, err


def _report(capsys, *argv):
    code, out, _ = _run(capsys, *argv)
    assert code == 0, out
    return out


# ---------------------------------------------------------------------------
# the verb exists and is routed (the billed-turn guard)
# ---------------------------------------------------------------------------

def test_the_command_is_a_real_subcommand_so_it_is_not_a_chat_prompt():
    parser = cli.build_parser()
    known = cli._subcommand_names(parser)
    assert "scoreboard" in known, (
        "'scoreboard' is not a subcommand, so the router would prepend "
        "'chat' and the question would be answered by a billed model turn")
    # And the router leaves it exactly as typed.
    assert cli._route_argv(["scoreboard", "--since", "7d"], known) == [
        "scoreboard", "--since", "7d"]


def test_the_parser_binds_the_report_function():
    args = cli.build_parser().parse_args(["scoreboard"])
    assert args.func is cli._run_scoreboard_subcommand
    assert args.since == ""


# ---------------------------------------------------------------------------
# the counters are the store's own numbers
# ---------------------------------------------------------------------------

def test_each_counter_is_read_from_the_store_that_holds_it(_own_state,
                                                           capsys):
    """Two models, three stores, exact counts -- and the populations named."""
    # model-a: 3 outcome turns (1 FAIL empty_turn), 2 metric rows
    #          (1 silent, 1 as the reviewer role), 2 sessions (1 loop, 1 done)
    _outcome(_own_state, model="model-a", verdict="PASS")
    _outcome(_own_state, model="model-a", verdict="PASS")
    _outcome(_own_state, model="model-a", verdict="FAIL",
             error_type="empty_turn")
    _metric(_own_state, model="model-a", silent=True)
    _metric(_own_state, model="model-a", role="code-reviewer")
    _manifest(_own_state, model="model-a", termination="no_progress_loop")
    _manifest(_own_state, model="model-a", termination="end_turn")
    # model-b: one clean outcome, one metric row, one session that ended in
    # the identical-error abort.
    _outcome(_own_state, model="model-b", verdict="PASS")
    _metric(_own_state, model="model-b")
    _manifest(_own_state, model="model-b",
              termination="consecutive_identical_errors")

    code, out, err = _run(capsys, "scoreboard", "--json")
    assert code == 0, err
    data = json.loads(out)
    a = data["models"]["model-a"]
    assert a["turns"] == 3
    assert a["failed"] == 1
    assert a["error_types"] == {"empty_turn": 1}
    assert a["metric_rows"] == 2          # its OWN denominator, not turns
    assert a["silent_ends"] == 1
    assert a["sessions"] == 2             # sessions, not turns
    assert a["no_progress_loop"] == 1
    assert a["identical_rounds"] == 0
    assert a["roles"] == {"(generalist)": 1, "code-reviewer": 1}

    b = data["models"]["model-b"]
    assert b["turns"] == 1 and b["failed"] == 0
    assert b["identical_rounds"] == 1
    assert b["no_progress_loop"] == 0


def test_the_loop_stops_are_not_folded_into_one_number(_own_state, capsys):
    """The two loop reasons get a column each: they call for opposite fixes.

    ``no_progress_loop`` is the model repeating a SUCCESSFUL call; the
    identical-error abort is the model repeating a FAILING one. A report
    that summed them would say "4 loops" and leave the reader unable to
    tell a steering problem from a tool-schema problem.
    """
    for reason in ("no_progress_loop", "no_progress_loop",
                   "consecutive_identical_errors"):
        _manifest(_own_state, model="m", termination=reason)
    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["models"]["m"]["no_progress_loop"] == 2
    assert data["models"]["m"]["identical_rounds"] == 1


def test_a_refused_provider_key_is_not_a_failed_turn(_own_state, capsys):
    """outcome_tracker's own rule, applied by the report.

    A turn the provider refused before any work (an expired key, an
    unreachable endpoint) says nothing about the task. Counted, an expired
    key became "0% pass rate" in the next session's briefing once already
    (outcome_tracker.NOT_A_TASK_ERRORS).
    """
    _outcome(_own_state, model="m", verdict="PASS")
    _outcome(_own_state, model="m", verdict="FAIL",
             error_type="AuthenticationError")
    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["models"]["m"]["turns"] == 1
    assert data["models"]["m"]["failed"] == 0
    assert "AuthenticationError" not in data["models"]["m"]["error_types"]


def test_the_window_excludes_older_rows_and_says_so(_own_state, capsys):
    """A window that silently reported the whole store would be wrong once.

    The model's old rows must not appear under its name at all, and a model
    with ONLY old rows must not appear as a row of zeros.
    """
    _outcome(_own_state, model="recent", minutes_ago=1)
    _outcome(_own_state, model="old", minutes_ago=60 * 24 * 30)
    _metric(_own_state, model="recent", minutes_ago=1)
    _metric(_own_state, model="old", minutes_ago=60 * 24 * 30)
    _manifest(_own_state, model="recent", minutes_ago=1,
              termination="end_turn")
    _manifest(_own_state, model="old", minutes_ago=60 * 24 * 30,
              termination="no_progress_loop")

    data = json.loads(_report(capsys, "scoreboard", "--since", "2d", "--json"))
    assert set(data["models"]) == {"recent"}
    assert data["models"]["recent"]["turns"] == 1
    assert data["models"]["recent"]["no_progress_loop"] == 0


def test_an_session_without_a_termination_is_counted_not_guessed(
        _own_state, capsys):
    """A record that does not say how the turn ended must say that.

    run_manifest names an absent termination ``unresolved``. Reading it as
    "done" is the defect the manifest exists to prevent, so it is counted
    apart and printed.
    """
    _manifest(_own_state, model="m", termination="")
    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["models"]["m"]["unterminated_sessions"] == 1
    assert data["models"]["m"]["other_terminations"] == 0
    text = _report(capsys, "scoreboard")
    assert "no termination" in text


# ---------------------------------------------------------------------------
# the table states its populations (an empty table is not a clean run)
# ---------------------------------------------------------------------------

def test_an_empty_store_says_so_instead_of_printing_zeros(capsys):
    out = _report(capsys, "scoreboard")
    assert "No turn records" in out
    assert "not a clean run" in out


def test_the_table_names_which_store_each_column_comes_from(_own_state,
                                                            capsys):
    _outcome(_own_state, model="m", verdict="PASS")
    _metric(_own_state, model="m")
    _manifest(_own_state, model="m", termination="no_progress_loop")
    out = _report(capsys, "scoreboard")
    assert "outcome_history.jsonl" in out
    assert "agent_metrics.jsonl" in out
    assert "per SESSION" in out
    # The model is named and the counts are on its line.
    line = next(ln for ln in out.splitlines() if ln.startswith("m "))
    assert "1" in line


def test_no_message_content_reaches_the_report(_own_state, capsys):
    """Counts only: the task text is in the store and must not be printed.

    The outcome log's ``task`` field is the first 200 chars of what the
    person asked. A report that echoed it would put their prompt on a
    shared screen -- and into anything the report is pasted into.
    """
    from datetime import datetime
    secret = "please reconcile the invoice for project-nightjar"
    with (_own_state / "outcome_history.jsonl").open("a",
                                                     encoding="utf-8") as fh:
        fh.write(json.dumps({
            "task": secret, "provider": "p", "model": "m", "mode": "solo",
            "verdict": "FAIL", "cost_usd": 0.0, "cost_usd_delta": 0.0,
            "duration_s": 1.0, "retries": 0, "denied_commands": [],
            "error_type": "empty_turn", "task_class": "",
            "timestamp": datetime.now().isoformat()}) + "\n")
    for argv in (("scoreboard",), ("scoreboard", "--json")):
        out = _report(capsys, *argv)
        assert "nightjar" not in out
        assert "invoice" not in out


def test_a_bad_since_is_refused_and_does_not_report_anything(capsys):
    code, out, err = _run(capsys, "scoreboard", "--since", "banana")
    assert code == 2, out
    assert "cannot parse" in err
    assert "scoreboard (" not in out


def test_a_store_the_report_could_not_reach_is_named(_own_state, capsys,
                                                     monkeypatch):
    """A zero over a store nobody read is not a measurement of it.

    ``agent_metrics._LOG_PATH`` is bound to the home directory at import
    time, so ``DELFIN_STATE`` moves the other two stores and leaves this
    one behind. The test above redirects it explicitly; a real run cannot,
    and then the metric column is 0 for a reason the reader must be told --
    otherwise "silent 0" reads as "nothing ended silently", which is the
    exact confusion this report exists to remove.

    The store is moved outside the root deliberately, so the case is not a
    hypothetical: it is the shipped behaviour when someone runs under
    ``DELFIN_STATE``.
    """
    from delfin.agent import agent_metrics

    monkeypatch.setattr(
        agent_metrics, "_LOG_PATH",
        _own_state.parent / "elsewhere" / "agent_metrics.jsonl")
    _outcome(_own_state, model="m", verdict="PASS")
    text = _report(capsys, "scoreboard")
    assert "NOT READ" in text
    assert "agent_metrics.jsonl" in text
    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["stores_outside_root"] == ["agent_metrics.jsonl"]


def test_every_store_inside_the_root_names_nothing(_own_state, capsys):
    """The control: the normal case must not print the warning."""
    _outcome(_own_state, model="m", verdict="PASS")
    text = _report(capsys, "scoreboard")
    assert "NOT READ" not in text
    data = json.loads(_report(capsys, "scoreboard", "--json"))
    assert data["stores_outside_root"] == []
