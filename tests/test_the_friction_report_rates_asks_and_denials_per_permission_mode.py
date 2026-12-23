"""The friction report gives one number per permission mode: asks and
denials per 100 audited calls, bucketed by kind.

The audit log is the only store that names the permission mode: the
turn metrics' ``mode`` is the engine mode (solo / dashboard / ...). So
the population of a rate is the audited calls of one permission mode in
the window -- one record without an ``event``, one per ``apply_patch``
call, a dialog record not being a call -- and the numerator is the
approval dialogs asked (``event: dialog``, not the ``by: changed``
record of an already-changed command, by ``kind``) or the records whose
decision is ``denied`` (by the bucket key ``buckets`` already uses).

A record whose ``mode`` is not one of the five permission modes (hook,
trust, process_budget, auto_install, sandbox, mode-less undo) is still
in ``actions``/``refusals_by_mode``/``buckets`` but is never a
per-mode row.

A mode with no call in the window has NO rate: ``None``, never 0.0.

The log is written with ``audit_log.append`` -- the product writer, hash
chain and all -- into a temporary home, and read through the CLI entry
point ``delfin.agent.cli.main(["friction", ...])``.
"""
from __future__ import annotations

import json
import time

import pytest

from delfin.agent import audit_log, cli, friction_report

SECRET = "the person's private message 4711"
PATHLIKE = "/tmp/c4fricti-private/notes.txt"
WATCHER_REASON = (
    "'bash' (set -o pipefail; pytest -q -k '{s}' 2>&1 | tail -3) was not "
    "run: the action watcher (the model's second opinion behind the "
    "permission rules) could not judge it -- the confirming model could "
    "not answer, so the action needs two families to allow and asks."
).format(s=SECRET)
DENY_REASON = (
    "command rejected by deny-pattern '(?:sudo\\s+)?git\\s+stash\\b': "
    "refusing to run."
)


def _iso(ts: float) -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(ts))


def _write_home(tmp_path, now: float):
    """A home whose audit.log carries every shape the report counts,
    appended through the product's own writer."""
    home = tmp_path / "home"
    log = home / ".delfin" / "audit.log"
    recs = [
        # default: 3 calls (1 of them denied), 2 asks of kind bash.
        {"ts": _iso(now - 3600), "tool": "bash", "decision": "ok",
         "mode": "default", "command": f"echo {SECRET}"},
        {"ts": _iso(now - 3500), "tool": "write_file", "decision": "ok",
         "mode": "default", "path": PATHLIKE},
        {"ts": _iso(now - 3400), "tool": "bash", "decision": "ok",
         "mode": "default", "command": "pytest -q tests/a.py"},
        {"ts": _iso(now - 3300), "tool": "bash", "decision": "denied",
         "mode": "default", "command": f"pytest -q -k '{SECRET}'",
         "reason": WATCHER_REASON},
        {"ts": _iso(now - 3200), "event": "dialog", "decision": "dialog",
         "tool": "bash", "kind": "bash", "answer": "approved",
         "mode": "default", "subject": f"echo {SECRET}"},
        {"ts": _iso(now - 3100), "event": "dialog", "decision": "dialog",
         "tool": "bash", "kind": "bash", "answer": "denied",
         "mode": "default", "subject": f"cat {PATHLIKE}"},
        # acceptEdits: 4 calls, 1 ask of kind write, no denial.
        *[{"ts": _iso(now - 3000 + i * 10), "tool": "write_file",
           "decision": "ok", "mode": "acceptEdits", "path": PATHLIKE}
          for i in range(4)],
        {"ts": _iso(now - 2900), "event": "dialog", "decision": "dialog",
         "tool": "write_file", "kind": "write", "answer": "approved",
         "mode": "acceptEdits", "subject": PATHLIKE},
        # plan: a dialog, and NO call at all in the window -> no rate.
        {"ts": _iso(now - 2800), "event": "dialog", "decision": "dialog",
         "tool": "write_file", "kind": "plan", "answer": "answered",
         "mode": "plan", "subject": PATHLIKE},
        # bypassPermissions: 1 call, denied with the deny-pattern reason.
        {"ts": _iso(now - 2700), "tool": "bash", "decision": "denied",
         "mode": "bypassPermissions", "command": "git stash",
         "reason": DENY_REASON},
        # Outside the 7d window: must not count in any mode.
        {"ts": _iso(now - 40 * 86400), "tool": "bash", "decision": "denied",
         "mode": "default", "command": "git stash", "reason": DENY_REASON},
        {"ts": _iso(now - 40 * 86400), "event": "dialog",
         "decision": "dialog", "tool": "bash", "kind": "bash",
         "answer": "denied", "mode": "default", "subject": "ls"},
    ]
    for rec in recs:
        audit_log.append(rec)
    # The writer ran: the appended lines went to this home's log.
    lines = log.read_text().splitlines()
    assert len(lines) == len(recs), (log, lines[:2])
    return home


@pytest.fixture
def synthetic_home(tmp_path, monkeypatch, capsys):
    """(tmp_path, monkeypatch, capsys) with the audit log redirected."""
    now = time.time()
    home = tmp_path / "home"
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setenv("HOME", str(home))
    _write_home(tmp_path, now)
    return home


def _cli_json(capsys, *extra, parse=True):
    rc = cli.main(["friction", "--since", "7d", *extra])
    out = capsys.readouterr().out
    assert rc == 0, out
    return json.loads(out) if parse else out


def test_the_report_states_asks_and_denials_per_100_calls_for_each_mode(
        synthetic_home, capsys):
    data = _cli_json(capsys, "--json")
    per_mode = data["per_mode"]
    default = per_mode["default"]
    assert (default["calls"], default["asks"], default["denials"]) == (4, 2, 1)
    # 2 asks over 4 calls = 50.0 per 100; 1 denial over 4 calls = 25.0.
    assert default["asks_per_100"] == 50.0
    assert default["denials_per_100"] == 25.0
    accept = per_mode["acceptEdits"]
    assert (accept["calls"], accept["asks"], accept["denials"]) == (4, 1, 0)
    # 1 ask over 4 calls = 25.0; a count of zero IS a rate of 0.0 here.
    assert accept["asks_per_100"] == 25.0
    assert accept["denials_per_100"] == 0.0
    bypass = per_mode["bypassPermissions"]
    assert (bypass["calls"], bypass["denials"]) == (1, 1)
    assert bypass["denials_per_100"] == 100.0
    # The out-of-window record did not count in default.
    assert default["denials"] == 1


def test_a_mode_with_no_call_has_no_rate_rather_than_zero(
        synthetic_home, capsys):
    data = _cli_json(capsys, "--json")
    plan = data["per_mode"]["plan"]
    assert plan["calls"] == 0
    assert plan["asks"] == 1
    assert plan["asks_per_100"] is None
    assert plan["denials_per_100"] is None


def test_denials_are_bucketed_by_the_existing_bucket_and_asks_by_dialog_kind(
        synthetic_home, capsys):
    data = _cli_json(capsys, "--json")
    default = data["per_mode"]["default"]
    assert default["asks_by_kind"] == {"bash": 2}
    assert default["denials_by_kind"] == {"watcher_unavailable": 1}
    assert data["per_mode"]["acceptEdits"]["asks_by_kind"] == {"write": 1}
    assert data["per_mode"]["bypassPermissions"]["denials_by_kind"] == {
        "deny_pattern": 1}
    assert data["per_mode"]["plan"]["asks_by_kind"] == {"plan": 1}
    # The bucket key is the one the ranked buckets already use.
    keys = {b["key"]: b["count"] for b in data["buckets"]}
    assert keys["watcher_unavailable"] == 1 and keys["deny_pattern"] == 1


def test_the_text_report_shows_the_per_mode_rates_and_no_command_text(
        synthetic_home, capsys):
    out = _cli_json(capsys, parse=False)
    assert "Per permission mode" in out
    assert "default: 4 call(s), asks 2 (50.0/100), denials 1 (25.0/100)" in out
    assert "asks by kind: bash×2" in out
    assert "denials by bucket: watcher_unavailable×1" in out
    assert SECRET not in out and PATHLIKE not in out
    # A mode without a call is not printed as a 0.0/100 line.
    assert "plan: 0 call(s)" not in out


def test_the_report_serialises_no_command_or_path_text(
        synthetic_home, capsys):
    raw = _cli_json(capsys, "--json", parse=False)
    assert "per_mode" in json.loads(raw)
    assert SECRET not in raw
    assert PATHLIKE not in raw
    assert "echo " not in raw


def test_control_the_existing_report_fields_are_unchanged(
        synthetic_home, capsys):
    """Control: the fields the report already carried read the same on the
    base (where per_mode does not exist) and on the branch."""
    data = _cli_json(capsys, "--json")
    assert data["actions"] == 9, "a dialog is not an action"
    assert data["dialogs"]["count"] == 4
    assert data["refusals_by_mode"] == {
        "default": 1, "bypassPermissions": 1}


def test_an_absent_store_says_absent_not_quiet(tmp_path, monkeypatch, capsys):
    """A window over a missing audit store is not a quiet week: the report
    counts 0 log files and says the store is absent, so a fresh or hidden
    home is never read as zero friction."""
    monkeypatch.setenv("HOME", str(tmp_path / "empty-home"))
    data = _cli_json(capsys, "--json")
    assert data["log_files"] == 0
    assert data["per_mode"] == {}
    text = _cli_json(capsys, parse=False)
    assert "store is absent" in text


def test_the_window_reports_the_log_files_it_read(synthetic_home, capsys):
    """When the store is there the count is 1, and the absent line is not
    printed -- the two verdicts stay tellable apart."""
    data = _cli_json(capsys, "--json")
    assert data["log_files"] == 1
    # The CLI prints collect()'s dict: same keys, so a field added or dropped
    # in the report is seen here and not only in the JSON text.
    assert set(data) == set(friction_report.collect(since_s=7 * 86400))
    text = _cli_json(capsys, parse=False)
    assert "store is absent" not in text


def test_one_call_per_apply_patch_and_no_row_for_a_non_permission_mode(
        tmp_path, monkeypatch, capsys):
    """The record shapes the product really writes, each once.

    ``_audit_call`` writes one ``apply_patch`` record per touched file
    (api_client.py:19241) and a ``bash_background`` launch record plus an
    ``event: completed`` record (api_client.py:19289); hooks, workspace
    trust, the process budget, cluster installs and the sandbox route
    write their own ``mode`` (hook, trust, process_budget, auto_install,
    firejail) and an undo record has none. Only a real permission-mode
    row may appear in ``per_mode``, and each call counts once.
    """
    now = time.time()
    home = tmp_path / "home"
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setenv("HOME", str(home))
    t_patch = _iso(now - 3600)
    recs = [
        # One apply_patch call touching two files: two records, one call.
        {"ts": t_patch, "tool": "apply_patch", "decision": "ok",
         "mode": "default", "session_id": "s1", "path": PATHLIKE},
        {"ts": t_patch, "tool": "apply_patch", "decision": "ok",
         "mode": "default", "session_id": "s1", "path": PATHLIKE + ".2"},
        # bash_background: the launch record and its completion record.
        {"ts": _iso(now - 3500), "tool": "bash_background",
         "decision": "ok", "mode": "default", "session_id": "s1",
         "command": "pytest -q tests/a.py"},
        {"ts": _iso(now - 3490), "tool": "bash_background",
         "decision": "ok", "mode": "default", "session_id": "s1",
         "command": "pytest -q tests/a.py", "job_id": "j1",
         "exit_code": 0, "event": "completed",
         "observed_by": "bash_status"},
        {"ts": _iso(now - 3400), "tool": "bash", "decision": "ok",
         "mode": "default", "command": "pytest -q tests/b.py"},
        # by: changed is a run of an already-changed command, not an ask.
        {"ts": _iso(now - 3300), "event": "dialog", "decision": "dialog",
         "tool": "bash", "answer": "approved", "by": "changed",
         "mode": "default", "subject": f"echo {SECRET}"},
        # The one real question of the window.
        {"ts": _iso(now - 3200), "event": "dialog", "decision": "dialog",
         "tool": "bash", "kind": "bash", "answer": "approved",
         "by": "terminal", "mode": "default",
         "subject": f"echo {SECRET}"},
        # Non-permission modes: counted nowhere in per_mode.
        {"ts": _iso(now - 3100), "tool": "hook", "decision": "denied",
         "mode": "hook", "command": "[PreToolUse] x",
         "reason": "blocked by hook: no"},
        {"ts": _iso(now - 3050), "tool": "workspace_trust",
         "decision": "denied", "mode": "trust", "path": PATHLIKE,
         "reason": "blocked: untrusted workspace"},
        {"ts": _iso(now - 3000), "tool": "process_budget",
         "decision": "block", "mode": "process_budget",
         "reason": "process count over the budget"},
        {"ts": _iso(now - 2950), "tool": "cluster_install",
         "decision": "allow", "mode": "auto_install", "path": PATHLIKE,
         "reason": "install x"},
        {"ts": _iso(now - 2900), "tool": "bash", "decision": "denied",
         "mode": "firejail", "command": "git stash",
         "reason": DENY_REASON, "route": "approval_runner"},
        {"ts": _iso(now - 2850), "tool": "undo_changes",
         "decision": "ok", "path": PATHLIKE, "session_id": "s1"},
        # One real denial in a permission mode.
        {"ts": _iso(now - 2800), "tool": "bash", "decision": "denied",
         "mode": "default", "command": "git stash",
         "reason": DENY_REASON},
    ]
    for rec in recs:
        audit_log.append(rec)
    data = _cli_json(capsys, "--json")
    per_mode = data["per_mode"]
    # Only real permission modes get a row; no "?", "hook" or "trust".
    assert set(per_mode) == {"default"}
    default = per_mode["default"]
    # apply_patch (1) + bash_background (1) + bash ok (1) + bash denied (1).
    assert (default["calls"], default["asks"], default["denials"]) == (4, 1, 1)
    assert default["asks_per_100"] == 25.0
    assert default["denials_per_100"] == 25.0
    assert default["asks_by_kind"] == {"bash": 1}
    # The non-permission records are still counted where they belong.
    assert data["refusals_by_mode"]["hook"] == 1
    assert data["refusals_by_mode"]["trust"] == 1
    assert data["refusals_by_mode"]["firejail"] == 1
    keys = {b["key"]: b["count"] for b in data["buckets"]}
    assert keys["deny_pattern"] == 2


def test_the_changed_run_dialog_shape_is_not_an_ask(tmp_path, monkeypatch,
                                                   capsys):
    """``terminal_confirm.audit_changed_run`` writes a dialog record with
    ``by: changed``, ``answer: approved`` and no ``kind`` for a command the
    person had already changed: no new question, so not an ask."""
    home = tmp_path / "home"
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setenv("HOME", str(home))
    audit_log.append({"tool": "bash", "decision": "ok", "mode": "default",
                      "command": "ls", "session_id": "s1"})
    # The exact shape audit_changed_run appends (no mode, no kind).
    audit_log.append({"subject": "ls", "reason": "", "event": "dialog",
                      "session_id": "s1", "session_key": "k",
                      "tool": "bash", "answer": "approved",
                      "by": "changed"})
    data = _cli_json(capsys, "--json")
    assert data["per_mode"]["default"]["asks"] == 0
    assert "?" not in data["per_mode"]
    assert data["dialogs"]["count"] == 1


def test_an_absent_store_still_says_absent_beside_slow_turns(
        tmp_path, monkeypatch, capsys):
    """A window with a slow turn and no audit log still says the store is
    absent -- the absent line is not hidden by a non-empty bucket list."""
    home = tmp_path / "home"
    metrics = home / ".delfin" / "agent_metrics.jsonl"
    metrics.parent.mkdir(parents=True, exist_ok=True)
    metrics.write_text(json.dumps({
        "ts": _iso(time.time() - 600), "model": "m-slow",
        "duration_s": 400.0, "session_id": "s1"}) + "\n")
    monkeypatch.setenv("HOME", str(home))
    data = _cli_json(capsys, "--json")
    assert data["log_files"] == 0
    assert any(b["key"] == "slow_turns" for b in data["buckets"])
    text = _cli_json(capsys, parse=False)
    assert "Turns of five minutes or more" in text
    assert "store is absent" in text
