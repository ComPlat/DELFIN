"""The moved session/messages handlers still DO what they say.

The land duty's mutant gate flipped each ``if`` of ``cmd_messages`` and
``cmd_session`` (``negate_condition``, 12 mutants) and every one
survived: the bundle tested parsing and the new ``train`` verb, never
the moved handlers' behaviour. These tests drive ``cli.main`` — the
real entry point — through every branch and assert the OUTPUT the
branch exists for, so flipping the condition changes the answer.

Machine-independent by construction: the session store, the messages
inbox and the trace/metrics directories are redirected to ``tmp_path``
through the same module sinks the exporter tests redirect
``tests/test_tool_trace.py``; the credential store is pinned empty and
the exporter's identity surface to a fake one. No real account, home
path or host is read or written.

Red on the base (origin/main) for the reason named: there the handlers
live inline in ``cli.py`` and the actions parse there too, so the
 behavioural assertions pass on both trees — the mutant-killing value
on the branch is that the conditions now sit in ``cli_session.py``
(delfin/agent/cli_session.py lines 98-181), where the gate applied
them, and the base carries no ``session train`` verb at all (the
export test is red-by-absence there).
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import cli, session_messages, session_store


@pytest.fixture()
def inbox(tmp_path, monkeypatch):
    """A redirected messages inbox + receipts store."""
    d = tmp_path / "inbox"
    d.mkdir()
    monkeypatch.setattr(session_messages, "_DIR", d)
    return d


@pytest.fixture()
def store(tmp_path, monkeypatch):
    """A redirected session store."""
    d = tmp_path / "agent_sessions"
    d.mkdir()
    monkeypatch.setattr(session_store, "_SESSIONS_DIR", d)
    return d


def _write_session_file(store, sid, *, updated_at, **extra):
    rec = {"session_id": sid, "engine_messages": [],
           "model": "m", "workspace": "", "updated_at": updated_at}
    rec.update(extra)
    (store / f"{sid}.json").write_text(json.dumps(rec), encoding="utf-8")
    return rec


def _run(argv):
    return cli.main(argv)


# ---------------------------------------------------------------------------
# cmd_messages — the --from boundary (cli_session.py 98-116)
# ---------------------------------------------------------------------------

def test_messages_ls_empty_with_no_key_says_nothing_to_see(capsys):
    """``messages ls`` without a key sees NOTHING (the --from boundary).

    Kills the mutant on ``if args.messages_action == "ls"`` (line 98):
    flipped, the ls branch never runs and the command falls through to
    the unknown-action error (exit 2) instead of the boundary answer."""
    assert _run(["messages", "ls"]) == 0
    assert "(nothing to see)" in capsys.readouterr().out


def test_messages_ls_with_a_key_and_no_rows_says_no_messages(capsys, inbox):
    """A key that owns no rows answers '(no messages)'.

    Kills the mutant on ``if not rows`` (line 100): flipped, the empty
    branch never prints and the row loop runs over nothing — no marker
    at all."""
    assert _run(["messages", "ls", "--from", "k-fixture"]) == 0
    assert "(no messages)" in capsys.readouterr().out


def test_messages_status_with_an_empty_id_is_refused(capsys, inbox):
    """``messages status ""`` is refused with exit 2.

    Kills the mutant on ``if not mid`` (line 109): flipped, the guard
    never fires and ``status("")`` answers ``unknown`` — the CLI would
    swallow a malformed ask instead of naming it."""
    assert _run(["messages", "status", "", "--from", "k-fixture"]) == 2
    assert "ERROR: message_id is required" in capsys.readouterr().err


def test_messages_status_of_an_unknown_id_answers_unknown(capsys, inbox):
    """An ask about an unknown id prints ``unknown`` — the boundary that
    never reveals whether a message exists.

    Kills the mutant on ``if args.messages_action == "status"``
    (line 107): flipped, the status branch never runs and the command
    falls through to the unknown-action error instead of printing."""
    assert _run(["messages", "status", "no-such-id",
                 "--from", "k-fixture"]) == 0
    assert capsys.readouterr().out.strip() == "unknown"


def test_messages_unknown_action_is_refused_by_the_parser(capsys):
    """``messages`` has exactly two actions; argparse refuses a third.

    Control on both trees: the handler's own unknown-action fall-through
    is unreachable through the CLI — the parser is the layer that runs
    (rule: enforce at the layer that runs)."""
    with pytest.raises(SystemExit):
        _run(["messages", "frobnicate"])
    assert "invalid choice" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# cmd_session — ls / search / export / train (cli_session.py 120-186)
# ---------------------------------------------------------------------------

def test_session_ls_empty_store_says_no_saved_sessions(capsys, store):
    """``session ls`` on an empty store answers '(no saved sessions)'.

    Kills the mutant on ``if not rows`` (line 122): flipped, the empty
    branch never prints and the listing loop runs over nothing."""
    assert _run(["session", "ls"]) == 0
    assert "(no saved sessions)" in capsys.readouterr().out


def test_session_ls_lists_rows_with_id(capsys, store):
    """``session ls`` lists one row per session with its id.

    Kills the mutant on ``if args.session_action == "ls"`` (line 98's
    session twin, line 97): flipped, the listing branch never runs and
    nothing is printed."""
    _write_session_file(store, "s-1", updated_at=1_000_000)
    assert _run(["session", "ls", "--limit", "3"]) == 0
    assert "s-1" in capsys.readouterr().out


def test_session_search_with_an_empty_query_is_refused(capsys, store):
    """``session search ""`` is refused with exit 2.

    Kills the mutant on ``if not args.query`` (line 133): flipped, the
    guard never fires and the scan runs with an empty pattern over every
    stored session instead of naming the malformed ask."""
    assert _run(["session", "search", ""]) == 2
    assert "ERROR: query is required" in capsys.readouterr().err


def test_session_search_scans_message_content_and_names_misses(
                                    capsys, store):
    """``session search`` matches message content and names a miss.

    Kills the mutant on ``if q in str(m.get("content", "").lower())``
    (line 141): flipped, nothing ever matches and no hit row is ever
    printed. Kills the mutant on ``if not hits`` (line 147): flipped,
    the miss marker is never printed."""
    _write_session_file(store, "s-2", updated_at=1_000_000,
                        chat_messages=[{"role": "user",
                                        "content": "needle in here"}])
    assert _run(["session", "search", "needle"]) == 0
    out = capsys.readouterr().out
    assert "s-2" in out and "msg#" in out
    assert _run(["session", "search", "nothing-like-this"]) == 0
    assert "(no matches for 'nothing-like-this')" in capsys.readouterr().out


def test_session_export_latest_refuses_an_empty_store(capsys, store):
    """``session export latest`` on an empty store is refused, exit 1.

    Kills the mutant on ``if sid == "latest"`` (line 153): flipped, the
    resolution never runs and the CLI asks the store for a session
    literally named ``latest``. Kills the mutant on ``if not row``
    (line 155): flipped, the empty-store guard never fires and the
    command reads ``row["session_id"]`` of None."""
    assert _run(["session", "export", "latest"]) == 1
    assert "ERROR: no saved sessions to export" in capsys.readouterr().err


def test_session_export_of_a_missing_session_is_refused(capsys, store):
    """``session export ghost`` is refused, exit 1 — no silent export of
    nothing.

    Kills the mutant on ``if data is None`` (line 160): flipped, None
    reaches ``export_session_to_file`` and the CLI crashes mid-export
    instead of naming the missing session."""
    assert _run(["session", "export", "ghost"]) == 1
    assert "not found" in capsys.readouterr().err


def test_session_train_json_flag_prints_the_card_as_json(tmp_path, store,
                                                         capsys,
                                                         monkeypatch):
    """``session train --json`` prints the data card as ONE JSON object.

    Kills the mutant on ``if args.json`` (line 181): flipped, the flag
    is silently dropped and the CLI prints the prose summary — the
    machine-readable surface a pipeline reads would be gone."""
    from delfin.agent import (tool_trace, training_export, turn_metrics,
                              web_tools)
    out = tmp_path / "export"
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: ())
    monkeypatch.setattr(training_export, "identity_surface",
                        lambda: {"home": "/home/exampleuser",
                                 "account": "exampleuser", "host": ""})
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "traces")
    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "metrics")
    assert _run(["session", "train", "--out", str(out),
                 "--sessions-root", str(store), "--json"]) == 0
    card = json.loads(capsys.readouterr().out)
    assert "counts" in card


def test_session_unknown_action_is_refused_by_the_parser(capsys, store):
    """``session`` has exactly ls/search/export/train; argparse refuses
    a third. Control on both trees: the handler's own unknown-action
    fall-through is unreachable through the CLI — the parser is the
    layer that runs."""
    with pytest.raises(SystemExit):
        _run(["session", "frobnicate"])
    assert "invalid choice" in capsys.readouterr().err
