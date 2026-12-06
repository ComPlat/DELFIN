"""A guard that could not run does not pass the answer through.

Two handlers on the way out of a turn reported success by doing nothing:

* ``output_guard.run_output_guards`` caught a raising ``_redact_secrets``
  and returned ``guarded = text`` -- the FINAL ANSWER, unredacted, into the
  transcript and every consumer of it (context replay, session files,
  subagent reports).
* ``audit_log._read_anchor`` returned only ``None``, so "this log carries no
  anchor" and "the trust store could not be read" were one answer, and
  ``verify`` called a log intact because the store that could have shown it
  was cut was unreadable.

Both are driven through their product entry point: the engine's own turn
(``repl.run_turn``) for the answer, ``audit_log.verify`` for the log. The
redactor and the store are replaced in-process; nothing real is touched.
"""
from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from delfin.agent import audit_log
from delfin.agent import output_guard as OG
from delfin.agent import repl as R
from delfin.agent.engine import AgentEngine

from tests.test_t2_engine_fresh_start import _pack_tree

SECRET = "sk-" + "live-" + "a1B2c3D4e5F6g7H8i9J0kLmN"


@pytest.fixture
def home(tmp_path, monkeypatch):
    root = tmp_path / "home"
    root.mkdir()
    monkeypatch.setattr(Path, "home", lambda: root)
    yield root


class _AnsweringClient:
    """One turn that answers with a credential in its text."""

    def __init__(self, answer):
        self.answer = answer

    def stream_message(self, *, messages, system="", max_tokens=0, **kw):
        yield SimpleNamespace(type="text_delta", text=self.answer)
        yield SimpleNamespace(type="message_delta", input_tokens=20,
                              output_tokens=5, cost_usd=0.0,
                              stop_reason="end_turn", text="")


def _engine(tmp_path, answer):
    pack = _pack_tree(tmp_path / "pack_root")
    client = _AnsweringClient(answer)
    with patch("delfin.agent.engine.create_client", return_value=client):
        engine = AgentEngine(repo_dir=pack, backend="cli", mode="quick",
                             pack_dir=pack)
    engine.client = client
    engine.backend = "api"
    return engine


def _turn(tmp_path, answer):
    engine = _engine(tmp_path, answer)
    R.run_turn(engine, "print the token", sink=lambda item: None)
    return [m for m in engine.messages if m.get("role") == "assistant"]


# ---------------------------------------------------------------------------
# The final answer
# ---------------------------------------------------------------------------

def test_a_raising_shape_scan_does_not_store_the_answer_unredacted(
        home, tmp_path, monkeypatch):
    """The defect: the raw answer went into the transcript."""

    def boom(text, findings, failed=None):
        raise RuntimeError("shape scan exploded")

    monkeypatch.setattr(OG, "_redact_secrets", boom)
    stored = _turn(tmp_path, f"the token is {SECRET} — keep it safe")

    assert stored, "the turn answered"
    text = " ".join(str(m.get("content") or "") for m in stored)
    assert SECRET not in text, (
        "a redaction that could not run stored the answer verbatim")
    assert OG.WITHHELD in text


def test_a_working_redactor_still_redacts_the_answer(home, tmp_path):
    """The control: the same turn, the real redactor."""
    stored = _turn(tmp_path, f"the token is {SECRET} — keep it safe")
    text = " ".join(str(m.get("content") or "") for m in stored)
    assert SECRET not in text
    assert "[redacted:" in text
    assert OG.WITHHELD not in text


def test_a_pass_that_raises_is_named_and_the_answer_withheld():
    """One shape pass raising is reported, not silently skipped.

    The real ``_SECRET_CHECKS`` order is kept and one entry's pattern is
    replaced by an object whose ``sub`` raises -- what a broken regex or an
    exhausted backtracking budget looks like from ``_redact``.
    """

    class _Boom:
        def sub(self, repl, text):
            raise RuntimeError("this pass cannot run")

    real = OG._SECRET_CHECKS
    broken = [(_Boom(),) + tuple(entry[1:]) for entry in real]
    try:
        OG._SECRET_CHECKS = broken
        result = OG.run_output_guards(f"token {SECRET}", config={})
    finally:
        OG._SECRET_CHECKS = real

    assert result.text == OG.WITHHELD, (
        "a pass that did not run still let the answer through")
    checks = [f.get("check") for f in result.findings]
    assert "secret_redaction_failed" in checks, checks


# ---------------------------------------------------------------------------
# The audit log's tamper check
# ---------------------------------------------------------------------------

def _written_log(tmp_path):
    path = tmp_path / "audit.log"
    audit_log.append({"tool": "bash", "decision": "allowed",
                      "command": "ls"}, log_path=path)
    return path


def test_an_unreadable_anchor_store_is_not_an_intact_log(
        tmp_path, monkeypatch):
    """The defect: ``_read_anchor`` swallowed the error, so the one check
    that shows a cut tail came back as "no anchor" and the log was intact."""
    from delfin.agent import trust_store

    path = _written_log(tmp_path)

    def boom(_name, **_kw):
        raise RuntimeError("trust store unreadable")

    monkeypatch.setattr(trust_store, "read_record", boom)
    report = audit_log.verify(path)
    assert report["ok"] is False, (
        "a tamper check that could not run reported the log intact")
    kinds = [p.get("kind") for p in report["problems"]]
    assert "anchor" in kinds, report["problems"]
    detail = " ".join(str(p.get("detail")) for p in report["problems"])
    assert "RuntimeError" in detail


def test_a_log_with_no_anchor_at_all_is_still_not_a_problem(tmp_path):
    """The control: an absent anchor stays "not checked", not "tampered"."""
    path = _written_log(tmp_path)
    report = audit_log.verify(path)
    assert report["ok"] is True, report["problems"]


# ---------------------------------------------------------------------------
# The same check against a real anchor file the store cannot read
# ---------------------------------------------------------------------------
#
# ``trust_store.read_record`` answers None for an absent record AND for one
# that exists but cannot be read (mode 000, broken JSON, a group-readable
# file). Measured 2026-12-06: an anchor at mode 000 and one holding
# ``{garbage`` both left ``verify`` at ok=True, so the error branch above
# only ever fired for a faked raise. These cases use a real store in
# tmp_path with a real key and a real anchor record.

@pytest.fixture
def store(tmp_path, monkeypatch):
    from delfin.agent import trust_store
    root = tmp_path / "store"
    monkeypatch.setattr(trust_store, "store_dir", lambda: root)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    trust_store.forget_cached_keys()
    yield root
    trust_store.forget_cached_keys()


def _anchored_log(tmp_path):
    from delfin.agent import trust_store
    path = _written_log(tmp_path)
    record = trust_store._record_path(audit_log._anchor_name(path))
    assert record is not None and record.exists(), "no anchor was written"
    assert audit_log.verify(path)["ok"] is True
    return path, record


def _anchor_problem(report) -> str:
    assert report["ok"] is False, (
        "an anchor that exists but cannot be read reported the log intact")
    found = [str(p.get("detail")) for p in report["problems"]
             if p.get("kind") == "anchor"]
    assert found, report["problems"]
    return " ".join(found)


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0,
                    reason="root reads a mode-000 file")
def test_an_anchor_at_mode_000_is_not_an_intact_log(store, tmp_path):
    path, record = _anchored_log(tmp_path)
    os.chmod(record, 0)
    try:
        detail = _anchor_problem(audit_log.verify(path))
    finally:
        os.chmod(record, 0o600)
    assert "PermissionError" in detail
    assert "could not be read" in detail


def test_an_anchor_holding_broken_json_is_not_an_intact_log(store, tmp_path):
    path, record = _anchored_log(tmp_path)
    record.write_text("{garbage")
    detail = _anchor_problem(audit_log.verify(path))
    assert "JSON" in detail


def test_a_group_readable_anchor_is_not_an_intact_log(store, tmp_path):
    """read_record never trusts a record others could have written."""
    path, record = _anchored_log(tmp_path)
    os.chmod(record, 0o644)
    detail = _anchor_problem(audit_log.verify(path))
    assert "private" in detail


def test_a_removed_anchor_is_still_only_a_note(store, tmp_path):
    """The control: absent is not unreadable -- a legacy log, unchanged."""
    path, record = _anchored_log(tmp_path)
    record.unlink()
    report = audit_log.verify(path)
    assert report["ok"] is True, report["problems"]
    assert any("holds no anchor" in n for n in report["notes"])
