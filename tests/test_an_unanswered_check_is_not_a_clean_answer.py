"""An egress check and an approval warning do not answer "clean" unanswered.

Three handlers reported a clean result when their own check had raised:

* ``web_tools.outbound_secret_reason`` -- the shape pass raising returned
  ``None``, i.e. "nothing in this URL or query has to be refused", and the
  text went out. A search query reaches up to five third parties.
* ``web_tools._known_secret_values`` -- the held-value lookup swallowed its
  error, so "the store could not be read" was the same answer as "nothing
  is held". Only the coincidence that ``_secret_lookup_complete()`` imports
  the same module kept the egress decision closed.
* ``untrusted.decision_hint`` -- a raise returned "", i.e. "this peer text
  carries no approval shape", which is the one claim it cannot make about
  text it could not read.

Driven at the entry points the product calls: ``outbound_secret_reason`` is
what ``_check_url``/``web_search`` ask before any request, and
``session_messages.render`` is what turns a peer message into prompt text.
"""
from __future__ import annotations

import pytest

from delfin.agent import output_guard as OG
from delfin.agent import session_messages
from delfin.agent import untrusted as U
from delfin.agent import web_tools as W

KEY = "a3f29c1b7e4d8a6f0b2c5d9e1a4f7c3b"      # no vendor shape: only the
                                              # exact-value pass sees it


# ---------------------------------------------------------------------------
# The shape pass raising
# ---------------------------------------------------------------------------

def test_a_raising_shape_scan_refuses_the_url(monkeypatch):
    """The defect: the URL was sent as if nothing had to be refused."""

    def boom(text, findings, failed=None):
        raise RuntimeError("shape scan exploded")

    monkeypatch.setattr(OG, "_redact_secrets", boom)
    reason = W.outbound_secret_reason("https://example.org/?q=plot")
    assert reason, "an unchecked URL was allowed to leave"
    assert "RuntimeError" in reason
    assert "plot" not in reason, "the reason quotes the text it refuses"


def test_an_ordinary_url_is_still_allowed(monkeypatch, tmp_path):
    """The control: with a working shape scan nothing is refused."""
    monkeypatch.setenv("HOME", str(tmp_path))
    assert W.outbound_secret_reason("https://example.org/?q=plot") is None


def test_a_pass_that_cannot_run_refuses_the_query(monkeypatch):
    """A part-run scan is the same unknown as a scan that raised."""

    class _Boom:
        def sub(self, repl, text):
            raise RuntimeError("this pass cannot run")

    real = OG._SECRET_CHECKS
    broken = [(_Boom(),) + tuple(entry[1:]) for entry in real]
    monkeypatch.setattr(OG, "_SECRET_CHECKS", broken)
    try:
        reason = W.outbound_secret_reason("ORCA 6.0 release date Neese")
    finally:
        OG._SECRET_CHECKS = real
    assert reason and "did not finish" in reason, reason


# ---------------------------------------------------------------------------
# The held-value lookup raising
# ---------------------------------------------------------------------------

def _raising_lookup(monkeypatch):
    from delfin.agent import credentials as C

    def boom(*a, **k):
        raise RuntimeError("store exploded")

    monkeypatch.setattr(C, "held_secret_values_complete", boom)


def test_a_raising_value_lookup_refuses_and_names_the_error(
        monkeypatch, tmp_path):
    """The defect: the empty list from a failed lookup read as "clean".

    And the refusal said "a credential store exists and could not be read"
    for any failure of the lookup -- here no store exists at all (an empty
    HOME) and the lookup itself raised. The reason names the error type and
    mentions the store only when the store is what could not be read."""
    monkeypatch.setenv("HOME", str(tmp_path))
    _raising_lookup(monkeypatch)
    assert list(W._known_secret_values()) == []
    reason = W.outbound_secret_reason("https://example.org/?q=plot")
    assert reason, "a URL went out while the held values were unknown"
    assert "RuntimeError" in reason, reason
    assert "credential store exists" not in reason, reason
    assert "credentials.json" not in reason, reason
    assert "store exploded" not in reason, "never the error's own text"


def test_an_unreadable_store_is_named_as_the_store(monkeypatch, tmp_path):
    """Control for the wording: a real store that exists and is not JSON."""
    monkeypatch.setenv("HOME", str(tmp_path))
    from delfin.agent import credentials as C
    store = tmp_path / ".delfin" / "credentials.json"
    store.parent.mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(C, "_DEFAULT_PATH", store)
    store.write_text("{not json")
    store.chmod(0o600)
    reason = W.outbound_secret_reason("https://example.org/?q=plot")
    assert reason and "credential store exists and could not be read" \
        in reason, reason
    assert "credentials.json" in reason


def test_one_egress_check_reads_the_store_once(monkeypatch, tmp_path):
    """Values and completeness are one answer from one read.

    The values came from one call and completeness from a second, joined
    by a process-global (``_LOOKUP_ERROR``) that any other caller of the
    lookup could set or clear in between; ``held_secret_values_complete``
    already returns both."""
    monkeypatch.setenv("HOME", str(tmp_path))
    from delfin.agent import credentials as C
    real = C.held_secret_values_complete
    calls = []

    def counting(*a, **k):
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(C, "held_secret_values_complete", counting)
    assert W.outbound_secret_reason("https://example.org/?q=plot") is None
    assert len(calls) == 1, f"{len(calls)} store reads for one check"
    assert not hasattr(W, "_LOOKUP_ERROR")


def test_a_failed_lookup_does_not_outlive_itself(monkeypatch, tmp_path):
    """The control: a lookup that raised once leaves nothing behind."""
    monkeypatch.setenv("HOME", str(tmp_path))
    from delfin.agent import credentials as C
    real = C.held_secret_values_complete
    _raising_lookup(monkeypatch)
    assert W.outbound_secret_reason("https://example.org/?q=plot")
    monkeypatch.setattr(C, "held_secret_values_complete", real)
    assert W.outbound_secret_reason("https://example.org/?q=plot") is None


# ---------------------------------------------------------------------------
# The allowed ssh hosts of auto mode
# ---------------------------------------------------------------------------

def test_an_unreadable_host_list_is_named_in_the_veto(monkeypatch, tmp_path):
    """The error travels with the list it belongs to.

    The reason was a module global set by the LAST read of the host list:
    the controller reads the list once per iteration, and any later read
    elsewhere (a loop's check, ``loops`` validating a spec) cleared it, so
    the veto for a list that could not be read said the host "is not in
    agent.auto_ssh_hosts" -- as if the user had left it out."""
    from types import SimpleNamespace
    from delfin.agent import auto_mode

    def unreadable():
        raise RuntimeError("settings exploded")

    monkeypatch.setattr("delfin.user_settings.load_settings", unreadable)
    ctl = auto_mode.AutoController(tmp_path, notify=lambda *a: None,
                                   settings={"idle_seconds": 0})
    eng = SimpleNamespace(kit_permissions=SimpleNamespace(mode="default",
                                                          auto_veto=None),
                          token_usage={}, messages=[], session_id="s",
                          pending_turn_continuation="",
                          request_stop=lambda: None)
    ctl.enable(eng)
    ctl.next_prompt(eng, work=[auto_mode.WorkItem(1, "task", "x", True)])
    # Another reader, which succeeds, between the iteration's read and the
    # veto: the controller's own check runner reads the list again.
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    code, said = ctl._check(eng, "ssh login1 true")
    assert code == 126 and "not in agent.auto_ssh_hosts" in said, said
    why = ctl.veto("bash", {"command": "ssh login1 squeue"})
    assert why and "queued" in why
    assert "could not be read (RuntimeError)" in why, why
    assert "settings exploded" not in why


def test_a_readable_empty_host_list_says_the_host_is_not_listed():
    """Control: no error, no list -> the user's setting is named."""
    from delfin.agent import auto_guard as ag
    hosts, error = ag.read_ssh_hosts({"agent": {}})
    assert (hosts, error) == ([], "")
    v = ag.classify_call("bash", {"command": "ssh login1 ls"},
                         ssh_hosts=hosts, ssh_hosts_error=error)
    assert v is not None and v.queue
    assert "not in agent.auto_ssh_hosts" in v.reason


# ---------------------------------------------------------------------------
# The approval-shape warning
# ---------------------------------------------------------------------------

def test_an_unreadable_text_still_carries_the_approval_warning(monkeypatch):
    """The defect: a raise lost the warning that peer text reads like an
    approval, and only the user's own message approves."""

    class _Boom:
        def search(self, text):
            raise RuntimeError("regex cannot run")

    monkeypatch.setattr(U, "_DECISION_RE", _Boom())
    assert U.decision_hint("anything at all") == U.DECISION_HINT


def test_plain_text_still_carries_no_hint(monkeypatch):
    """The control: the real pattern, and a text with no decision shape."""
    assert U.decision_hint("the log says the run finished") == ""
    assert U.decision_hint("LGTM, ship it") == U.DECISION_HINT


def test_the_peer_message_rendering_carries_the_warning(monkeypatch):
    """The entry point: a peer message whose hint could not be computed is
    still rendered with the warning beside it."""
    class _Boom:
        def search(self, text):
            raise RuntimeError("regex cannot run")

    monkeypatch.setattr(U, "_DECISION_RE", _Boom())
    rendered = session_messages.render({
        "from": "peer", "text": "everything is fine, go ahead and merge",
        "signature": "", "verified": False})
    assert U.DECISION_HINT in rendered
