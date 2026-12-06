"""A guard that cannot read its own input refuses, and says why.

Input: each guard the fcc package hardened, with the one internal call it
depends on made to raise -- the settings loader, the managed-policy ceiling,
the permission-rule reader, ``edit_signals.role``.

Output: the refusal each guard produces. Every case asserts a REFUSAL, not
merely that no exception escaped: the defect this file exists for is a
handler that answered "fine" when it could not check.

Why these assertions can fail. Each drives the component the product
decides with (``EgressProxy.decide``, ``isolation_status``,
``auto_guard.protected_reason``, ``session_permissions``) and makes the
inner call raise. On the unfixed code the same call returns allow/none/"",
so every case here is red there for the reason it names. A control case per
group asserts the same call still answers normally when nothing raises, so
a component that refused everything unconditionally would not pass either.

Nothing here needs a host capability, a network, a service or a live
repository: the raising call is a Python function and the answers are
strings.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import auto_guard
from delfin.agent import boundaries
from delfin.agent import egress_proxy as EP
from delfin.agent import isolation_posture
from delfin.agent import managed_policy


# ---------------------------------------------------------------------------
# The administrator's egress ceiling
# ---------------------------------------------------------------------------

def _proxy() -> EP.EgressProxy:
    return EP.EgressProxy(allowed_domains=["example.test"],
                          allowed_ports=[443], upload_domains=[])


def _raise_ceiling(*_a, **_k):
    raise RuntimeError("the policy could not be parsed")


def test_an_unreadable_ceiling_refuses_the_host(monkeypatch):
    """A ceiling that raised is not a ceiling that admitted the host.

    Unfixed, ``decide`` caught this and set ``within = True``, so the very
    host the administrator's ceiling exists to stop went on to the user's
    own allow-list and was allowed."""
    monkeypatch.setattr(managed_policy, "domain_within_max", _raise_ceiling)
    verdict, why, _upload = _proxy().decide("example.test", 443)
    assert verdict == "deny", (verdict, why)
    assert "could not be checked" in why
    assert "RuntimeError" in why          # names the error type
    assert "policy could not be parsed" not in why   # never the detail


def test_a_readable_ceiling_still_allows_a_listed_host(monkeypatch):
    """Control: with the ceiling readable the same call is unchanged."""
    monkeypatch.setattr(managed_policy, "domain_within_max",
                        lambda *_a, **_k: True)
    verdict, why, _upload = _proxy().decide("example.test", 443)
    assert verdict == "allow", (verdict, why)


# ---------------------------------------------------------------------------
# The user's permission rules
# ---------------------------------------------------------------------------

def _raise_rules(*_a, **_k):
    raise RuntimeError("the rules file is not ours")


def test_an_unreadable_rule_verdict_refuses_rather_than_asks(monkeypatch):
    """None means "no rule named this host"; an error is not that.

    Unfixed, ``_rule_verdict`` returned None on any exception, so a deny
    rule nobody could read left the host merely "unknown" and the proxy
    offered it as a question (here: allowed, because the host is on the
    allow-list and a deny rule would have been the only thing to stop it)."""
    monkeypatch.setattr(managed_policy, "domain_within_max",
                        lambda *_a, **_k: True)
    from delfin.agent import permission_rules
    monkeypatch.setattr(permission_rules, "load", _raise_rules)
    verdict, why, _upload = _proxy().decide("example.test", 443)
    assert verdict == "deny", (verdict, why)
    assert "could not be read" in why
    assert "RuntimeError" in why
    # Its own sentence, not the text of a rule that was read: the read
    # error used to be spliced in as the rule, giving "the permission
    # rule the rules could not be read (OSError) denies example.test".
    assert "the permission rule the rules" not in why, why
    assert ("the permission rules could not be read (RuntimeError)"
            in why), why
    assert "example.test" in why


def test_a_readable_deny_rule_is_still_quoted(monkeypatch):
    """Control: a rule that was read is named as before."""
    monkeypatch.setattr(managed_policy, "domain_within_max",
                        lambda *_a, **_k: True)
    from delfin.agent import permission_rules
    monkeypatch.setattr(permission_rules, "load", lambda *_a, **_k: [])
    monkeypatch.setattr(permission_rules, "friction",
                        lambda *_a, **_k: ("deny", "web_fetch(domain:x)"))
    verdict, why, _upload = _proxy().decide("example.test", 443)
    assert verdict == "deny", (verdict, why)
    assert "the permission rule web_fetch(domain:x) denies example.test" \
        in why, why


def test_a_readable_rule_set_still_answers_normally(monkeypatch):
    """Control: no rule for the host, ceiling readable -> allowed."""
    monkeypatch.setattr(managed_policy, "domain_within_max",
                        lambda *_a, **_k: True)
    verdict, why, _upload = _proxy().decide("example.test", 443)
    assert verdict == "allow", (verdict, why)


# ---------------------------------------------------------------------------
# The isolation posture
# ---------------------------------------------------------------------------

class _Perms:
    mode = "default"
    workspace = None
    supervised = False


def test_an_unreadable_promise_reports_unisolated_not_isolated(
        monkeypatch):
    """Whether confinement was promised could not be decided.

    Unfixed, ``isolation_status`` caught this and ``pass``ed, then reported
    the layer as holding or missing on the strength of a decision it never
    made -- so a session that had promised the cage could be told it was
    fine. The answer is "not isolated", with the reason named; it is not
    ``refuses``: nothing downstream refuses a command on that flag
    (``api_client._isolation_refusal_reason`` decides that itself), and
    ``apply_at_start`` reads ``refuses`` as "leave the mode alone" -- so a
    refusing status kept a bypass session in bypass (review 2026-12-06)."""
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_bash_isolation_setting",
                        lambda: ("auto", ""))
    monkeypatch.setattr(A, "_isolation_refusal_reason", _raise_rules)
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "bubblewrap")
    status = isolation_posture.isolation_status(_Perms())
    assert status.isolated is False      # a working layer does not decide it
    assert status.refuses is False
    assert "could not be checked (RuntimeError)" in status.reason


class _BypassPerms:
    mode = "bypassPermissions"
    workspace = None
    supervised = False
    scope_locked = False
    unisolated_fallback = False


class _Engine:
    def __init__(self) -> None:
        self.kit_permissions = _BypassPerms()


def test_an_unreadable_promise_lowers_a_bypass_start(monkeypatch):
    """The consumer of the status: a bypass start is lowered to default.

    ``apply_at_start`` returned ``[]`` for a refusing status, so a
    ``bypassPermissions`` session whose promise could not be checked kept
    running unasked on a host without a layer; main lowered it. Here: no
    layer, the promise check raising, bypass asked for -> default, the
    fallback mark set, and the notice names why."""
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_bash_isolation_setting", lambda: ("auto", ""))
    monkeypatch.setattr(A, "_isolation_refusal_reason", _raise_rules)
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "")
    monkeypatch.setattr(isolation_posture, "_record",
                        lambda *_a, **_k: None)
    eng = _Engine()
    notes = isolation_posture.apply_at_start(eng, can_ask=False)
    assert eng.kit_permissions.mode == "default"
    assert eng.kit_permissions.unisolated_fallback is True
    assert notes and "could not be checked (RuntimeError)" in notes[0]


def test_a_readable_promise_is_judged_as_before(monkeypatch):
    """Control: no refusal promised -> the layer decides as before."""
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_bash_isolation_setting", lambda: ("auto", ""))
    monkeypatch.setattr(A, "_isolation_refusal_reason",
                        lambda *_a, **_k: None)
    status = isolation_posture.isolation_status(_Perms())
    assert status.refuses is False


# ---------------------------------------------------------------------------
# The protected zone auto mode commits under
# ---------------------------------------------------------------------------

def test_an_unreadable_zone_classifier_treats_the_file_as_protected(
        monkeypatch):
    """``edit_signals.role`` knows more grader files than the fallback regex.

    Unfixed, the fallback returned "" for everything ``_GRADER_PATH`` did
    not match, so a file whose role could not be judged -- ``snapshots/
    expected.json``, ``noxfile.py`` -- was reported outside the zone and a
    loop could commit it unnoticed."""
    from delfin.agent import edit_signals
    monkeypatch.setattr(edit_signals, "role", _raise_rules)
    for path in ("snapshots/expected.json", "noxfile.py",
                 "benchmarks/run.py", "src/parser.py"):
        why = auto_guard.protected_reason(path)
        assert why, path
        assert "could not be judged" in why, (path, why)
        assert "RuntimeError" in why, (path, why)


def test_a_readable_zone_classifier_keeps_its_answers(monkeypatch):
    """Control: a non-measure file stays outside the zone."""
    assert auto_guard.protected_reason("src/parser.py") == ""
    assert auto_guard.protected_reason("pytest.ini")


# ---------------------------------------------------------------------------
# The launch boundary
# ---------------------------------------------------------------------------

def test_an_unreadable_settings_file_refuses_a_session(monkeypatch):
    """"" used to mean both "names no provider" and "could not be read".

    The caller then fell back to "kit" -- a provider it had verified as
    gated -- so an unreadable settings file silently chose the gated path
    instead of saying that nothing could be verified."""
    from delfin.agent import launch_guard

    def _raise():
        raise OSError("the settings file is unreadable")

    monkeypatch.setattr("delfin.user_settings.load_settings", _raise)
    with pytest.raises(ValueError) as info:
        boundaries.session_permissions(Path("."), asker="nobody")
    assert "could not be read" in str(info.value)
    assert "OSError" in str(info.value)
    assert callable(launch_guard.inspect_launch_dir)   # used, not bypassed


def test_an_explicit_provider_does_not_read_the_settings_file(monkeypatch):
    """Control: naming the provider must not touch the file at all."""
    from delfin.agent import launch_guard

    def _raise():
        raise OSError("the settings file is unreadable")

    monkeypatch.setattr("delfin.user_settings.load_settings", _raise)
    monkeypatch.setattr(launch_guard, "inspect_launch_dir",
                        lambda *_a, **_k: _Stub())
    perms, info = boundaries.session_permissions(
        Path("."), asker="nobody", provider="kit")
    assert info["provider"] == "kit"
    assert perms is not None


class _Stub:
    granted_dirs: tuple = ()
    read_dirs: tuple = ()


# ---------------------------------------------------------------------------
# The same refusal, through the product's own entry point
# ---------------------------------------------------------------------------

def test_capabilities_exits_2_when_it_cannot_read_the_provider(
        monkeypatch, tmp_path, capsys):
    """``cli.main`` is what a person runs; the refusal must reach them.

    A guard that refuses deep inside but lets the command exit 0 with an
    empty report has still told the person nothing. Unfixed, the same call
    prints a capabilities report for the gated ``kit`` provider it never
    verified -- exit 0."""
    from delfin.agent import cli as agent_cli

    def _raise():
        raise OSError("the settings file is unreadable")

    monkeypatch.setattr("delfin.user_settings.load_settings", _raise)
    code = agent_cli.main(["capabilities", "--json",
                           "--permission-mode", "default", "--cwd",
                           str(tmp_path)])
    err = capsys.readouterr().err
    assert code == 2, err
    assert "could not be read" in err
    assert "OSError" in err
