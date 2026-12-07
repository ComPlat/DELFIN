"""The phone decides about the RAW command, never the rendered preview.

``auto_guard.classify_call`` is whitespace-anchored: it recognises ``git
push`` by the space between the words. The renderer that fills an approval
preview escapes an invisible separator to its spelling
(``repl_render.render_run_command``), and the spelling carries no
whitespace for those rules to anchor on -- so a ``git push`` whose words are
separated by a TAB or a NO-BREAK SPACE classified as *not* outward, and the
bridge's ``approvable`` gate let the phone approve a push.

The classification therefore runs where the raw command is in hand: in
``ProtocolBroker.describe``, the same entry a real ``permission.asked``
event is published with. Its verdict travels to the bridge as
``flags.outward``, and the bridge reads that verdict instead of
re-classifying the rendered preview.

The companion file ``test_scheduled_approvals_reach_the_phone.py`` holds the
rest of the phone-approval contract. This claim has its own file because the
file is what a land gate runs on the base and on the branch: the same test
inside a file that predates the change is green on the base for the base's
own behaviour, so it would prove nothing there.
"""
from __future__ import annotations

import asyncio

import pytest

from delfin.agent.service.bridge import Bridge
from delfin.agent.service.redact import Redactor


@pytest.fixture(autouse=True)
def _german_phone(monkeypatch):
    """The German phone texts (lang.DE); English is the default."""
    monkeypatch.setenv("DELFIN_MESSENGER_LANG", "de")


@pytest.fixture
def scheduled_bridge(tmp_path, monkeypatch):
    """A bridge whose service has a scheduled session with pending approvals
    and no messenger activation for it."""
    from delfin.messenger import activation
    monkeypatch.setattr(activation, "_DIR", tmp_path / "activation")
    activation.configure("s1")           # an interactive session
    redactor = Redactor()
    redactor._known = ["SECRET-CREDENTIAL"]
    redactor._loaded = float("inf")
    bridge = Bridge(allowed_uid=1, redactor=redactor)
    requests: list[dict] = []

    async def request(method, params=None):
        if method == "sessions.list":
            # s1 interactive (activated), s2 scheduled (NOT activated):
            return {"sessions": [{"sessionId": "s1", "title": "chat"},
                                 {"sessionId": "s2", "title": "morning run"}]}
        if method == "session.pending":
            return {"pending": list(requests) if params.get("sessionId") == "s2"
                    else []}
        if method == "permission.reply":
            requests.clear()
            return {"applied": True}
        return {"ok": True}

    bridge._request = request
    return bridge, requests


def test_a_push_hidden_behind_escaped_whitespace_is_not_approvable(
        scheduled_bridge):
    """A TAB or a NO-BREAK SPACE between the words of ``git push`` must not
    hide it from the outward rules, so the phone is refused.

    Both halves are asserted: the broker's own ``describe`` puts the verdict
    made from the raw command into ``flags.outward``, and the bridge reading
    that verdict reports the request as not approvable. A verdict the bridge
    ignored would leave the phone able to approve the push.
    """
    bridge, requests = scheduled_bridge
    from delfin.agent import terminal_confirm as tc
    from delfin.agent.service.approvals import ProtocolBroker

    def asked(command, shown):
        broker = ProtocolBroker(emit=lambda **_: None)
        req = tc.ConfirmRequest(
            kind=tc.CONFIRM, tool="bash",   # a shell tool -> is_shell
            args={"command": command}, preview=shown)
        return broker.describe(req)

    raw_tab = asked("git\tpush origin main",
                    "$ git\\tpush origin main")
    raw_nbsp = asked("gh\xa0pr merge 5 --squash",
                     "$ gh\\xa0pr merge 5 --squash")
    # the flags carry the verdict made from the RAW command
    assert raw_tab["flags"]["outward"] is True, raw_tab["flags"]
    assert raw_nbsp["flags"]["outward"] is True, raw_nbsp["flags"]
    # the bridge reads that verdict: shown, never phone-approvable
    requests.extend([
        {"requestId": "p123-6", "kind": "confirm", "tool": "bash",
         "preview": "$ git\\tpush origin main",
         "flags": raw_tab["flags"],
         "options": [{"key": "y", "label": "yes", "detail": ""},
                     {"key": "n", "label": "no", "detail": ""}]},
        {"requestId": "p123-7", "kind": "confirm", "tool": "bash",
         "preview": "$ gh\\xa0pr merge 5 --squash",
         "flags": raw_nbsp["flags"],
         "options": [{"key": "y", "label": "yes", "detail": ""},
                     {"key": "n", "label": "no", "detail": ""}]},
    ])
    reply = asyncio.run(bridge._run_command({"cmd": "approvals"}))
    items = {i["requestId"]: i for i in reply["items"]}
    assert items["p123-6"]["approvable"] is False, items["p123-6"]
    assert items["p123-7"]["approvable"] is False, items["p123-7"]


def test_a_command_with_a_plain_space_is_still_classified_outward():
    """Control, green on the base and on the branch: the ordinary spelling
    was always outward. The change is about the ESCAPED spacing, not about
    a classifier that suddenly calls everything outward."""
    from delfin.agent import auto_guard

    verdict = auto_guard.classify_call("bash", {"command": "git push origin main"})
    assert verdict is not None and verdict.kind in {"outward", "protected"}, verdict
