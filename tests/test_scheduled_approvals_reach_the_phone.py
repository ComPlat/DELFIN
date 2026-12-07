"""Pending approvals of any session reach the paired messenger chat.

Input: the approval broker's request description
(delfin/agent/service/approvals.py), the bridge (delfin/agent/service/
bridge.py), the gateway's request texts (delfin/messenger/gateway.py)
and the schedule runner's session listener
(delfin/agent/service/schedule_runner.py).

Before, a scheduled (unattended) session's pending approval waited for
its timeout: the session is not /sync-activated, so the gateway's
refresh skipped it and the bridge refused answers.

- pending approvals of every session of this service -- interactive,
  scheduled, unattended -- reach the phone: one short message per
  request with its number, the tool, the command/path shortened, and
  the risk words the approval screen shows; several requests arriving
  together come in one batched message;
- answered with ``ok <n>`` / ``nein <n>`` (and ``zeige <n>`` for the
  full request); the answer carries the HMAC check the listing showed
  (trust_store), so only the paired device can answer; an answer from
  another chat, with a wrong or expired number is refused with a clear
  reply;
- a request the screen marks always-explicit (protected paths) is
  shown but approving it from the phone is refused: it stays explicit;
- a request auto_guard.classify_call marks outward (git push, gh pr
  merge, a forge API write) is shown but not phone-approvable either;
- an answer from a chat that is not the paired owner's is ignored;
- the decision goes through the real broker (``permission.reply``),
  bound to the same live, unchanged request as every phone decision.
"""
from __future__ import annotations

import asyncio

import pytest

from delfin.agent.service.bridge import Bridge
from delfin.agent.service.redact import Redactor


@pytest.fixture(autouse=True)
def _german_phone(monkeypatch):
    """These tests read the German phone texts (lang.DE); English is the
    default (test_the_phone_speaks_the_persons_language)."""
    monkeypatch.setenv("DELFIN_MESSENGER_LANG", "de")

CONFIRM = {
    "requestId": "p123-1", "kind": "confirm", "tool": "bash",
    "preview": "$ rm -r results", "purpose": "Räumt den Ordner auf",
    "flags": {"shell": True, "write": False, "protected": False,
              "outsideRead": False},
    "options": [{"key": "y", "label": "Once", "detail": ""},
                {"key": "n", "label": "No", "detail": ""}],
}
PROTECTED = {
    "requestId": "p123-2", "kind": "confirm", "tool": "write_file",
    "preview": "delfin/agent/sandbox.py: +2 lines",
    "flags": {"shell": False, "write": True, "protected": True,
              "outsideRead": False},
    "options": [{"key": "y", "label": "Once", "detail": ""},
                {"key": "n", "label": "No", "detail": ""}],
}


@pytest.fixture
def scheduled_bridge(tmp_path, monkeypatch):
    """A bridge whose service has a scheduled session with two pending
    approvals, and no messenger activation for it (the gap this fixes)."""
    from delfin.messenger import activation
    monkeypatch.setattr(activation, "_DIR", tmp_path / "activation")
    activation.configure("s1")           # an interactive session
    redactor = Redactor()
    redactor._known = ["SECRET-CREDENTIAL"]
    redactor._loaded = float("inf")
    bridge = Bridge(allowed_uid=1, redactor=redactor)
    requests = [CONFIRM, PROTECTED]
    calls = []

    async def request(method, params=None):
        calls.append((method, params))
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
    return bridge, requests, calls


def test_pending_approvals_of_a_scheduled_session_are_listed(scheduled_bridge):
    bridge, requests, _ = scheduled_bridge

    async def run():
        return await bridge._run_command({"cmd": "approvals"})

    reply = asyncio.run(run())
    items = reply["items"]
    assert [i["session"] for i in items] == ["morning run", "morning run"]
    # one short entry per request: number, tool, shortened action, risk word
    first = items[0]
    assert first["n"] >= 1
    assert first["tool"] == "bash"
    assert "rm -r results" in first["text"]
    assert first["approvable"] is True


def test_protected_request_is_shown_but_not_approvable(scheduled_bridge):
    bridge, _, _ = scheduled_bridge
    reply = asyncio.run(bridge._run_command({"cmd": "approvals"}))
    items = reply["items"]
    assert any("sandbox.py" in i["text"] for i in items)
    protected = next(i for i in items if "sandbox.py" in i["text"])
    assert protected["approvable"] is False


def test_ok_n_resolves_through_the_broker(scheduled_bridge):
    bridge, _, calls = scheduled_bridge

    async def run():
        listing = await bridge._run_command({"cmd": "approvals"})
        first = listing["items"][0]
        return await bridge._run_command(
            {"cmd": "answer", "n": first["n"], "ok": True,
             "check": listing["check"]})

    reply = asyncio.run(run())
    assert reply.get("ok"), reply
    assert any(m == "permission.reply" for m, _ in calls)


def test_wrong_or_missing_check_is_refused(scheduled_bridge):
    bridge, _, calls = scheduled_bridge

    async def run():
        listing = await bridge._run_command({"cmd": "approvals"})
        first = listing["items"][0]
        bad = await bridge._run_command(
            {"cmd": "answer", "n": first["n"], "ok": True, "check": "wrong"})
        missing = await bridge._run_command(
            {"cmd": "answer", "n": first["n"], "ok": True})
        stale = await bridge._run_command(
            {"cmd": "answer", "n": 9999, "ok": True, "check": listing["check"]})
        return bad, missing, stale

    bad, missing, stale = asyncio.run(run())
    for reply in (bad, missing, stale):
        assert "error" in reply
    assert not any(m == "permission.reply" for m, _ in calls)


def test_listing_numbers_are_stable_while_the_request_waits(scheduled_bridge):
    bridge, _, _ = scheduled_bridge

    async def run():
        first = await bridge._run_command({"cmd": "approvals"})
        second = await bridge._run_command({"cmd": "approvals"})
        return first, second

    a, b = asyncio.run(run())
    assert [i["n"] for i in a["items"]] == [i["n"] for i in b["items"]]


def test_an_expired_or_reused_number_cannot_approve(scheduled_bridge):
    bridge, _, calls = scheduled_bridge

    async def run():
        listing = await bridge._run_command({"cmd": "approvals"})
        n = listing["items"][0]["n"]
        await bridge._run_command(
            {"cmd": "answer", "n": n, "ok": True, "check": listing["check"]})
        # the request is gone now; the same number must not answer again
        return await bridge._run_command(
            {"cmd": "answer", "n": n, "ok": True, "check": listing["check"]})

    reply = asyncio.run(run())
    assert "error" in reply
    assert len([c for c in calls if c[0] == "permission.reply"]) == 1


def test_numbers_do_not_leak_credentials(scheduled_bridge):
    bridge, requests, _ = scheduled_bridge
    requests.append({**CONFIRM, "requestId": "p123-3",
                     "preview": "command SECRET-CREDENTIAL"})
    reply = asyncio.run(bridge._run_command({"cmd": "approvals"}))
    assert "SECRET-CREDENTIAL" not in str(reply)


# -- the phone's words: ok <n> / nein <n> / zeige <n>, and the push --------

def test_ok_and_nein_and_zeige_route_to_the_bridge(scheduled_bridge, tmp_path, monkeypatch):
    """The real gateway Rooms over the real (monkeypatched-transport)
    service bridge: the phone's words drive the real broker."""
    bridge, _, calls = scheduled_bridge
    from delfin.messenger import gateway as gw
    from delfin.messenger import store

    class Daemon:
        sent = []
        async def send_chat(self, chat, text):
            self.sent.append((chat, text))
            return {"chatItems": [{"chatItem": {"meta": {"itemId": 1}}}]}
        async def events(self):
            return
            yield

    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path))
    store.save("1")

    class SyncBridge:
        """The gateway's sync facade over the real bridge's async
        dispatcher (in production this is the Unix socket client)."""
        def ask(self, command):
            return asyncio.run(bridge._run_command(command))

    daemon = Daemon()
    rooms = gw.Rooms(daemon, SyncBridge())
    listing = asyncio.run(rooms.ask({"cmd": "approvals"}))
    n = listing["items"][0]["n"]
    rooms._approval_shown.add((listing["items"][0]["sessionId"],
                               listing["items"][0]["requestId"]))
    rooms._approval_check = listing["check"]

    async def run():
        zeige = await rooms.approval_command(f"zeige {n}")
        ok = await rooms.approval_command(f"ok {n}")
        return ok, zeige

    ok, zeige = asyncio.run(run())
    assert "freigegeben" in str(ok), ok
    assert "rm -r results" in str(zeige), zeige
    assert any(m == "permission.reply" for m, _ in calls)
    # the used number is gone: the same answer is refused, the check stale
    stale = asyncio.run(rooms.approval_command(f"ok {n}"))
    assert "Fehler" in str(stale), stale


def test_pending_approvals_arrive_in_one_batched_message(tmp_path, monkeypatch):
    from delfin.messenger import gateway as gw
    from delfin.messenger import store

    class Daemon:
        sent = []
        async def send_chat(self, chat, text):
            self.sent.append((chat, text))
            return {"chatItems": [{"chatItem": {"meta": {"itemId": 1}}}]}
        async def events(self):
            return
            yield

    class Bridge:
        def ask(self, command):
            if command.get("cmd") == "approvals":
                return {"items": [
                    {"n": 1, "tool": "bash", "text": "rm -r results",
                     "session": "morning run", "sessionId": "s2",
                     "requestId": "p1", "approvable": True},
                    {"n": 2, "tool": "write_file", "text": "delfin/agent/sandbox.py: +2",
                     "session": "morning run", "sessionId": "s2",
                     "requestId": "p2", "approvable": False}],
                    "check": "abc123"}
            return {"ok": True}

    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path))
    store.save("7")
    daemon, bridge = Daemon(), Bridge()
    rooms = gw.Rooms(daemon, bridge)
    rooms.owner = "7"
    asyncio.run(rooms.approvals_news())
    texts = [text for _, text in daemon.sent]
    assert len(texts) == 1, texts
    assert "rm -r results" in texts[0]
    assert "sandbox.py" in texts[0]
    assert "ok 1" in texts[0] and "am Dashboard" in texts[0]
    # a protected request is shown, never phone-approvable
    assert "abc123" not in texts[0]  # the check is never quoted back
    # a second cycle sends nothing new
    asyncio.run(rooms.approvals_news())
    assert len(daemon.sent) == 1


def test_an_answer_with_wrong_check_gets_a_clear_refusal(scheduled_bridge, tmp_path, monkeypatch):
    bridge, _, calls = scheduled_bridge
    from delfin.messenger import gateway as gw
    from delfin.messenger import store

    class Daemon:
        sent = []
        async def send_chat(self, chat, text):
            self.sent.append((chat, text))
            return {"chatItems": [{"chatItem": {"meta": {"itemId": 1}}}]}
        async def events(self):
            return
            yield

    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path))
    store.save("1")

    class SyncBridge:
        def ask(self, command):
            return asyncio.run(bridge._run_command(command))

    rooms = gw.Rooms(Daemon(), SyncBridge())
    asyncio.run(rooms.ask({"cmd": "approvals"}))
    rooms._approval_check = "wrong"
    reply = asyncio.run(rooms.approval_command("ok 1"))
    assert "Fehler" in str(reply), reply
    assert not any(m == "permission.reply" for m, _ in calls)


# -- outward-facing requests stay explicit (review gap) ----------------------

PUSH = {
    "requestId": "p123-4", "kind": "confirm", "tool": "bash",
    "preview": "$ git push origin main", "purpose": "Push to the forge",
    "flags": {"shell": True, "write": False, "protected": False,
              "outsideRead": False},
    "options": [{"key": "y", "label": "Once", "detail": ""},
                {"key": "n", "label": "No", "detail": ""}],
}
PR_MERGE = {
    "requestId": "p123-5", "kind": "confirm", "tool": "bash",
    "preview": "$ gh pr merge 5 --squash", "purpose": "Merge a PR",
    "flags": {"shell": True, "write": False, "protected": False,
              "outsideRead": False},
    "options": [{"key": "y", "label": "Once", "detail": ""},
                {"key": "n", "label": "No", "detail": ""}],
}


def test_outward_requests_are_shown_but_not_approvable(scheduled_bridge):
    """git push and gh pr merge are outward: classified by the existing
    auto_guard rules, shown with the dashboard hint, refused from the phone."""
    bridge, requests, _ = scheduled_bridge
    requests.extend([PUSH, PR_MERGE])
    reply = asyncio.run(bridge._run_command({"cmd": "approvals"}))
    items = {i["requestId"]: i for i in reply["items"]}
    assert items["p123-4"]["approvable"] is False
    assert items["p123-5"]["approvable"] is False


def test_a_push_hidden_behind_escaped_whitespace_is_not_approvable(
        scheduled_bridge):
    """The decision reads the RAW command, never the rendered preview.

    The renderer escapes an invisible separator to its spelling
    (``repl_render.render_run_command``), and the spelling carries no
    whitespace for the outward rules to anchor on. Classifying the rendered
    text answers ``not outward`` for a ``git push`` whose words are separated
    by a TAB or a NO-BREAK SPACE -- so the bridge's ``approvable`` gate
    (bridge.py ``_outward`` / ``_approvals_list``) would let the phone
    approve a push. The classification therefore runs on the raw command
    (approvals.py ``describe``, where the request carries it) and travels
    to the bridge in ``flags.outward``. A real broker builds the flags:
    the request goes through ``ProtocolBroker.describe``, the same entry
    a real permission.asked event is published with.
    """
    bridge, requests, _ = scheduled_bridge
    from delfin.agent import terminal_confirm as tc
    from delfin.agent.service.approvals import ProtocolBroker

    def asked(command, shown):
        broker = ProtocolBroker(emit=lambda **_: None)
        req = tc.ConfirmRequest(
            kind=tc.CONFIRM, tool="bash",  # bash is a shell tool -> is_shell
            args={"command": command}, preview=shown)
        described = broker.describe(req)
        return described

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


def test_ok_n_on_an_outward_request_is_refused(scheduled_bridge):
    bridge, requests, calls = scheduled_bridge
    requests.extend([PUSH])
    check = {}

    async def run():
        listing = await bridge._run_command({"cmd": "approvals"})
        item = next(i for i in listing["items"]
                    if i["requestId"] == "p123-4")
        check["n"] = item["n"]
        check["check"] = listing["check"]
        return await bridge._run_command(
            {"cmd": "answer", "n": check["n"], "ok": True,
             "check": check["check"]})

    reply = asyncio.run(run())
    assert "error" in reply, reply
    assert not any(m == "permission.reply" for m, _ in calls)


def test_an_answer_from_a_non_owner_is_ignored(scheduled_bridge, tmp_path, monkeypatch):
    """handle() drops everything that is not the paired owner's message --
    even an ok <n> with a valid check."""
    bridge, _, calls = scheduled_bridge
    from delfin.messenger import gateway as gw
    from delfin.messenger import store

    class Daemon:
        async def send_chat(self, chat, text):
            return {"chatItems": [{"chatItem": {"meta": {"itemId": 1}}}]}
    class SyncBridge:
        def ask(self, command):
            return asyncio.run(bridge._run_command(command))

    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path))
    store.save("1")
    rooms = gw.Rooms(Daemon(), SyncBridge())
    rooms.owner = "1"
    listing = asyncio.run(bridge._run_command({"cmd": "approvals"}))
    n = listing["items"][0]["n"]
    rooms._approval_check = listing["check"]
    asyncio.run(rooms.handle({"sender": "9", "chat": "@1", "text": f"ok {n}"}))
    assert not any(m == "permission.reply" for m, _ in calls)
