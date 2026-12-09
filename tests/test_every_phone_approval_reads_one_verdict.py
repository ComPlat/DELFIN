"""Every way the phone approves reads one verdict: outward, protected or cut
stays at the computer.

The bridge has three paths by which a reply from the phone approves a
pending request: the numbered listing (``approvals`` / ``answer``), an
activated session's own pending request (``session`` -> ``approve`` /
``decide``), and a request in the room of a session outside the service
(``room`` -> ``answer``). Only the listing refused an OUTWARD request (git
push, gh pr create, a sending tool): it computed ``explicit`` from
``Bridge._outward``. The session path checked the action's length and
nothing else, the room path the ``protected`` mark and nothing else, so a
bare "yes" from the phone pushed a branch.

All three now read ``Bridge._phone_verdict`` -- protected, outward or longer
than what the path shows is never approved from the phone. Each path is
tested here with an outward request (red before the change on the session
and room paths), a protected one, and an ordinary one that stays
approvable (the control: the phone keeps its function). A denial stays
possible where the path accepted one before.
"""
from __future__ import annotations

import asyncio

import pytest

from delfin.agent.service.bridge import Bridge
from delfin.agent.service.redact import Redactor

YES_NO = [{"key": "y", "label": "yes", "detail": ""},
          {"key": "n", "label": "no", "detail": ""}]

#: A request as the service lists it, without the service's own
#: ``flags.outward`` (a dashboard-hosted session or an older broker sends
#: none): the bridge must classify it from the raw command itself.
PUSH = {"requestId": "r-push", "kind": "confirm", "tool": "bash",
        "command": "git push origin main", "preview": "$ git push origin main",
        "flags": {"shell": True}, "options": YES_NO}
#: The same with the service's verdict on it.
PUSH_FLAGGED = {**PUSH, "requestId": "r-push-f",
                "flags": {"shell": True, "outward": True}}
PROTECTED = {"requestId": "r-prot", "kind": "confirm", "tool": "write_file",
             "preview": "write .git/config", "options": YES_NO,
             "flags": {"write": True, "protected": True, "outward": False}}
PLAIN = {"requestId": "r-plain", "kind": "confirm", "tool": "bash",
         "command": "ls -la", "preview": "$ ls -la",
         "flags": {"shell": True, "outward": False}, "options": YES_NO}


@pytest.fixture
def rig(tmp_path, monkeypatch):
    """A bridge whose service has one activated session ``s1``."""
    from delfin.messenger import activation
    monkeypatch.setattr(activation, "_DIR", tmp_path / "activation")
    activation.configure("s1")
    redactor = Redactor()
    redactor._known = []
    redactor._loaded = float("inf")
    bridge = Bridge(allowed_uid=1, redactor=redactor)
    pending: list[dict] = []
    replies: list[dict] = []

    async def request(method, params=None):
        if method == "sessions.list":
            return {"sessions": [{"sessionId": "s1", "title": "chat"}]}
        if method == "session.pending":
            return {"pending": [dict(r) for r in pending]}
        if method == "permission.reply":
            replies.append(dict(params or {}))
            pending[:] = [r for r in pending
                          if r["requestId"] != params.get("requestId")]
            return {"applied": True}
        return {"ok": True}

    bridge._request = request
    return bridge, pending, replies


# -- an activated session's pending request -----------------------------------

async def _session_item(bridge, rid):
    reply = await bridge._cmd_session({"session": "s1", "action": "pending"})
    return next(i for i in reply["items"]
                if bridge._issued[i["id"]][1] == rid)


@pytest.mark.parametrize("req", [PUSH, PUSH_FLAGGED, PROTECTED],
                         ids=["outward", "outward-flagged", "protected"])
@pytest.mark.parametrize("action", ["approve", "decide"])
def test_a_session_request_that_must_stay_explicit_is_not_approved(
        rig, req, action):
    bridge, pending, replies = rig
    pending.append(dict(req))

    async def run():
        item = await _session_item(bridge, req["requestId"])
        assert item["phoneApproval"] is False, item
        params = {"session": "s1", "action": action, "id": item["id"]}
        if action == "decide":
            params["choice"] = "y"
        got = await bridge._cmd_session(params)
        assert got.get("error") and "explicit" in got["error"], got
        # The refusal is a denial the phone may still give.
        item = await _session_item(bridge, req["requestId"])
        got = await bridge._cmd_session(
            {"session": "s1", "action": "deny", "id": item["id"]})
        assert got.get("ok"), got
    asyncio.run(run())
    assert [r["choice"] for r in replies] == ["n"]


def test_a_session_request_that_is_ordinary_is_still_approved(rig):
    bridge, pending, replies = rig
    pending.append(dict(PLAIN))

    async def run():
        item = await _session_item(bridge, PLAIN["requestId"])
        assert item["phoneApproval"] is True, item
        got = await bridge._cmd_session(
            {"session": "s1", "action": "approve", "id": item["id"]})
        assert got.get("ok"), got
    asyncio.run(run())
    assert [r["choice"] for r in replies] == ["y"]


# -- the numbered listing (the path #1096 already held) -----------------------

@pytest.mark.parametrize("req", [PUSH, PUSH_FLAGGED, PROTECTED],
                         ids=["outward", "outward-flagged", "protected"])
def test_the_listing_reads_the_same_verdict(rig, req):
    bridge, pending, replies = rig
    pending.append(dict(req))
    listing = asyncio.run(bridge._cmd_approvals({}))
    item = listing["items"][0]
    assert item["explicit"] is True and item["approvable"] is False, item
    got = asyncio.run(bridge._cmd_answer(
        {"n": item["n"], "ok": True, "check": listing["check"]}))
    assert got.get("error"), got
    assert not replies


# -- a room request (a session outside the service) ---------------------------

def _room_record(rid, *, command="", preview="", tool="bash", **extra):
    return {"id": rid, "session_id": "s1", "kind": "confirm", "tool": tool,
            "command": command, "preview": preview or command, **extra}


@pytest.fixture
def room(rig, monkeypatch):
    bridge, _pending, _replies = rig
    records: list[dict] = []
    answered: list[tuple] = []

    async def _records():
        return list(records)

    from delfin.agent import file_confirm
    monkeypatch.setattr(bridge, "_room_records", _records)
    monkeypatch.setattr(bridge, "_room_code", lambda rid: "code-1")
    monkeypatch.setattr(file_confirm, "answer",
                        lambda rid, ok, **kw: answered.append((rid, ok)) or True)
    return bridge, records, answered


@pytest.mark.parametrize("record", [
    _room_record("1-push", command="git push origin main"),
    _room_record("1-pr", command="gh pr create --fill"),
    _room_record("1-prot", tool="write_file", preview="write .git/config",
                 protected=True),
    _room_record("1-long", command="echo " + "a" * 1500),
], ids=["outward-push", "outward-pr", "protected", "cut"])
def test_a_room_request_that_must_stay_explicit_is_not_approved(room, record):
    bridge, records, answered = room
    records.append(record)

    async def run():
        listing = await bridge._cmd_room({"action": "pending"})
        item = listing["items"][0]
        assert item["phoneApproval"] is False, item
        got = await bridge._cmd_room(
            {"action": "answer", "id": item["id"], "choice": "y"})
        assert got.get("error") and "explicit" in got["error"], got
    asyncio.run(run())
    assert not answered


def test_a_room_request_that_is_ordinary_is_still_approved(room):
    bridge, records, answered = room
    records.append(_room_record("1-ls", command="ls -la"))

    async def run():
        listing = await bridge._cmd_room({"action": "pending"})
        item = listing["items"][0]
        assert item["phoneApproval"] is True, item
        got = await bridge._cmd_room(
            {"action": "answer", "id": item["id"], "choice": "y"})
        assert got.get("ok"), got
    asyncio.run(run())
    assert answered == [("1-ls", True)]


# -- one rule ------------------------------------------------------------------

def test_every_phone_path_reads_the_one_verdict():
    """The listing, the session path and the room path each call
    ``_phone_verdict``; none computes ``explicit`` from its own pieces."""
    import inspect
    for name in ("_cmd_approvals", "_cmd_session", "_cmd_room"):
        src = inspect.getsource(getattr(Bridge, name))
        assert "_phone_verdict(" in src, name
        assert "self._outward(" not in src, name
