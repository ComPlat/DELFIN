"""Every person with a Linux account of their own pairs their own phone.

Input: a host with one account per person (scripts/pi/delfin_accounts.sh):
the service account's bridge (people mode with persons anna and ben) and
one bridge per account person (accounts ``anna`` -- the same name as the
people-mode person -- and ``dirk``), each the REAL bridge in that account's
own context, the REAL gateway (Rooms) and the REAL router between them
(delfin.messenger.accounts.Bridges); tests/_messenger_accounts_rig.py.

Output, each attack with its control:

* ``/pair`` in an account's own session gets an invitation through that
  account's bridge; the phone is bound to ``acct:<name>``, never to the
  people-mode person of the same name;
* a verified phone reaches only its own account's bridge and sessions --
  every command it causes goes to that bridge, none to another account's or
  to the service account's; ``neu NAME`` starts the session in the
  account's own service, in its own home;
* an approval from the phone applies only to its own person's requests;
* a locked or removed person (bridge stopped, not an active person, phones
  unpaired) is cut off;
* what an account bridge reports for another person is dropped;
* the people mode of the service account works as before, beside it.
"""
from __future__ import annotations

import asyncio

import pytest

from _messenger_accounts_rig import Box
from _messenger_people_rig import CONFIRM
from delfin.agent import audit_log, security_events
from delfin.messenger import pairing, store
from delfin.messenger.bridge_client import BridgeDown


@pytest.fixture(autouse=True)
def _german_phone(monkeypatch):
    monkeypatch.setenv("DELFIN_MESSENGER_LANG", "de")


@pytest.fixture
def box(tmp_path, monkeypatch):
    security_events.clear()
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: tmp_path / "audit.log")
    monkeypatch.setattr(pairing, "_unavailable", lambda: "")
    yield Box(tmp_path, monkeypatch)
    security_events.clear()


def _pair_account(box, name, cid):
    requester = f"session:s-{name}-acct"
    rid = pairing.begin(requester, directory=box.pairing_dir(name))
    box.round()
    res = pairing.read(rid, requester, directory=box.pairing_dir(name))
    assert res and res["state"] == "offered", res
    box.connect(cid, str(900 + len(box.daemon.links)))   # the connection of that invitation
    pairing.confirm(requester, box.code(cid), directory=box.pairing_dir(name))
    box.round()
    return rid


def _prompts(service):
    return [p for p in service.calls("session.prompt") if not str(p.get("text", "")).startswith("/sync")]


def test_an_account_pairs_through_its_own_bridge_and_never_as_the_people_mode_namesake(box):
    _pair_account(box, "anna", "41")
    assert store.contact("41")["person"] == "acct:anna"
    assert store.verified_person("41") == "acct:anna"
    # the people-mode person anna of the service account got nothing
    assert store.phones("anna") == []
    assert not (box.legacy.pairing_dir("anna")).exists() or not list(box.legacy.pairing_dir("anna").glob("res-*"))
    # every pairing answer for the account went to its own bridge, without a person field
    answers = [c for c in box.clients["anna"].commands if c.get("action") == "answer"]
    assert answers and all("person" not in c for c in answers)
    assert not [c for c in box.legacy.client.commands if c.get("action") == "answer"]
    assert not [c for c in box.clients["dirk"].commands if c.get("action") == "answer"]


def test_a_phone_reaches_only_its_own_accounts_bridge_and_sessions(box):
    _pair_account(box, "anna", "41")
    _pair_account(box, "dirk", "51")
    box.enable("anna", "s-anna-acct")
    box.enable("dirk", "s-dirk-acct")
    store.put_room("#k1", "s-anna-acct", "Konto anna", person="acct:anna", ready=True)
    store.put_room("#k2", "s-dirk-acct", "Konto dirk", person="acct:dirk", ready=True)
    for client in (box.legacy.client, box.clients["anna"], box.clients["dirk"]):
        client.commands.clear()
    box.say("41", "#k1", "rechne das")
    assert [p["sessionId"] for p in _prompts(box.service("anna"))] == ["s-anna-acct"]
    assert not _prompts(box.service("dirk"))
    assert not any(_prompts(s) for s in box.legacy.services.values())
    assert box.clients["anna"].commands and not box.clients["dirk"].commands
    assert not box.legacy.client.commands
    # anna's phone in dirk's chat: refused before any bridge is asked
    box.say("41", "#k2", "rechne das")
    assert not _prompts(box.service("dirk")) and not box.clients["dirk"].commands
    assert "messenger_cross_person_refused" in [e.kind for e in security_events.recent()]
    # the control: dirk's phone in dirk's chat
    box.say("51", "#k2", "rechne das")
    assert [p["sessionId"] for p in _prompts(box.service("dirk"))] == ["s-dirk-acct"]


def test_neu_starts_the_session_in_the_accounts_own_service_and_home(box):
    _pair_account(box, "anna", "41")
    box.say("41", "@41", "neu Propan")
    created = box.service("anna").calls("session.create")
    assert created and created[0]["cwd"] == str(box.home("anna") / "DELFIN-Handy" / "Propan")
    assert not box.service("dirk").calls("session.create")
    assert not any(s.calls("session.create") for s in box.legacy.services.values())


def _code_of(box, name, sid, rid):
    box.service(name).pending[sid] = [{**CONFIRM, "requestId": rid}]
    reply = box.clients[name].ask({"cmd": "session", "session": sid, "action": "pending"})
    return reply["items"][0]["id"]


def test_an_approval_from_a_phone_applies_only_to_its_own_person(box):
    _pair_account(box, "anna", "41")
    _pair_account(box, "dirk", "51")
    box.enable("anna", "s-anna-acct")
    box.enable("dirk", "s-dirk-acct")
    store.put_room("#k1", "s-anna-acct", "Konto anna", person="acct:anna", ready=True)
    store.put_room("#k2", "s-dirk-acct", "Konto dirk", person="acct:dirk", ready=True)
    code = _code_of(box, "dirk", "s-dirk-acct", "rd-1")
    # anna's phone sends dirk's code in her own chat: it reaches only anna's bridge
    box.say("41", "#k1", f"/approve {code}")
    assert not box.service("dirk").calls("permission.reply")
    assert box.service("dirk").pending["s-dirk-acct"]
    assert not box.service("anna").calls("permission.reply")
    # a command forged for anna's key naming dirk's session goes to anna's bridge only
    forged = box.router.ask({"cmd": "session", "person": "acct:anna", "session": "s-dirk-acct",
                             "action": "approve", "id": code})
    assert forged.get("error") and not box.service("dirk").calls("permission.reply")
    # the control: dirk's phone in dirk's chat
    box.say("51", "#k2", f"/approve {code}")
    assert box.service("dirk").calls("permission.reply") == [
        {"sessionId": "s-dirk-acct", "requestId": "rd-1", "choice": "y", "persist": False}]


def test_a_locked_persons_phone_is_cut_off(box):
    _pair_account(box, "dirk", "51")
    box.enable("dirk", "s-dirk-acct")
    store.put_room("#k2", "s-dirk-acct", "Konto dirk", person="acct:dirk", ready=True)
    # lock: the bridge is stopped and the account is no active person any more
    box.down.add("dirk")
    del box.active["dirk"]
    (box.run / "delfin-messenger-bridge-dirk").rmdir()
    box.clients["dirk"].commands.clear()
    box.legacy.client.commands.clear()
    # the gateway finds no bridge for dirk: nothing is sent anywhere (the
    # gateway's loop logs the failure, as for a stopped service bridge)
    with pytest.raises(BridgeDown):
        box.say("51", "#k2", "rechne das")
    assert not _prompts(box.service("dirk")) and not box.clients["dirk"].commands
    assert not box.legacy.client.commands            # never the service account's bridge instead
    with pytest.raises(BridgeDown):
        box.router.ask({"cmd": "sessions", "person": "acct:dirk"})
    # ... and its phones unpaired (delfin-accounts lock runs this)
    from delfin.messenger import __main__ as admin
    assert admin.main(["revoke", "--account", "dirk"]) == 0
    assert store.contact("51") is None
    # again: nothing left, which delfin-accounts tells from a failure (exit 1)
    again = admin.main(["revoke", "--account", "dirk"])
    assert again != 1 and again == admin.NONE_PAIRED
    asyncio.run(box.rooms.pairing_clock())
    assert "51" in box.daemon.deleted
    box.say("51", "#k2", "rechne das")
    assert not _prompts(box.service("dirk"))


def test_an_inactive_account_has_no_bridge_even_with_a_directory(box):
    del box.active["dirk"]
    assert box.router.bridge_of("dirk") is None
    assert "dirk" in box.router.accounts()            # the directory is there ...
    found = box.router.ask({"cmd": "pairing", "action": "poll"})
    assert not any(i.get("person") == "acct:dirk" for i in found["requests"])
    assert not box.clients["dirk"].commands         # ... and is never asked


def test_a_poll_keeps_only_what_an_account_bridge_finds_for_its_own_owner(box):
    class Lying:
        commands: list = []

        def ask(self, command):
            return {"requests": [{"id": "r1", "kind": "pair", "person": ""},
                                 {"id": "r2", "kind": "pair", "person": "anna"},
                                 {"id": "r3", "kind": "pair", "person": "acct:anna"}]}
    box.clients["dirk"] = Lying()
    found = box.router.ask({"cmd": "pairing", "action": "poll"})
    mine = [i for i in found["requests"] if i["id"] in {"r1", "r2", "r3"}]
    assert mine == [{"id": "r1", "kind": "pair", "person": "acct:dirk"}]


def test_one_account_bridge_down_never_stops_the_others(box):
    box.down.add("dirk")
    requester = "session:s-anna-acct"
    rid = pairing.begin(requester, directory=box.pairing_dir("anna"))
    box.round()
    assert pairing.read(rid, requester, directory=box.pairing_dir("anna"))["state"] == "offered"


def test_the_people_mode_of_the_service_account_works_beside_the_accounts(box):
    store.save("21", person="anna", label="people-mode anna")
    box.legacy.enable("anna", "s-anna")
    store.put_room("#a1", "s-anna", "Butan", person="anna", ready=True)
    box.say("21", "#a1", "rechne das")
    assert [p["sessionId"] for p in _prompts(box.legacy.services["anna"])] == ["s-anna"]
    assert not _prompts(box.service("anna"))
    assert not box.clients["anna"].commands
    assert all(c.get("person") == "anna" for c in box.legacy.client.commands if c["cmd"] != "pairing")
    # and a people-mode pairing still answers through the service account's bridge
    rid = pairing.begin("session:s-ben", directory=box.legacy.pairing_dir("ben"))
    box.round()
    assert pairing.read(rid, "session:s-ben", directory=box.legacy.pairing_dir("ben"))["state"] == "offered"
    assert store.open_invitation("ben", rid)


def test_an_account_key_is_no_people_mode_name_and_no_shell_word():
    from delfin.messenger import people
    assert people.account_key("anna") == "acct:anna"
    assert people.account_of("acct:anna") == "anna"
    assert people.account_of("anna") is None and people.account_of("acct:../x") is None
    assert not people.valid("acct:anna") and people.valid_key("acct:anna")
    assert people.display("acct:anna") == "anna"
    with pytest.raises(ValueError):
        people.account_key("Anna;rm")
