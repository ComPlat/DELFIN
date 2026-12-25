"""A schedule run is not marked reported when the gateway could not send it.

``Rooms.schedule_news`` advanced ``schedule_seq`` unconditionally, even when
``send()`` never sent (the pairing flipped or ``_may_send`` refused the
chat and send answered []). The next poll asks ``after=seq``, so that run's
notification was lost for good.

Driven through the scheduled step itself, on the schedules-chat rig of
test_the_phone_manages_and_hears_its_schedules.py.
"""

from __future__ import annotations

import asyncio

import pytest

from delfin.messenger import store
from delfin.messenger.gateway import Rooms


class _Daemon:
    def __init__(self):
        self.sent, self.groups, self.invited = [], [], []

    async def send_chat(self, chat, text):
        self.sent.append((chat, text))
        return {"chatItems": [{"chatItem": {"meta": {"itemId": len(self.sent)}}}]}

    async def create_group(self, title):
        self.groups.append(title)
        return "#" + str(500 + len(self.groups))

    async def invite(self, chat, owner):
        self.invited.append((chat, owner))


class _Bridge:
    """Schedules replies; ``revoke`` makes the pairing lapse at poll time."""

    def __init__(self):
        self.runs, self.revoke = [], False

    def ask(self, command):
        if command["cmd"] == "schedules":
            after = int(command.get("after") or 0)
            if self.revoke:
                # The phone's verification is withdrawn after the poll was
                # admitted and before the run is sent: paired() answers False
                # when send() is reached.
                store.revoke_contact("7", by="test")
            return {"ok": True, "host": "pi", "schedules": [],
                    "runs": [r for r in self.runs if r["seq"] > after],
                    "last": max([r["seq"] for r in self.runs] or [0])}
        raise AssertionError(command)


@pytest.fixture
def rig(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path / "m"))
    monkeypatch.setenv("DELFIN_MESSENGER_LABEL", "Pi")
    store.save("7")
    daemon, bridge = _Daemon(), _Bridge()
    rooms = Rooms(daemon, bridge)
    store.set_schedules_room("#500", owner="7")
    store.set_schedule_seq(0, owner="7")
    bridge.runs = [{"seq": 1, "id": 3, "status": "done", "text": "erster Lauf",
                    "costUsd": 0.0, "task": "Jobs", "when": "täglich 07:30",
                    "notify": "always"}]
    return rooms, daemon, bridge


def test_a_run_whose_pairing_lapsed_is_not_marked_reported(rig):
    rooms, daemon, bridge = rig
    bridge.revoke = True
    asyncio.run(rooms.schedule_news())
    assert not daemon.sent
    # The seq must NOT have advanced: the run was never reported.
    assert store.schedule_seq() == 0, (
        "the run's seq was advanced although nothing was sent; its "
        "notification is lost forever")


def test_the_run_is_reported_on_the_next_paired_poll(rig):
    rooms, daemon, bridge = rig
    bridge.revoke = True
    asyncio.run(rooms.schedule_news())
    assert not daemon.sent
    # Pair again: the same run is still pending and now goes out.
    store.save("7")
    bridge.revoke = False
    asyncio.run(rooms.schedule_news())
    assert any("erster Lauf" in text for _chat, text in daemon.sent)
    assert store.schedule_seq() == 1
