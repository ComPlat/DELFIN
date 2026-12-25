"""A run the phone never received is asked about again, not dropped.

``Rooms.schedule_news`` asked the bridge for the runs after the stored
sequence, then advanced that sequence for EVERY run it saw -- including
the ones whose message was never sent (send() returns [] when the phone
unpaired, when the room is not sendable, or when the daemon delivered
no chat item). The next poll asks AFTER the advanced sequence, so that
run's notification is lost forever. Measured on the base: with a daemon
that delivers nothing, the sequence still advances past the run.

The product path: the gateway's notification loop runs schedule_news as
one of its steps every 5 s (gateway.py, steps.insert(1, ...)), and
schedule_news asks the REAL Bridge for cmd "schedules" -- here over a
bridge wired to the real schedules store, with only the transport faked.
"""

from __future__ import annotations

import asyncio

import pytest

from delfin.agent import schedules
from delfin.messenger import store
from delfin.messenger.gateway import Rooms


class Daemon:
    """The transport. ``deliver``: whether send_chat answers with a chat
    item (a delivered message) or nothing at all."""

    def __init__(self, deliver: bool = True):
        self.sent, self.groups, self.invited = [], [], []
        self.deliver = deliver

    async def send_chat(self, chat, text):
        self.sent.append((chat, text))
        if self.deliver:
            return {"chatItems": [{"chatItem": {"meta": {"itemId": str(len(self.sent))}}}]}
        return {"chatItems": []}

    async def create_group(self, title):
        self.groups.append(title)
        return "#501"

    async def invite(self, chat, owner):
        self.invited.append((chat, owner))


class LiveBridge:
    """The gateway's ask() over the REAL Bridge command handler: the
    schedules come from the real schedules store, redacted and cut as in
    production."""

    def __init__(self, bridge):
        self.bridge = bridge
        self.calls = []

    def ask(self, command):
        self.calls.append(command)
        return asyncio.run(self.bridge._run_command(command))


@pytest.fixture
def rig(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path / "m"))
    monkeypatch.setenv("DELFIN_MESSENGER_LABEL", "Testrig")
    monkeypatch.setattr(schedules, "_DIR", tmp_path / "sched")
    store.save("7")
    workspace = tmp_path / "work"
    workspace.mkdir()
    entry = schedules.add("alle 2h x", workspace=str(workspace),
                          created_by="test", confirm=True)
    return tmp_path, entry


def _report(rig, entry, daemon, deliver=True):
    from delfin.agent.service.bridge import Bridge
    bridge = LiveBridge(Bridge(allowed_uid=1, service_path=rig / "none.sock"))
    rooms = Rooms(daemon, bridge)
    # The first look only learns where the record stands (no backlog).
    asyncio.run(rooms.schedule_news())
    schedules.record_run(entry, status="done", text="lauf eins")
    asyncio.run(rooms.schedule_news())
    return rooms, bridge


def test_an_undelivered_run_is_asked_about_again(rig, monkeypatch):
    """The red case: the send is REFUSED -> the run must stay on record.

    The fault is injected the way it arises in the field: ``send`` returns
    [] because the chat is no longer sendable (``_may_send`` flips, e.g.
    the schedules room is no longer ready), so the daemon is never touched
    and the notice never reaches the phone."""
    tmp_path, entry = rig
    daemon = Daemon(deliver=True)
    rooms, bridge = _report(tmp_path, entry, daemon)
    daemon.sent.clear()

    # The send is refused before the daemon is touched: _may_send flips.
    monkeypatch.setattr(rooms, "_may_send", lambda chat: False)
    # A second run, now the send is refused: send() returns [] untouched.
    schedules.record_run(entry, status="failed", text="lauf zwei")
    asyncio.run(rooms.schedule_news())
    assert daemon.sent == [], "the send must not have touched the daemon"
    last = schedules.last_seq()
    assert store.schedule_seq() is not None
    assert store.schedule_seq() < last, (
        f"the sequence advanced to {store.schedule_seq()} past a run that "
        f"was never delivered (last seq {last}): that notification is lost")


def test_a_delivered_run_advances_the_sequence(rig):
    """Control, green on BOTH sides: delivered -> asked past it."""
    tmp_path, entry = rig
    daemon = Daemon(deliver=True)
    rooms, bridge = _report(tmp_path, entry, daemon)
    chat = store.schedules_room()
    assert chat, "the schedules chat was never opened"
    assert any("lauf eins" in text for c, text in daemon.sent if c == chat)
    assert store.schedule_seq() == schedules.last_seq()


def test_a_send_the_daemon_took_counts_as_delivered(rig):
    """send() reached the daemon without raising but no item id came back
    (an unexpected reply shape): that is a delivered message. The run is
    sent once and the sequence moves past it, so it is neither repeated
    every poll nor holding back the runs after it."""
    tmp_path, entry = rig
    daemon = Daemon(deliver=True)
    rooms, bridge = _report(tmp_path, entry, daemon)
    daemon.deliver = False
    schedules.record_run(entry, status="failed", text="lauf zwei")
    asyncio.run(rooms.schedule_news())
    asyncio.run(rooms.schedule_news())
    assert sum("lauf zwei" in text for _, text in daemon.sent) == 1
    assert store.schedule_seq() == schedules.last_seq()


def test_a_refused_run_is_offered_three_times_then_passed_over(rig, monkeypatch, capsys):
    """A run refused before sending (chat not sendable) is held for at most
    three polls, then the sequence moves past it with a log line, so the
    runs after it are not held back for good."""
    tmp_path, entry = rig
    daemon = Daemon(deliver=True)
    rooms, bridge = _report(tmp_path, entry, daemon)
    daemon.sent.clear()
    monkeypatch.setattr(rooms, "_may_send", lambda chat: False)
    schedules.record_run(entry, status="failed", text="lauf zwei")
    for _ in range(3):
        asyncio.run(rooms.schedule_news())
        assert store.schedule_seq() < schedules.last_seq()
    asyncio.run(rooms.schedule_news())
    assert store.schedule_seq() == schedules.last_seq()
    assert daemon.sent == []
    assert "not sendable after 3 polls, passed over" in capsys.readouterr().err


def test_a_refusal_that_clears_still_delivers_the_run(rig, monkeypatch):
    tmp_path, entry = rig
    daemon = Daemon(deliver=True)
    rooms, bridge = _report(tmp_path, entry, daemon)
    daemon.sent.clear()
    sendable = {"now": False}
    real_may_send = rooms._may_send
    monkeypatch.setattr(rooms, "_may_send",
                        lambda chat: sendable["now"] and real_may_send(chat))
    schedules.record_run(entry, status="failed", text="lauf zwei")
    asyncio.run(rooms.schedule_news())
    assert store.schedule_seq() < schedules.last_seq()
    sendable["now"] = True
    asyncio.run(rooms.schedule_news())
    assert any("lauf zwei" in text for _, text in daemon.sent)
    assert store.schedule_seq() == schedules.last_seq()
