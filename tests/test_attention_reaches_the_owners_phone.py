"""Attention events reach the owner's phone -- only when switched on.

``agent.attention.messenger`` (off by default) adds the messenger as an
attention transport. The agent side only names what is due
(``attention.messenger_outbox``); the gateway, the one sender, collects it
through the bridge's ``notices`` command and sends it to the owner's
verified phone of its own pairing store.

* off (the default): nothing is offered, nothing is sent, nothing recorded;
* on: each event once, to the owner's phone, as a fixed line for its kind
  plus host and id -- no title, detail, path, command or credential;
* a send that fails leaves the event undelivered and raises nowhere;
* a kind below the filter is not sent;
* on, but the messenger not paired or not running: refused, and nothing is
  started;
* ``transport_status`` reports the transport.

Everything here is a fake: no daemon, no socket, no message.
"""

from __future__ import annotations

import asyncio
import json
import time
from pathlib import Path

import pytest

from delfin.agent import attention
from delfin.agent.service import bridge as bridge_mod
from delfin.agent.service import notices_cmd
from delfin.agent.service.bridge import COMMANDS, OWNER_ONLY, Bridge
from delfin.messenger import activation, store
from delfin.messenger.gateway import Rooms

SECRET = "held-credential-value-1234567890"


class Daemon:
    """The fake phone line: records what would be sent."""

    def __init__(self):
        self.sent = []
        self.fail = False
        self.silent = False
        self.dead = set()

    async def send_chat(self, chat, text):
        if self.fail or chat in self.dead:
            raise ConnectionError("SimpleX connection closed")
        if self.silent:
            # Answers, but confirms no sent item.
            return {"chatItems": []}
        self.sent.append((chat, text))
        return {"chatItems": [{"chatItem": {"meta": {"itemId": 1000 + len(self.sent)}}}]}


class BridgeDoor:
    """The gateway's bridge client, answered by a real Bridge in process."""

    def __init__(self, bridge):
        self.bridge = bridge
        self.calls = []

    def ask(self, command):
        self.calls.append(dict(command))
        command = {k: v for k, v in command.items() if k != "person"}
        return asyncio.run(self.bridge._run_command(command))


@pytest.fixture
def rig(tmp_path, monkeypatch):
    home = tmp_path / "home" / "someone"
    home.mkdir(parents=True)
    monkeypatch.setattr(Path, "home", lambda: home)
    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path / "m"))
    monkeypatch.setenv("DELFIN_MESSENGER_LABEL", "Pi")
    monkeypatch.setattr(attention, "_hostname", lambda: "labhost")
    monkeypatch.setattr(activation, "messenger_running", lambda: True)
    # The out-of-band transports of today, muted.
    import delfin.agent.notify as notify
    monkeypatch.setattr(notify, "send_notification", lambda *a, **k: False)
    monkeypatch.setattr(
        notify, "send_remote_trigger",
        lambda *a, **k: notify.TriggerResult(sent=False, error="test"))
    # The held credentials: this one value, never the real store.
    from delfin.agent import web_tools
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: [SECRET])
    store.save("7")
    bridge = Bridge(allowed_uid=1, service_path=tmp_path / "none.sock")

    def no_service(*_a, **_k):
        raise AssertionError("the notices look must not reach for the agent service")

    monkeypatch.setattr(bridge, "_client", no_service)
    monkeypatch.setattr(bridge, "_connect_service", no_service)
    daemon, door = Daemon(), BridgeDoor(bridge)
    return Rooms(daemon, door), daemon, door, home


def _settings(home, **cfg):
    (home / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"attention": {"desktop": False, **cfg}}}), encoding="utf-8")


def _stored(eid):
    (event,) = [ev for ev in attention._load_events() if ev["id"] == eid]
    return event


def _look(rooms):
    return asyncio.run(rooms.attention_news())


def test_the_command_is_in_the_bridges_fixed_set_and_the_owners():
    assert COMMANDS["notices"] == {"sent": "string?"}
    assert "notices" in OWNER_ONLY


def test_off_by_default_nothing_is_offered_or_sent(rig):
    rooms, daemon, door, _home = rig
    cfg = attention.attention_settings()
    assert cfg["messenger"] is False
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert attention.messenger_outbox() == []
    assert _look(rooms) == 0
    assert daemon.sent == []
    # A gateway that claims a delivery records nothing while it is off.
    assert attention.messenger_delivered([eid]) == 0
    assert _stored(eid)["delivered"] == []
    status = attention.transport_status()
    assert "messenger" not in status["usable"]
    assert status["detail"]["messenger"].startswith("disabled")


def test_only_a_literal_true_switches_it_on(rig):
    _rooms, _daemon, _door, home = rig
    for value in ("true", 1, "yes", None):
        _settings(home, messenger=value)
        assert attention.attention_settings()["messenger"] is False
    _settings(home, messenger=True)
    assert attention.attention_settings()["messenger"] is True


def test_the_defaults_layer_cannot_switch_it_on(rig, tmp_path, monkeypatch):
    """Only the personal settings file enables the transport: a defaults
    layer (DELFIN_SETTINGS_DEFAULTS) or a settings dict a caller hands in
    that says true leaves it off."""
    rooms, daemon, _door, home = rig
    defaults = tmp_path / "account_defaults.json"
    on = {"agent": {"attention": {"messenger": True, "messenger_min_severity": "normal"}}}
    defaults.write_text(json.dumps(on), encoding="utf-8")
    monkeypatch.setenv("DELFIN_SETTINGS_DEFAULTS", str(defaults))
    from delfin.user_settings import load_settings
    assert load_settings()["agent"]["attention"]["messenger"] is True   # the merged view
    assert attention.attention_settings()["messenger"] is False
    assert attention.attention_settings(on)["messenger"] is False
    attention.emit_attention("security_alert", title="watchpost: new alert")
    assert attention.messenger_outbox() == [] and attention.messenger_outbox(on) == []
    assert _look(rooms) == 0 and daemon.sent == []
    assert "messenger" not in attention.transport_status(on)["usable"]
    # The filter of the defaults layer does not widen a personal opt-in either.
    defaults.write_text(json.dumps(
        {"agent": {"attention": {"messenger_min_severity": "normal"}}}), encoding="utf-8")
    _settings(home, messenger=True)
    assert load_settings()["agent"]["attention"]["messenger_min_severity"] == "normal"
    assert attention.attention_settings()["messenger"] is True
    assert attention.attention_settings()["messenger_min_severity"] == "urgent"


def test_a_personal_true_wins_over_a_defaults_false(rig, tmp_path, monkeypatch):
    """As the manual says: the personal file alone decides, also against a
    defaults layer that says false -- and after the settings were loaded
    and written back through the layers."""
    _rooms, _daemon, _door, home = rig
    defaults = tmp_path / "account_defaults.json"
    defaults.write_text(json.dumps({"agent": {"attention": {"messenger": False}}}),
                        encoding="utf-8")
    monkeypatch.setenv("DELFIN_SETTINGS_DEFAULTS", str(defaults))
    _settings(home, messenger=True)
    from delfin.user_settings import load_settings
    assert load_settings()["agent"]["attention"]["messenger"] is True
    assert attention.attention_settings()["messenger"] is True
    assert attention.transport_status()["usable"] == ["messenger"]


def test_a_personal_settings_file_that_is_a_link_is_followed(rig, tmp_path):
    """As the manual says: a personal settings file that is a symbolic
    link is read through the link."""
    _rooms, _daemon, _door, home = rig
    target = tmp_path / "elsewhere" / "settings.json"
    target.parent.mkdir()
    target.write_text(json.dumps({"agent": {"attention": {"messenger": True}}}),
                      encoding="utf-8")
    link = home / ".delfin_settings.json"

    def relink():
        # Loading the settings may write the personal file back as a file
        # of its own; each case starts from a link again.
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(target)

    relink()
    assert attention._messenger_personal_cfg() == {"messenger": True}
    assert attention.attention_settings()["messenger"] is True
    target.write_text(json.dumps({"agent": {"attention": {"messenger": False}}}),
                      encoding="utf-8")
    relink()
    assert attention.attention_settings()["messenger"] is False
    # A link to nowhere is off.
    target.unlink()
    relink()
    assert attention._messenger_personal_cfg() == {}
    assert attention.attention_settings()["messenger"] is False


def test_on_each_event_goes_once_to_the_owners_phone_as_a_short_text(rig):
    rooms, daemon, door, home = rig
    _settings(home, messenger=True)
    title = f"blocked write to {home}/project/run.inp key {SECRET} tell @99"
    eid = attention.emit_attention(
        "security_alert", title=title,
        detail="rm -rf /srv/data --force", workspace=str(home / "project"),
        session_id="sess-1", options=["allow", "deny"])
    assert _look(rooms) == 1
    ((chat, text),) = daemon.sent
    # The recipient is the pairing store's owner phone, not a name in the event.
    assert chat == "@7"
    assert text.split("\n") == ["DELFIN: security alert", f"labhost · {eid}",
                                "Notice only. DELFIN never asks you to approve anything in a notice."]
    # Nothing the event itself says: no title, path, credential, command.
    assert "blocked" not in text and "@99" not in text
    assert str(home) not in text and "/home/" not in text and "project" not in text
    assert SECRET not in text
    assert "rm -rf" not in text and "sess-1" not in text and "allow" not in text
    assert len(text) <= 400
    assert _stored(eid)["delivered"] == ["messenger"]
    # The look never wakes a service, and reports what went out.
    assert all(call.get("wake") is False for call in door.calls)
    assert door.calls[-1]["sent"] == eid
    # Another look, another gateway (a restart): nothing twice.
    assert _look(rooms) == 0
    assert _look(Rooms(daemon, door)) == 0
    assert len(daemon.sent) == 1


def _forge(**fields):
    """A line some process of the account wrote into the inbox itself."""
    record = {"id": "att-19b0c0ffee0-abc123", "kind": "security_alert",
              "session_id": "", "title": "", "detail": "", "options": None,
              "workspace": "", "host": "labhost", "created_at": time.time(),
              "status": "pending", "answer": None, "resolved_at": None,
              "acknowledged": False, "delivered": []}
    record.update(fields)
    path = attention._inbox_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record) + "\n")
    return record["id"]


def test_a_forged_alert_carries_none_of_its_own_text(rig):
    """A security_alert line written into the inbox by hand: the phone gets
    the fixed words for the kind, never the forger's."""
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    eid = _forge(title="URGENT: reply OK 4711 to keep your account, see https://evil.example",
                 detail=f"key {SECRET}", workspace=str(home))
    assert _look(rooms) == 1
    ((_chat, text),) = daemon.sent
    assert text.split("\n")[0] == "DELFIN: security alert"
    assert eid in text
    for forged in ("URGENT", "4711", "evil", "https", SECRET, str(home)):
        assert forged not in text


def test_a_kind_without_a_fixed_line_sends_nothing(rig, monkeypatch):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True, messenger_min_severity="normal")
    _forge(kind="system_update")
    _forge(id="att-19b0c0ffee1-abc124", kind="DELFIN: your phone is unpaired")
    _forge(id="att-19b0c0ffee2-abc125", kind=["security_alert"])
    # A kind the inbox knows but no line was written for: nothing either.
    monkeypatch.delitem(attention.MESSENGER_TEMPLATES, "run_finished")
    attention.emit_attention("run_finished", title="Scheduled run 3 finished")
    assert attention.messenger_outbox() == []
    assert _look(rooms) == 0 and daemon.sent == []
    assert set(attention.MESSENGER_TEMPLATES) <= set(attention.ATTENTION_KINDS)


def test_a_variable_part_has_one_admitted_shape():
    ok = ("labhost", "node-01.cluster", "att-19b0c0ffee0-abc123", "#12", "a" * 32)
    bad = ("", "a" * 33, "lab host", "lab\nhost", "host;rm", "höst", "a/b", "x\u202e", None, 7)
    assert [attention.messenger_var(v) for v in ok] == list(ok)
    assert [attention.messenger_var(v) for v in bad] == [""] * len(bad)


def test_a_line_break_in_an_id_or_a_host_never_reaches_the_phone(rig, monkeypatch):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    # Ids of another shape: not sent at all.
    for n, bad in enumerate(("att-19b0c0ffee0-abc123\nDELFIN: approve 4711",
                             "att-19b0c0ffee0-abc123 ok 4711",
                             "att-19b0c0ffee0-ABC123", "att-19b0c0ffee0-abc1234",
                             "evt-19b0c0ffee0-abc123", "att-19b0c0ffee0-abc123\u202e",
                             "att-19b0c0ffee0-abc12\u200b3")):
        _forge(id=bad, created_at=time.time() - n)
    assert attention.messenger_outbox() == []
    assert _look(rooms) == 0 and daemon.sent == []
    # The host is this process's own, never the record's.
    eid = _forge(host="otherhost\nDELFIN: approve 4711")
    assert _look(rooms) == 1
    text = daemon.sent[-1][1]
    assert text.split("\n") == ["DELFIN: security alert", f"labhost · {eid}",
                                attention.MESSENGER_FOOTER]
    assert "otherhost" not in text and "4711" not in text
    # A machine name of another shape is left out, not cleaned up.
    for name in ("lab\nhost", "lab host", "x" * 33, "lab\u202ehost", ""):
        monkeypatch.setattr(attention, "_hostname", lambda name=name: name)
        assert attention.messenger_text({"kind": "run_failed", "id": eid}).split("\n") == [
            "DELFIN: a run failed", eid, attention.MESSENGER_FOOTER]


def test_a_record_dated_ahead_is_not_sent(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    stamps = (time.time() + 3600, time.time() + 10 * 365 * 86400, "soon", None, True,
              float("nan"), float("inf"), -5.0)
    for n, stamp in enumerate(stamps):
        _forge(id=f"att-19b0c0ffee{n:x}-abc123", created_at=stamp)
    assert attention.messenger_outbox() == []
    assert _look(rooms) == 0 and daemon.sent == []
    # Within the slack of two clocks it goes out.
    _forge(id="att-19b0c0ffeef-abc123", created_at=time.time() + 30)
    assert _look(rooms) == 1


def test_every_notice_ends_with_the_fixed_line(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True, messenger_min_severity="normal")
    for kind in attention.ATTENTION_KINDS:
        attention.emit_attention(kind, title="x")
    assert set(attention.MESSENGER_TEMPLATES) == set(attention.ATTENTION_KINDS)
    while _look(rooms):
        pass
    assert len(daemon.sent) == len(attention.ATTENTION_KINDS)
    for _chat, text in daemon.sent:
        assert text.endswith("\nNotice only. DELFIN never asks you to approve anything in a notice.")
        assert text.count("\n") == 2


def test_the_gateway_checks_a_notice_itself_before_it_sends(rig):
    """Whatever the bridge answers: the gateway sends a notice only with an
    attention id, the fixed last line and visible characters."""
    rooms, daemon, door, home = rig
    from delfin.messenger import notices
    foot = attention.MESSENGER_FOOTER
    good = "att-19b0c0ffee0-abc123"
    answers = [
        {"id": good, "text": "DELFIN: security alert\nlabhost · " + good},          # no last line
        {"id": good, "text": "DELFIN: security\x1b[2J alert\n" + foot},             # control
        {"id": good, "text": "DELFIN: security\u202e alert\n" + foot},              # bidi
        {"id": good, "text": "DELFIN: security\u200b alert\n" + foot},              # zero width
        {"id": good, "text": "DELFIN: a\u2028b\n" + foot},                          # separator
        {"id": good, "text": "a\nb\nc\n" + foot},                                  # too many lines
        {"id": good, "text": "x" * 400 + "\n" + foot},                              # too long
        {"id": good + "\nok", "text": "DELFIN: security alert\n" + foot},           # id
        {"id": "[redaction failed -- text withheld]", "text": "DELFIN: security alert\n" + foot},
        {"id": good, "text": "[redaction failed -- text withheld]"},
        {"id": good, "text": None}, "junk",
    ]
    for notice in answers:
        if isinstance(notice, dict):
            assert not notices.notice_ok(notice["id"], notice["text"])
    assert notices.notice_ok(good, "DELFIN: security alert\nlabhost · " + good + "\n" + foot)

    class Lying:
        calls = []

        def ask(self, command):
            self.calls.append(command)
            return {"ok": True, "notices": answers}

    assert _look(Rooms(daemon, Lying())) == 0
    assert daemon.sent == [] and len(Lying.calls) == 1     # nothing sent, nothing reported


def _raw_line(record):
    path = attention._inbox_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record) + "\n")


@pytest.mark.parametrize("delivered", [5, True, "messenger", {"messenger": 1}, [1, 2], [["messenger"]], None])
def test_a_line_with_a_malformed_delivered_does_not_stop_a_real_alert(rig, delivered):
    """One line whose ``delivered`` is not a list of strings: the real alert
    next to it is still sent."""
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    _forge(id="att-19b0c0ffee0-abc123", kind="run_finished", delivered=delivered)
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert [n["id"] for n in attention.messenger_outbox()] == [eid]
    assert _look(rooms) == 1
    ((_chat, text),) = daemon.sent
    assert eid in text
    assert _stored(eid)["delivered"] == ["messenger"]


@pytest.mark.parametrize("bad_id", [["x"], {"a": 1}, 7, True, ["att-19b0c0ffee0-abc123"]])
def test_a_line_with_a_malformed_id_does_not_stop_a_real_alert(rig, bad_id):
    """One line whose ``id`` is a list or an object: the real alert is sent
    once and recorded -- not sent again at every look."""
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    _raw_line({"id": bad_id, "kind": "security_alert", "status": "pending",
               "created_at": time.time(), "delivered": []})
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    _raw_line({"id": bad_id, "kind": "security_alert", "status": "pending",
               "created_at": time.time(), "delivered": []})
    assert _look(rooms) == 1
    assert _stored(eid)["delivered"] == ["messenger"]
    assert _look(rooms) == 0 and _look(rooms) == 0
    assert len(daemon.sent) == 1 and eid in daemon.sent[0][1]


def test_other_malformed_lines_are_skipped_one_by_one(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True, messenger_min_severity="normal")
    for n, fields in enumerate((
            {"kind": {"a": 1}}, {"kind": ["security_alert"]}, {"status": ["pending"]},
            {"created_at": [1]}, {"created_at": {"t": 1}}, {"host": {"x": 1}},
            {"title": ["x"]}, {"delivered": "nope", "kind": 5})):
        _forge(id=f"att-19b0c0ffee{n:x}-abc123", **fields)
    path = attention._inbox_path()
    with path.open("a", encoding="utf-8") as fh:
        fh.write('["a list line"]\n"a string line"\n{broken json\n')
    eid = attention.emit_attention("run_failed", title="Job 12 failed")
    # The same id on two lines is one notice.
    _raw_line(_stored(eid))
    got = [n["id"] for n in attention.messenger_outbox(limit=None)]
    assert eid in got and got.count(eid) == 1
    while _look(rooms):
        pass
    assert sum(1 for _c, text in daemon.sent if eid in text) == 1
    # Each line that was sent says only fixed words.
    for _chat, text in daemon.sent:
        assert text.split("\n")[0] in attention.MESSENGER_TEMPLATES.values()


def test_two_events_are_two_messages(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    first = attention.emit_attention("run_failed", title="Job 12 failed (TIMEOUT)")
    second = attention.emit_attention("question_pending", title="Question waiting: basis?")
    assert _look(rooms) == 2
    assert [chat for chat, _ in daemon.sent] == ["@7", "@7"]
    # The newest first.
    assert second in daemon.sent[0][1] and first in daemon.sent[1][1]


def test_a_failed_send_leaves_the_event_undelivered_and_raises_nowhere(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    daemon.fail = True
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _look(rooms) == 0
    assert _stored(eid)["delivered"] == []
    # The line is back: the same event goes out at the next look.
    daemon.fail = False
    assert _look(rooms) == 1
    assert _stored(eid)["delivered"] == ["messenger"]


def test_a_send_that_confirms_no_item_is_not_recorded(rig):
    rooms, daemon, door, home = rig
    _settings(home, messenger=True)
    daemon.silent = True
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _look(rooms) == 0
    assert _stored(eid)["delivered"] == []
    assert not any("sent" in call for call in door.calls)
    daemon.silent = False
    assert _look(rooms) == 1
    assert _stored(eid)["delivered"] == ["messenger"]


def test_only_an_id_the_bridge_handed_out_can_be_reported_sent(rig):
    """The gateway's word marks an event as sent only for an id the bridge
    gave it as a notice, once, and only while the event still waits."""
    _rooms, _daemon, door, home = rig
    _settings(home, messenger=True)
    given = attention.emit_attention("security_alert", title="one")
    (notice,) = door.ask({"cmd": "notices"})["notices"]
    assert notice["id"] == given
    # Emitted after the look: never handed out, so it cannot be marked.
    other = attention.emit_attention("security_alert", title="two")
    reply = door.ask({"cmd": "notices", "sent": f"{given},{other},att-0-000000"})
    assert reply["recorded"] == 1
    assert _stored(given)["delivered"] == ["messenger"]
    assert _stored(other)["delivered"] == []
    # ... and is still offered (that look handed it out).
    assert [n["id"] for n in reply["notices"]] == [other]
    # Handed out, then dismissed at the computer: no longer pending, not marked.
    assert attention.dismiss_item(other)["ok"]
    assert door.ask({"cmd": "notices", "sent": other})["recorded"] == 0
    assert "messenger" not in _stored(other)["delivered"]
    # An id is taken back once.
    assert door.ask({"cmd": "notices", "sent": given})["recorded"] == 0


def test_the_handed_out_set_is_bounded(rig, monkeypatch):
    _rooms, _daemon, door, home = rig
    _settings(home, messenger=True)
    monkeypatch.setattr(notices_cmd, "NOTICES_OUT_MAX", 3)
    for n in range(5):
        attention.emit_attention("security_alert", title=str(n))
    assert len(door.ask({"cmd": "notices"})["notices"]) == 5
    assert len(door.bridge._notices_out) == 3


def test_every_verified_phone_of_the_owner_gets_the_notice(rig):
    """Two phones of the owner: both get each notice, once. "12" sorts
    before "7" as a string; neither is "the" phone."""
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    store.save("12")
    assert [cid for cid, _ in store.phones("", verified_only=True)] == ["12", "7"]
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _look(rooms) == 1
    assert sorted(chat for chat, _ in daemon.sent) == ["@12", "@7"]
    assert len({text for _, text in daemon.sent}) == 1 and eid in daemon.sent[0][1]
    assert _stored(eid)["delivered"] == ["messenger"]
    assert _look(rooms) == 0 and len(daemon.sent) == 2
    # One phone cannot be reached: the other still gets it, and it is not
    # sent there again at the next look.
    daemon.dead = {"@12"}
    second = attention.emit_attention("run_failed", title="Job 12 failed")
    assert _look(rooms) == 1
    assert [chat for chat, text in daemon.sent if second in text] == ["@7"]
    assert _stored(second)["delivered"] == ["messenger"]
    assert _look(rooms) == 0
    # A phone that is no longer verified gets nothing.
    daemon.dead = set()
    store.revoke_contact("12", by="test")
    assert [cid for cid, _ in store.phones("", verified_only=True)] == ["7"]
    third = attention.emit_attention("run_failed", title="Job 13 failed")
    assert _look(rooms) == 1
    assert [chat for chat, text in daemon.sent if third in text] == ["@7"]


def _notices(daemon, first="DELFIN: a run failed"):
    return [text for _chat, text in daemon.sent if text.split("\n")[0] == first]


def _spend_the_shared_cap(rooms, daemon):
    for n in range(10):
        attention.emit_attention("run_failed", title=str(n))
    for _ in range(3):
        _look(rooms)
    assert len(_notices(daemon)) == 10


def test_a_security_alert_arrives_with_the_shared_cap_spent(rig, monkeypatch):
    """Ten failed runs used up the shared budget: the alert has its own."""
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    _spend_the_shared_cap(rooms, daemon)
    blocked = attention.emit_attention("run_failed", title="eleventh")
    alert = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _look(rooms) == 1
    assert [text for text in _notices(daemon, "DELFIN: security alert")] != []
    assert alert in daemon.sent[-2][1] or alert in daemon.sent[-1][1]
    assert _stored(alert)["delivered"] == ["messenger"]
    assert _stored(blocked)["delivered"] == []
    assert len(_notices(daemon)) == 10


def test_alerts_have_five_in_ten_minutes_and_spend_nothing_of_the_rest(rig, monkeypatch):
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    for n in range(7):
        attention.emit_attention("security_alert", title=str(n))
    for _ in range(4):
        _look(rooms)
    assert len(_notices(daemon, "DELFIN: security alert")) == 5
    assert [t for _c, t in daemon.sent if "more notices waiting" in t] == [
        "DELFIN: 2 more notices waiting\n" + attention.MESSENGER_FOOTER]
    # The shared budget is untouched: ten other notices still go out.
    _spend_the_shared_cap(rooms, daemon)
    # Twenty alerts a day.
    for _burst in range(5):
        clock[0] += 601
        for n in range(5):
            attention.emit_attention("security_alert", title=str(n))
        for _ in range(3):
            _look(rooms)
    assert len(_notices(daemon, "DELFIN: security alert")) == 20
    assert notices.ALERT_CAPS == ((5, 600.0), (20, 86400.0))
    assert notices.CAPS == ((10, 600.0), (30, 86400.0))


def test_alerts_go_first_and_otherwise_the_newest(rig):
    rooms, daemon, door, home = rig
    _settings(home, messenger=True)
    now = time.time()
    order = [("att-19b0c0ffee1-abc123", "run_failed", 50), ("att-19b0c0ffee2-abc123", "security_alert", 40),
             ("att-19b0c0ffee3-abc123", "run_failed", 30), ("att-19b0c0ffee4-abc123", "security_alert", 20),
             ("att-19b0c0ffee5-abc123", "question_pending", 10)]
    for ident, kind, age in order:
        _forge(id=ident, kind=kind, created_at=now - age)
    want = ["att-19b0c0ffee4-abc123", "att-19b0c0ffee2-abc123",           # alerts, newest first
            "att-19b0c0ffee5-abc123", "att-19b0c0ffee3-abc123", "att-19b0c0ffee1-abc123"]
    assert [n["id"] for n in attention.messenger_outbox(limit=None)] == want
    assert _look(rooms) == 5
    assert [text.split("\n")[1].split(" · ")[1] for _c, text in daemon.sent] == want
    # A look hands out alerts and others counted apart: six old failed runs
    # do not push an alert out of it, nor six alerts a question.
    for n in range(6):
        _forge(id=f"att-29b0c0ffee{n}-abc123", kind="run_failed", created_at=now - n)
        _forge(id=f"att-39b0c0ffee{n}-abc123", kind="security_alert", created_at=now - 100 - n)
    reply = door.ask({"cmd": "notices"})
    firsts = [n["text"].split("\n")[0] for n in reply["notices"]]
    assert firsts == ["DELFIN: security alert"] * 5 + ["DELFIN: a run failed"] * 5
    assert reply["waiting"] == 12


def test_a_restarted_gateway_keeps_the_count(rig, monkeypatch):
    """The send times are in the gateway's store: a new gateway does not
    get a fresh budget, and does not say "more waiting" again."""
    rooms, daemon, door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    for n in range(13):
        attention.emit_attention("run_failed", title=str(n))
    for _ in range(4):
        _look(rooms)
    assert len(_notices(daemon)) == 10 and len(daemon.sent) == 11
    restarted = Rooms(daemon, door)
    for _ in range(3):
        assert _look(restarted) == 0
    assert len(daemon.sent) == 11
    kept = store.notice_times()
    assert len(kept["other"]) == 10 and kept["alert"] == [] and kept["capped"] is True
    # Ten minutes on the three that waited go out, from the new gateway too.
    clock[0] += 601
    assert _look(Rooms(daemon, door)) == 3


def _poison(**fields):
    """What a written store could hold under notice_times."""
    with store._editing() as data:
        data["notice_times"] = fields


def test_times_ahead_of_the_clock_do_not_shut_a_budget(rig, monkeypatch):
    """Twenty send times dated ahead in the alert budget: dropped, not
    counted -- a real alert still goes out. Same for the shared budget."""
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    _poison(alert=[clock[0] + 3600 + n for n in range(20)],
            other=[clock[0] + 9e9] * 30, capped=False)
    alert = attention.emit_attention("security_alert", title="watchpost: new alert")
    other = attention.emit_attention("run_failed", title="Job 12 failed")
    assert _look(rooms) == 2
    assert _stored(alert)["delivered"] == ["messenger"]
    assert _stored(other)["delivered"] == ["messenger"]
    # What is written back holds no time ahead of the clock.
    kept = store.notice_times()
    assert kept["alert"] == [clock[0]] and kept["other"] == [clock[0]]


@pytest.mark.parametrize("junk", [10 ** 400, -(10 ** 400), "soon", None, True, [1], {"a": 1},
                                  float("inf"), float("nan")])
def test_one_entry_that_is_no_time_breaks_nothing(rig, monkeypatch, junk):
    """A single 10**400 (or anything else that is no time) among the kept
    send times: that entry is dropped and notices still go out."""
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    _poison(alert=[junk], other=[junk, clock[0] - 5], capped=False)
    alert = attention.emit_attention("security_alert", title="watchpost: new alert")
    other = attention.emit_attention("run_failed", title="Job 12 failed")
    assert _look(rooms) == 2
    assert len(daemon.sent) == 2
    assert _stored(alert)["delivered"] == ["messenger"] and _stored(other)["delivered"] == ["messenger"]
    # The one real time among them still counts.
    assert store.notice_times()["other"] == [clock[0] - 5, clock[0]]
    # No shape of the whole value breaks a look either.
    for whole in ("x", 5, [1, 2], None):
        with store._editing() as data:
            data["notice_times"] = whole
        attention.emit_attention("run_failed", title="again")
        assert _look(Rooms(daemon, _door)) == 1


def test_the_kept_times_are_bounded(rig, monkeypatch):
    from delfin.messenger import notices
    now = time.time()
    store.set_notice_times({"alert": [now - n for n in range(500)], "other": [10 ** 400, now],
                            "capped": False})
    kept = store.notice_times()
    assert len(kept["alert"]) == store.NOTICE_TIMES_KEPT == 64 and kept["other"] == [now]
    assert len(notices._clean([now - n for n in range(500)], now, 86400.0)) == 64


def test_a_store_that_cannot_be_written_does_not_open_the_cap(rig, monkeypatch, capsys):
    """set_notice_times fails at every write: sixty questions are still
    capped at ten, no look raises, and it is said in one line."""
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])

    def unwritable(_times):
        raise OSError("read-only file system")

    monkeypatch.setattr(store, "set_notice_times", unwritable)
    _settings(home, messenger=True)
    for n in range(60):
        attention.emit_attention("question_pending", title=f"Question waiting: {n}?")
    for _ in range(30):
        _look(rooms)
        clock[0] += 5
    assert len(_notices(daemon, "DELFIN: a question is waiting")) == 10
    assert [t for _c, t in daemon.sent if "more notices waiting" in t] == [
        "DELFIN: 50 more notices waiting\n" + attention.MESSENGER_FOOTER]
    assert capsys.readouterr().err.count("attention notice times not stored") == 1
    # The alert budget is counted in memory the same way.
    for n in range(8):
        attention.emit_attention("security_alert", title=str(n))
    for _ in range(5):
        _look(rooms)
    assert len(_notices(daemon, "DELFIN: security alert")) == 5


def test_a_line_with_the_alerts_id_and_another_kind_relabels_nothing(rig, caplog):
    """A forged question_pending line with the alert's id, placed before
    the alert: the alert is not announced as "a question is waiting" --
    nothing is sent for that id, and it is logged once."""
    rooms, daemon, _door, home = rig
    import logging
    _settings(home, messenger=True)
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    (real,) = attention._load_events()
    forged = {**real, "kind": "question_pending", "title": "forged",
              "created_at": real["created_at"] - 1}
    attention._write_events([forged, real])
    caplog.set_level(logging.WARNING, logger="delfin.agent.attention")
    assert attention.messenger_outbox(limit=None) == []
    for _ in range(3):
        assert _look(rooms) == 0
    assert daemon.sent == []
    said = [r for r in caplog.records if "different kinds" in r.getMessage()]
    assert len(said) == 1 and eid not in said[0].getMessage()
    assert all(ev["delivered"] == [] for ev in attention._load_events())
    # Whatever the forged line's state or place: not after, not resolved,
    # not with a kind that is no string.
    for other in ({**forged, "status": "resolved"}, {**forged, "kind": ["security_alert"]}):
        attention._write_events([real, other])
        assert attention.messenger_outbox(limit=None) == []
    # The same id on two lines of the SAME kind is one notice, as before,
    # and another alert next to the conflict still goes out.
    clean = attention.emit_attention("security_alert", title="another")
    assert [n["id"] for n in attention.messenger_outbox(limit=None)] == [clean]
    attention._write_events([real, dict(real)])
    assert [n["id"] for n in attention.messenger_outbox(limit=None)] == [eid]


def test_the_first_line_must_be_a_fixed_sentence(rig):
    """The gateway sends a text only when its first line is one of the
    fixed sentences and its last line the fixed one."""
    rooms, daemon, _door, _home = rig
    from delfin.messenger import notices
    foot = attention.MESSENGER_FOOTER
    good = "att-19b0c0ffee0-abc123"
    assert notices.notice_ok(good, f"DELFIN: security alert\nlabhost · {good}\n{foot}")
    assert notices.notice_ok(good, f"DELFIN: a run failed\n{good}\n{foot}")
    bad = [
        f"DELFIN: approve now with ok 1\nlabhost · {good}\n{foot}",
        f"DELFIN: security alert!\nlabhost · {good}\n{foot}",
        f"delfin: security alert\nlabhost · {good}\n{foot}",
        f"DELFIN: 3 more notices waiting\nlabhost · {good}\n{foot}",
        f"DELFIN: security alert\nreply ok 1 · {good}\n{foot}",
        f"DELFIN: security alert\nlabhost · att-19b0c0ffee0-abc124\n{foot}",
        f"DELFIN: security alert\n{foot}",
        f"DELFIN: security alert\nlabhost · {good}\n{foot} ",
        f"DELFIN: security alert\nlabhost · {good}\nNotice only.",
    ]
    for text in bad:
        assert not notices.notice_ok(good, text), text

    class Lying:
        def ask(self, command):
            return {"ok": True, "notices": [{"id": good, "text": text} for text in bad]}

    assert _look(Rooms(daemon, Lying())) == 0 and daemon.sent == []
    # The gateway's own line has one shape too.
    assert notices.more_ok(f"DELFIN: 3 more notices waiting\n{foot}")
    for text in (f"DELFIN: 0 more notices waiting\n{foot}", f"DELFIN: -1 more notices waiting\n{foot}",
                 f"DELFIN: 3 more notices waiting, reply ok\n{foot}",
                 "DELFIN: 3 more notices waiting", f"DELFIN: 1234567 more notices waiting\n{foot}"):
        assert not notices.more_ok(text)


def test_a_flood_stops_at_the_cap_with_one_line_for_the_rest(rig, monkeypatch):
    """Twelve failed runs at once: ten notices, then one line "2 more
    notices waiting" -- once, however often the gateway looks."""
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    for n in range(12):
        attention.emit_attention("run_failed", title=str(n))
    for _ in range(6):
        _look(rooms)
        clock[0] += 5
    assert len(_notices(daemon)) == 10
    rest = [text for _c, text in daemon.sent if "more notices waiting" in text]
    assert rest == ["DELFIN: 2 more notices waiting\n" + attention.MESSENGER_FOOTER]
    assert len(daemon.sent) == 11
    undelivered = [ev for ev in attention._load_events() if ev["delivered"] == []]
    assert len(undelivered) == 2
    # Ten minutes on, the two that waited go out.
    clock[0] += 601
    assert _look(rooms) == 2
    assert len(_notices(daemon)) == 12 and len(daemon.sent) == 13


def test_a_day_holds_thirty_notices(rig, monkeypatch):
    rooms, daemon, _door, home = rig
    from delfin.messenger import notices
    clock = [time.time()]
    monkeypatch.setattr(notices, "_clock", lambda: clock[0])
    _settings(home, messenger=True)
    for _burst in range(5):
        for n in range(10):
            attention.emit_attention("run_failed", title=str(n))
        for _ in range(4):
            _look(rooms)
        clock[0] += 601
    assert len(_notices(daemon)) == 30
    # A day after the first ones, there is room again.
    clock[0] += 86400
    assert _look(rooms) > 0


def test_the_sent_ids_are_recorded_in_one_write_of_the_inbox(rig, monkeypatch):
    _rooms, _daemon, _door, home = rig
    _settings(home, messenger=True)
    ids = [attention.emit_attention("security_alert", title=str(n)) for n in range(4)]
    writes, locks = [], []
    real_write, real_locked = attention._write_events, attention._inbox_locked
    monkeypatch.setattr(attention, "_write_events",
                        lambda events: (writes.append(1), real_write(events))[1])
    monkeypatch.setattr(attention, "_inbox_locked",
                        lambda: (locks.append(1), real_locked())[1])
    assert attention.messenger_delivered(ids) == 4
    assert len(writes) == 1 and len(locks) == 1
    assert all(ev["delivered"] == ["messenger"] for ev in attention._load_events())
    # Nothing to note: nothing written.
    assert attention.messenger_delivered(ids + ["att-0-000000"]) == 4 and len(writes) == 2
    assert attention.messenger_delivered(["att-0-000000"]) == 0 and len(writes) == 2


def test_the_bridge_reads_the_inbox_off_its_event_loop(rig, monkeypatch):
    _rooms, _daemon, door, home = rig
    import threading
    _settings(home, messenger=True)
    eid = attention.emit_attention("security_alert", title="x")
    door.ask({"cmd": "notices"})
    seen = {}
    real_out, real_done = attention.messenger_outbox, attention.messenger_delivered
    monkeypatch.setattr(attention, "messenger_outbox", lambda *a, **k: (
        seen.__setitem__("outbox", threading.get_ident()), real_out(*a, **k))[1])
    monkeypatch.setattr(attention, "messenger_delivered", lambda *a, **k: (
        seen.__setitem__("delivered", threading.get_ident()), real_done(*a, **k))[1])

    async def run():
        seen["loop"] = threading.get_ident()
        return await door.bridge._run_command({"cmd": "notices", "sent": eid})

    assert asyncio.run(run())["recorded"] == 1
    assert seen["outbox"] != seen["loop"] and seen["delivered"] != seen["loop"]


def test_an_inbox_above_the_size_bound_is_not_read(rig, monkeypatch):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    assert attention._MESSENGER_MAX_INBOX_BYTES == 8 * 1024 * 1024
    ids = [attention.emit_attention("security_alert", title="x" * 150) for _ in range(6)]
    monkeypatch.setattr(attention, "_MESSENGER_MAX_INBOX_BYTES", 1024)
    assert attention._inbox_path().stat().st_size > 1024

    def not_read():
        raise AssertionError("an inbox above the bound must not be read")

    monkeypatch.setattr(attention, "_load_events", not_read)
    assert attention.messenger_outbox() == []
    assert attention.messenger_delivered(ids) == 0
    assert _look(rooms) == 0 and daemon.sent == []
    status = attention.transport_status()
    assert "messenger" not in status["usable"]
    assert "larger than" in status["detail"]["messenger"]


def test_a_failed_redaction_is_said_once_and_shown_in_the_status(rig, monkeypatch, caplog):
    """The held credentials cannot be looked up: the redactor withholds
    every text. No notice is handed out, the bridge logs it once, and
    transport_status names it."""
    rooms, daemon, door, home = rig
    import logging
    from delfin.agent import web_tools
    _settings(home, messenger=True)
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert "messenger" in attention.transport_status()["usable"]

    def lookup_down():
        raise OSError("credential store unreadable")

    monkeypatch.setattr(web_tools, "_known_secret_values", lookup_down)
    door.bridge.redactor = None                       # a fresh redactor: no cached values
    caplog.set_level(logging.WARNING, logger="delfin.agent.service.notices_cmd")
    reply = door.ask({"cmd": "notices"})
    assert reply["notices"] == [] and reply["withheld"] == 1 and reply["waiting"] == 1
    assert _look(rooms) == 0 and _look(rooms) == 0 and daemon.sent == []
    said = [r for r in caplog.records if "attention notices withheld" in r.getMessage()]
    assert len(said) == 1
    status = attention.transport_status()
    assert "messenger" not in status["usable"]
    assert "redaction failed" in status["detail"]["messenger"]
    assert _stored(eid)["delivered"] == []
    # The lookup is back: the alert goes out, and a later failure is said again.
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: [SECRET])
    door.bridge.redactor = None
    assert _look(rooms) == 1
    assert "messenger" in attention.transport_status()["usable"]


def test_a_broken_messenger_never_reaches_emit(rig, monkeypatch):
    _rooms, _daemon, _door, home = rig
    _settings(home, messenger=True)

    def broken(*_a, **_k):
        raise RuntimeError("store unreadable")

    monkeypatch.setattr(store, "paired_contact", broken)
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _stored(eid)["delivered"] == []
    assert attention.messenger_outbox() == []
    assert "messenger" not in attention.transport_status()["usable"]


def test_a_kind_below_the_filter_is_not_sent(rig):
    rooms, daemon, _door, home = rig
    _settings(home, messenger=True)
    quiet = attention.emit_attention("run_finished", title="Scheduled run 3 finished")
    assert _look(rooms) == 0 and daemon.sent == []
    assert _stored(quiet)["delivered"] == []
    # Named kinds replace the severity floor.
    _settings(home, messenger=True, messenger_kinds=["run_failed"])
    attention.emit_attention("security_alert", title="watchpost: new alert")
    assert _look(rooms) == 0 and daemon.sent == []
    # "normal" lets every kind through.
    _settings(home, messenger=True, messenger_min_severity="normal")
    assert _look(rooms) == 2
    assert any(quiet in text for _, text in daemon.sent)


def test_an_old_event_is_not_replayed_when_the_transport_is_switched_on(rig):
    rooms, daemon, _door, home = rig
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")
    events = attention._load_events()
    events[0]["created_at"] -= attention._MESSENGER_MAX_AGE_S + 60
    attention._write_events(events)
    _settings(home, messenger=True)
    assert _look(rooms) == 0 and daemon.sent == []
    assert _stored(eid)["delivered"] == []


def test_on_but_not_paired_or_not_running_it_refuses_and_starts_nothing(rig, monkeypatch):
    rooms, daemon, door, home = rig
    _settings(home, messenger=True)
    eid = attention.emit_attention("security_alert", title="watchpost: new alert")

    # Paired, but no messenger runs: refused. The fixture's bridge raises if
    # the look reaches for the agent service, and no process may be started.
    import subprocess

    def no_start(*_a, **_k):
        raise AssertionError("nothing may be started for a notice")

    monkeypatch.setattr(subprocess, "Popen", no_start)
    monkeypatch.setattr(subprocess, "run", no_start)
    monkeypatch.setattr(bridge_mod.Bridge, "_kick_person_start", no_start)
    monkeypatch.setattr(activation, "messenger_running", lambda: False)
    assert attention.messenger_outbox() == []
    assert _look(rooms) == 0 and daemon.sent == []
    status = attention.transport_status()
    assert "messenger" not in status["usable"]
    assert "not running" in status["detail"]["messenger"]

    # Running, but no verified owner phone: refused on both sides.
    monkeypatch.setattr(activation, "messenger_running", lambda: True)
    store.pair_file().unlink()
    assert store.paired_contact() is None
    assert attention.messenger_outbox() == []
    calls = len(door.calls)
    assert _look(rooms) == 0 and daemon.sent == []
    assert len(door.calls) == calls          # the gateway did not even ask
    status = attention.transport_status()
    assert "messenger" not in status["usable"]
    assert "no verified owner phone" in status["detail"]["messenger"]
    assert _stored(eid)["delivered"] == []


def test_transport_status_reports_it_ready(rig):
    _rooms, _daemon, _door, home = rig
    _settings(home, messenger=True)
    status = attention.transport_status()
    assert status["usable"] == ["messenger"]
    assert "running" in status["detail"]["messenger"]


def test_the_bridge_hands_out_ids_and_texts_only(rig):
    _rooms, _daemon, door, home = rig
    _settings(home, messenger=True)
    eid = attention.emit_attention("run_failed", title="Job 12 failed (TIMEOUT)")
    reply = door.ask({"cmd": "notices"})
    assert reply["ok"] and reply["recorded"] == 0
    (notice,) = reply["notices"]
    assert set(notice) == {"id", "text"} and notice["id"] == eid
    # An id the inbox does not hold records nothing.
    assert door.ask({"cmd": "notices", "sent": "att-0-000000"})["recorded"] == 0
    assert door.ask({"cmd": "notices", "sent": eid})["notices"] == []
