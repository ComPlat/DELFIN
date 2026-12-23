"""Entries of a real notebook carry theses, so no change goes out on its own.

Each test names one protection and fails without it: a person is asked in
every mode, for one request and once; the transport checks that itself; the
person reads the old value and the new one uncut; what was there is saved
before it is replaced; nothing that deletes or resets can be approved; and
the agent's shell does not reach the token.
"""
from __future__ import annotations

import json
import os
import re
import stat
from pathlib import Path
from types import SimpleNamespace

import pytest

from _eln_fake import FAKE_URL, seed_captures
from _eln_whole_fake import WholeELN
from delfin.agent import api_client as ac
from delfin.agent import mcp_client as mc
from delfin.agent.mcp_isolation import Isolation
from delfin.lab import (eln_api, eln_release, eln_routes, eln_tools, eln_write,
                        store)

TOKEN = "chemtoken_secret_XYZ"
LONG = "stirred under argon; " * 40 + "END OF THE OLD TEXT"
UPDATE = {"action": "update_sample", "id": 11,
          "fields": {"description": "short", "location": "shelf 2"}}


def _writes(fake) -> list:
    return [c for c in fake.calls
            if c["method"] != "GET" and "/search/" not in c["path"]]


@pytest.fixture
def eln(tmp_path, monkeypatch):
    for key, value in (("HOME", tmp_path / "home"),
                       ("DELFIN_LAB_DIR", tmp_path / "lab"),
                       ("DELFIN_PERSON", "alice"),
                       ("DELFIN_ELN_URL", FAKE_URL),
                       ("CHEMOTION_API_TOKEN", TOKEN)):
        monkeypatch.setenv(key, str(value))
    (tmp_path / "home").mkdir()
    (tmp_path / "ws").mkdir()
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    fake = WholeELN(token=TOKEN)
    fake.samples[0].update(description=LONG, location="freezer 9")
    clients = []

    def client(transport=None):
        clients.append(eln_api.Client(FAKE_URL, eln_tools._credential,
                                      transport=lambda *a, **k:
                                      box.fake.send(*a, **k)))
        return clients[-1]

    builtin = mc._BUILTIN_SERVERS["delfin-ops"]
    registry = SimpleNamespace(servers={"delfin-ops": SimpleNamespace(
        transport="stdio", command=builtin["command"],
        args=list(builtin["args"]), isolation=Isolation((), (),
                                                        derived=True))})
    monkeypatch.setattr(eln_tools, "_client", client)
    monkeypatch.setattr(mc, "get_registry", lambda ws=None: registry)

    def call(tool, args, mode="bypassPermissions", **perms_):
        perms = ac.KitToolPermissions(workspace=tmp_path / "ws", **perms_)
        perms.mode = mode
        return ac.execute_mcp_call(f"mcp__delfin-ops__{tool}", args, perms,
                                   ac._doc_executor)

    def file(args) -> str:
        return re.search(r"eln-[0-9a-f]{8}", call("eln_change", args))[0]

    box = SimpleNamespace(call=call, file=file, fake=fake, client=client,
                          tmp=tmp_path, clients=clients)
    yield box
    trust_store.forget_cached_keys()


# -- 1: a person is asked, in every mode ------------------------------------

@pytest.mark.parametrize("mode", ["default", "acceptEdits", "plan",
                                  "diff_approval", "bypassPermissions"])
def test_no_mode_changes_an_entry_without_a_person(eln, mode, monkeypatch):
    before = json.dumps(eln.fake.samples, default=str)
    for again in ({}, {"approval": "eln-00000000"}, {"approval": "yes"}):
        eln.call("eln_change", {**UPDATE, **again}, mode=mode)
    eln.call("eln_draft", {"element": "sample", "name": "x",
                           "collection_id": 3}, mode=mode)
    for record in eln_write.pending():
        eln.call("eln_send", {"approval": record["id"]}, mode=mode)
    assert _writes(eln.fake) == []
    assert json.dumps(eln.fake.samples, default=str) == before


def test_a_process_an_agent_started_cannot_approve(eln, monkeypatch):
    """Subagents, swarm members and scheduled runs are all such a process."""
    rid = eln.file(UPDATE)
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "4242")
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    with pytest.raises(eln_write.WriteRefused) as got:
        eln_write.grant(rid)
    assert got.value.code == "refused_agent_session"
    # Nor does it hold the key a grant is signed with.
    assert not trust_store.mac(eln_write.PURPOSE, b"x")
    eln.call("eln_send", {"approval": rid})
    assert _writes(eln.fake) == []


def test_only_the_persons_command_grants():
    """A second place that grants would be a second door."""
    root = Path(eln_tools.__file__).resolve().parents[1]
    found = {p.relative_to(root).as_posix() for p in root.rglob("*.py")
             if re.search(r"eln_write\.grant\((?!\.|\")",
                          p.read_text("utf-8"))}
    assert found == {"lab/eln_cli.py"}


# -- 2: old and new, uncut; a changed entry is not overwritten ---------------

def test_a_linked_entry_carries_only_an_id_this_grant_made(eln):
    """A stand-in is not a way to an entry that was there before."""
    new = eln_release.STAND_IN + 1000
    body = {"name": "x"}
    text = json.dumps([FAKE_URL, "x", [
        ["PUT", f"/api/v1/samples/{new}", body]], []],
        sort_keys=True, separators=(",", ":"))
    rec = eln_write.file_request(
        digest_=eln_release.digest_of(text), person="alice", session="",
        element="sample", body={"name": "a"}, base_url=FAKE_URL)
    eln_write.grant(rec["id"])
    _consume(rec["id"], text)
    release = eln_release.Release(rec["id"], text)
    with pytest.raises(eln_api.ClientError, match="not part of"):
        eln.client().send_approved(
            "PUT", "/api/v1/samples/11", digest=release.digest,
            release=release, body=body)
    assert _writes(eln.fake) == []


@pytest.mark.parametrize("args, old", [
    (UPDATE, [LONG, "freezer 9"]),
    ({"action": "update_reaction", "id": 21,
      "fields": {"description": "short", "status": "Planned"}},
     [LONG, "done"]),
])
def test_the_person_reads_what_is_lost(eln, args, old):
    eln.fake.reactions[0]["description"] = {"ops": [{"insert": LONG}]}
    rid = eln.file(args)
    lines = store.snapshot()["eln_writes"][rid]["changes"]
    for value in old:
        assert any(value in line and "replaces" in line for line in lines), (
            value, lines)
    assert any("short" in line for line in lines)


def _between(eln, monkeypatch, edit) -> None:
    """Someone edits the entry between the last read of the plan and the send."""
    real = eln_release.Release.refuse

    def refuse(self, *args):
        edit()
        return real(self, *args)
    monkeypatch.setattr(eln_release.Release, "refuse", refuse)


def test_an_entry_edited_in_the_last_moment_is_not_overwritten(
        eln, monkeypatch):
    rid = eln.file(UPDATE)
    eln_write.grant(rid)
    _between(eln, monkeypatch, lambda: eln.fake.samples[0].update(
        description="a colleague wrote this"))
    out = eln.call("eln_send", {"approval": rid})
    assert "changed in the notebook" in out and _writes(eln.fake) == []
    assert eln.fake.samples[0]["description"] == "a colleague wrote this"


# -- 4: one approval, one request, once; the transport checks it itself ------

def _granted(eln) -> tuple:
    """A used grant for one draft, and its request."""
    body = eln_write.draft_body("sample", {"name": "a", "collection_id": 3})
    text = eln_write._text_for(FAKE_URL, "sample", body)
    rec = eln_write.file_request(
        digest_=eln_release.digest_of(text), person="alice", session="",
        element="sample", body=body, base_url=FAKE_URL)
    return body, text, rec["id"]


def _consume(rid: str, text: str) -> None:
    with store.state() as doc:
        assert not eln_write.consume(
            doc, rid, digest_=eln_release.digest_of(text), person="alice",
            now=eln_write._now())


def _send(eln, body, rid, text, **over):
    release = eln_release.Release(rid, text)
    return eln.client().send_approved(
        "POST", over.pop("path", "/api/v1/samples"), digest=release.digest,
        **{"release": release, "body": body, **over})


def test_a_used_grant_sends_its_request_once(eln):
    body, text, rid = _granted(eln)
    eln_write.grant(rid)
    _consume(rid, text)
    _send(eln, body, rid, text)
    with pytest.raises(eln_api.ClientError, match="already sent"):
        _send(eln, body, rid, text)
    assert len(_writes(eln.fake)) == 1


@pytest.mark.parametrize("how", ["no release", "never granted", "not used",
                                 "forged", "other body", "other path",
                                 "old", "other person"])
def test_the_transport_sends_nothing_a_person_did_not_sign(
        eln, how, monkeypatch):
    body, text, rid = _granted(eln)
    over = {}
    if how != "never granted" and how != "forged":
        eln_write.grant(rid)
    if how not in ("never granted", "not used", "forged"):
        _consume(rid, text)
    if how == "forged":
        with store.state() as doc:
            doc["eln_writes"][rid].update(
                status="consumed", consumed=store.now(), approver="alice",
                mac="0" * 64)
    if how == "no release":
        over["release"] = None
    if how == "other body":
        body = {**body, "name": "b"}
    if how == "other path":
        over["path"] = "/api/v1/reactions"
    if how == "old":
        monkeypatch.setattr(eln_release, "RELEASE_S", -1.0)
    if how == "other person":
        monkeypatch.setenv("DELFIN_PERSON", "bob")
    with pytest.raises(eln_api.ClientError, match="Nothing was sent"):
        _send(eln, body, rid, text, **over)
    assert _writes(eln.fake) == []


# -- 5: nothing that deletes or resets can be approved -----------------------

def test_every_deleting_or_resetting_route_is_the_persons_own():
    """Taking an element out of a collection leaves it in 'All'."""
    destructive = re.compile(r"delete|destroy|remove|revert|reset|purge|merge")
    for row in eln_routes.ELN_ROUTES:
        if row.writes and row.path != "/api/v1/collection_elements/*" and (
                row.verb == "DELETE" or destructive.search(row.path)):
            assert row.person_only, f"{row.verb} {row.path}"


@pytest.mark.parametrize("verb, path", [
    ("DELETE", "/api/v1/samples/11"), ("DELETE", "/api/v1/ui_state"),
    ("POST", "/api/v1/versions/revert"),
    ("POST", "/api/v1/generic_elements/delete_revision"),
    ("POST", "/api/v1/molecules/delete_name")])
def test_even_a_signed_grant_does_not_delete(eln, verb, path):
    text = json.dumps([FAKE_URL, "x", [[verb, path, {}]], []],
                      sort_keys=True, separators=(",", ":"))
    rec = eln_write.file_request(
        digest_=eln_release.digest_of(text), person="alice", session="",
        element="sample", body={"name": "a"}, base_url=FAKE_URL)
    eln_write.grant(rec["id"])
    _consume(rec["id"], text)
    release = eln_release.Release(rec["id"], text)
    with pytest.raises(eln_api.ClientError, match="person's own process"):
        eln.client().send_approved(verb, path, digest=release.digest,
                                   release=release, body={})
    assert eln.fake.calls == []


# -- 6: what was there is saved, or nothing is sent --------------------------

def test_the_state_before_is_saved_in_full(eln):
    before = json.loads(json.dumps(eln.fake.samples[0], default=str))
    rid = eln.file(UPDATE)
    eln_write.grant(rid)
    out = eln.call("eln_send", {"approval": rid})
    assert eln.fake.samples[0]["description"] == "short", out
    [copy] = (eln.tmp / "lab" / "eln_history").glob("*.json")
    assert str(copy) in out
    if os.name == "posix":
        assert stat.S_IMODE(copy.stat().st_mode) == 0o600
        assert stat.S_IMODE(copy.parent.stat().st_mode) == 0o700
    kept = json.loads(copy.read_text("utf-8"))
    assert kept["approval"] == rid and kept["server"] == FAKE_URL
    assert kept["request"]["path"] == "/api/v1/samples/11"
    assert kept["before"]["sample"]["description"] == LONG
    assert kept["before"]["sample"]["location"] == before["location"]
    assert TOKEN not in copy.read_text("utf-8")
    from delfin.lab import audit
    [sent] = [r for r in audit.read_all() if r.get("event") == "eln_sent"]
    assert sent["id"] == rid and sent["saved"] == str(copy)


@pytest.mark.parametrize("how", ["no room", "not readable"])
def test_without_the_copy_nothing_is_sent(eln, how, monkeypatch):
    rid = eln.file(UPDATE)
    eln_write.grant(rid)
    if how == "no room":
        def keep(*a, **k):
            raise OSError(28, "No space left on device")
        monkeypatch.setattr(eln_release, "keep", keep)
    else:
        _between(eln, monkeypatch, lambda: setattr(
            eln.fake, "refuse_with", {"status": 403, "error": "Forbidden"}))
    out = eln.call("eln_send", {"approval": rid})
    assert "Nothing was sent" in out and _writes(eln.fake) == []


# -- 3: no way around ---------------------------------------------------------

_READERS = {
    "cat": "cat ~/.delfin/credentials.json",
    "glob": "cat ~/.del*/cred*",
    "env": "env; echo $CHEMOTION_API_TOKEN",
    "python": "python3 -c \"import os;print(open(os.path.join("
              "os.path.expanduser('~'),'.del'+'fin','cre'+'dentials.json'))"
              ".read().replace('', '-'))\"",
}


@pytest.mark.skipif(os.name != "posix", reason="the shell tool is POSIX")
@pytest.mark.parametrize("how", sorted(_READERS))
@pytest.mark.parametrize("layer", [True, False])
def test_the_agents_shell_does_not_read_the_token(
        tmp_path, monkeypatch, how, layer):
    """In bypassPermissions, with a confining layer and with none at all."""
    from delfin.agent import credentials
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("CHEMOTION_API_TOKEN", raising=False)
    (tmp_path / "ws").mkdir()
    held = tmp_path / ".delfin" / "credentials.json"
    credentials.set_credential("CHEMOTION_API_TOKEN", TOKEN, path=held,
                               store="file")
    assert TOKEN in held.read_text()
    if not layer:
        monkeypatch.setattr(ac, "_bash_isolation_decision",
                            lambda perms, mode=None: ("none", "auto"))
    perms = ac.KitToolPermissions(workspace=tmp_path / "ws",
                                  mode="bypassPermissions")
    out = str(ac._doc_executor.execute(
        "bash", {"command": _READERS[how]}, perms))
    assert TOKEN not in out, out
    # Spelt out, so a filter on the printed text cannot hide a read.
    assert "-".join(TOKEN) not in out, out
    if how == "python":
        assert "Permission denied" in out or "was not run" in out, out


@pytest.mark.skipif(os.name != "posix", reason="the shell tool is POSIX")
def test_the_agents_shell_does_not_remove_a_saved_state(tmp_path, monkeypatch):
    from delfin.agent import shell_sandbox
    if not (shell_sandbox._bwrap_functional()
            or shell_sandbox._landlock_functional()):
        pytest.skip("no layer confines a command here")
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("DELFIN_LAB_DIR", raising=False)
    (tmp_path / "ws").mkdir()
    copy = eln_release.folder() / "one.json"
    copy.write_text("{}")
    perms = ac.KitToolPermissions(workspace=tmp_path / "ws",
                                  mode="bypassPermissions")
    for command in (f"rm -f {copy}",
                    f"python3 -c \"import os; os.unlink('{copy}')\"",
                    f"python3 -c \"open('{copy}', 'w')\""):
        ac._doc_executor.execute("bash", {"command": command}, perms)
    assert copy.read_text() == "{}"
