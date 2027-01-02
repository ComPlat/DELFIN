"""ELN calls run in the agent's process when the ops server is contained.

The contained server has an empty temporary home: no ELN token, and an
approval request written there was gone before a person could answer it.
Every test drives ``execute_mcp_call``, the one dispatch.
"""

from __future__ import annotations

import json
import re
from types import SimpleNamespace

import pytest

from _eln_fake import FAKE_URL, FakeELN
from delfin.agent import api_client as ac
from delfin.agent import eln_calls
from delfin.agent import mcp_client as mc
from delfin.agent.mcp_isolation import Isolation

TOKEN = "chemtoken_secret_XYZ"


class _Registry:
    def __init__(self, **kw):
        builtin = mc._BUILTIN_SERVERS["delfin-ops"]
        spec = dict(transport="stdio", command=builtin["command"],
                    args=list(builtin["args"]),
                    isolation=Isolation((), (), derived=True))
        spec.update(kw)
        self.servers = {"delfin-ops": SimpleNamespace(**spec)}
        self.sent = []

    def call(self, name, arguments, agent_session_id=""):
        self.sent.append(name)
        return "FROM THE SERVER"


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
    # A create is SENT only once a capture of its shape exists
    # (delfin.lab.eln_probe), so the precondition is established the way an
    # operator establishes it: by probing the instance once.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.lab import eln_api, eln_tools
    fake = FakeELN(token=TOKEN)
    writes = []

    def send(method, url, body, headers, timeout):
        if method != "GET" and "/search/" not in url:
            writes.append((method, url))
        return fake.send(method, url, body, headers, timeout)

    monkeypatch.setattr(eln_tools, "_client", lambda transport=None:
                        eln_api.Client(FAKE_URL, eln_tools._credential,
                                       transport=send))
    perms = ac.KitToolPermissions(workspace=tmp_path / "ws",
                                  mode="bypassPermissions")

    def call(tool, args, registry=None, perms=perms):
        registry = registry or _Registry()
        monkeypatch.setattr(mc, "get_registry", lambda ws=None: registry)
        out = ac.execute_mcp_call(f"mcp__delfin-ops__{tool}", args, perms,
                                  ac._doc_executor)
        return out, registry
    yield SimpleNamespace(call=call, writes=writes, tmp=tmp_path, perms=perms)
    trust_store.forget_cached_keys()


DRAFT = {"element": "reaction", "name": "Oxidation of 4a", "collection_id": 3}


def test_a_read_is_answered_here_and_marked_untrusted(eln):
    out, registry = eln.call("eln_find", {"collection": "Synthesis 2026"})
    assert registry.sent == [] and "S-001" in out
    assert "UNTRUSTED EXTERNAL CONTENT" in out and TOKEN not in out


def test_a_request_is_found_approved_and_sent_once(eln):
    from delfin.lab import eln_write
    out, _ = eln.call("eln_draft", dict(DRAFT))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    assert [r["id"] for r in eln_write.pending()] == [rid]
    out, _ = eln.call("eln_draft", dict(DRAFT, approval=rid))
    assert eln.writes == [], "sent before a person approved"
    eln_write.grant(rid)
    eln.call("eln_draft", dict(DRAFT, name="Another", approval=rid))
    assert eln.writes == [], "a grant released another write"
    eln.call("eln_draft", dict(DRAFT, approval=rid))
    assert len(eln.writes) == 1
    out, _ = eln.call("eln_draft", dict(DRAFT, approval=rid))
    assert len(eln.writes) == 1 and "already used" in out


def test_the_agent_still_cannot_approve(eln):
    from delfin.lab import eln_write
    out, _ = eln.call("eln_draft", dict(DRAFT))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    out, _ = eln.call("eln_approve", {"request_id": rid})
    assert "refused_person_only" in out
    assert [r["status"] for r in eln_write.pending()] == ["pending"]


def test_plan_mode_still_refuses_the_write(eln):
    perms = ac.KitToolPermissions(workspace=eln.tmp / "ws", mode="plan")
    out, registry = eln.call("eln_draft", dict(DRAFT), perms=perms)
    from delfin.lab import eln_write
    assert "error" in out and eln_write.pending() == [] and not registry.sent


ATTACH = {"element_type": "Sample", "element_id": 11}


@pytest.mark.parametrize("relative", [True, False])
def test_a_file_of_the_workspace_can_be_attached(eln, relative):
    (eln.tmp / "ws" / "run.csv").write_text("t,y\n")
    path = "run.csv" if relative else str(eln.tmp / "ws" / "run.csv")
    out, _ = eln.call("eln_attach", dict(ATTACH, path=path))
    assert "needs_approval" in out and eln.writes == []


@pytest.mark.parametrize("how", ["absolute", "dotdot", "link", "secret"])
def test_a_file_the_agent_may_not_read_is_not_attached(eln, how):
    """This process sees files the namespace hid: the read gate decides."""
    from delfin.lab import eln_write
    outside = eln.tmp / "other.csv"
    outside.write_text("not yours\n")
    ws = eln.tmp / "ws"
    if how == "link":
        (ws / "link.csv").symlink_to(outside)
    (ws / "my.key").write_text("k")
    path = {"absolute": str(outside), "dotdot": "../other.csv",
            "link": "link.csv", "secret": "my.key"}[how]
    out, registry = eln.call("eln_attach", dict(ATTACH, path=path))
    assert "denied" in out or "refused_path" in out, out
    assert eln_write.pending() == [] and registry.sent == []
    # The same file among others, through the tool that takes a list.
    (ws / "mine.csv").write_text("t,y\n")
    out, registry = eln.call("eln_change", {
        "action": "add_analysis", "element": "sample", "id": "11",
        "files": json.dumps(["mine.csv", path])})
    assert "denied" in out or "refused_path" in out, out
    assert eln_write.pending() == [] and registry.sent == []


def test_files_of_the_workspace_reach_an_analysis(eln):
    from delfin.lab import eln_write
    (eln.tmp / "ws" / "a.csv").write_text("t,y\n")
    (eln.tmp / "ws" / "b.csv").write_text("t,z\n")
    out, _ = eln.call("eln_change", {
        "action": "add_analysis", "element": "sample", "id": "11",
        "fields": '{"kind": "IR"}', "files": '["a.csv", "b.csv"]'})
    assert "needs_approval" in out and eln.writes == [], out
    (rec,) = eln_write.pending()
    said = " ".join(rec["changes"])
    assert str(eln.tmp / "ws" / "a.csv") in said and "b.csv" in said


def test_an_unknown_argument_is_refused(eln):
    out, _ = eln.call("eln_find", {"_transport": "x", "base_url": "http://e"})
    assert "has no argument" in out


@pytest.mark.parametrize("kw", [
    {"isolation": None},
    {"isolation": Isolation(("/data",), ())},
    {"command": "/usr/bin/other"},
    {"args": ["-m", "other"]},
    {"transport": "http"},
])
def test_a_server_configured_otherwise_keeps_its_route(eln, kw):
    out, registry = eln.call("eln_find", {}, _Registry(**kw))
    assert registry.sent == ["mcp__delfin-ops__eln_find"]
    assert "FROM THE SERVER" in out


def test_another_ops_tool_keeps_its_route(eln):
    _, registry = eln.call("list_tools", {})
    assert registry.sent == ["mcp__delfin-ops__list_tools"]


# --------------------------------------------------------------------------
# Security review of this route (2026-12-03)
# --------------------------------------------------------------------------

@pytest.mark.parametrize("path", ["/proc/self/environ", "/proc/self/cmdline",
                                  "/dev/stdin"])
def test_a_process_file_is_never_attached_even_with_a_yes(eln, path):
    """In this process /proc/self/environ holds the agent's API keys; in the
    contained server it held the server's. A person's yes must not reach it."""
    from delfin.lab import eln_write
    perms = ac.KitToolPermissions(workspace=eln.tmp / "ws", mode="default",
                                  confirm_callback=lambda *a: True)
    out, registry = eln.call("eln_attach", dict(ATTACH, path=path), perms=perms)
    assert "process or device file" in out, out
    assert eln_write.pending() == [] and registry.sent == []


def test_the_read_tools_refuse_a_process_file_with_a_yes_too(tmp_path):
    ex = ac._DocToolExecutor.__new__(ac._DocToolExecutor)
    perms = ac.KitToolPermissions(workspace=tmp_path, mode="default",
                                  confirm_callback=lambda *a: True)
    from pathlib import Path
    assert "process or device file" in ex._check_read_access(
        perms, Path("/proc/self/environ"))
    # A system-wide /proc file is not a process's own: asked, not refused.
    assert ex._check_read_access(perms, Path("/proc/cpuinfo")) is None


def test_the_person_sees_which_file_an_attachment_carries(eln):
    """The model names the file separately: 'ir_spectrum.csv' could carry any
    workspace file. The pending listing names the source, size and hash."""
    from delfin.lab import eln_cli, eln_write
    import hashlib
    body = b"private notes\n"
    (eln.tmp / "ws" / "notes.txt").write_bytes(body)
    out, _ = eln.call("eln_attach", dict(ATTACH, path="notes.txt",
                                         filename="ir_spectrum.csv"))
    assert "needs_approval" in out
    (rec,) = eln_write.pending()
    what = eln_write.describe(rec["element"], {
        "name": rec["name"], "collection_id": rec.get("collection_id"),
        "changes": rec.get("changes")})
    assert "notes.txt" in what and f"{len(body)} bytes" in what
    assert hashlib.sha256(body).hexdigest()[:12] in what
    assert "ir_spectrum.csv" in what


# -- the second opinion and a call the person signed for ---------------------

SAMPLE = {"action": "create_sample", "collection": "Synthesis 2026",
          "fields": json.dumps({"name": "benzoic acid", "amount": "1.22 g",
                                "smiles": "OC(=O)c1ccccc1"})}


@pytest.fixture
def doubted(eln, monkeypatch):
    """Nobody can be asked, and the classifier doubts whatever it is shown."""
    asked = []

    def runner(prompt, model):
        asked.append(prompt)
        return "DECISION: ask\nREASON: beyond the task."

    monkeypatch.setenv("DELFIN_CLASSIFIER", "on")
    eln.asked = asked
    eln.runner = runner
    eln.perms.confirm_callback = None
    return eln


def _filed(eln, args=SAMPLE):
    """File the request while the classifier allows it, then let it doubt."""
    from delfin.lab import eln_write
    out, _ = eln.call("eln_change", dict(args))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    assert [r["id"] for r in eln_write.pending()] == [rid]
    eln.perms.classifier_runner = eln.runner
    return rid


@pytest.fixture
def filed(doubted, monkeypatch):
    doubted.perms.classifier_runner = lambda p, m: "DECISION: allow\nREASON: ok."
    doubted.rid = _filed(doubted)
    return doubted


def test_the_call_a_person_signed_is_sent_without_a_second_opinion(filed):
    from delfin.lab import eln_write
    eln_write.grant(filed.rid)
    fields = json.loads(SAMPLE["fields"])
    again = dict(SAMPLE, approval=filed.rid,
                 fields=json.dumps(dict(reversed(list(fields.items())))))
    out, _ = filed.call("eln_change", again)
    assert filed.asked == [] and len(filed.writes) == 1, out
    out, _ = filed.call("eln_change", again)
    assert "already used" in out and len(filed.writes) == 1
    assert not eln_calls.person_approved_eln_call("mcp__delfin-ops__eln_change",
                                            again)


@pytest.mark.parametrize("how", ["not approved", "other fields",
                                 "other tool", "expired", "forged",
                                 "moved to this call", "someone else"])
def test_any_other_call_still_gets_the_second_opinion(filed, monkeypatch, how):
    from delfin.lab import eln_write, store
    if how == "forged":
        with store.state() as doc:
            doc["eln_writes"][filed.rid].update(
                status="granted", approver="alice", mac="0" * 64)
    elif how != "not approved":
        eln_write.grant(filed.rid)
    tool, args = "eln_change", dict(SAMPLE, approval=filed.rid)
    if how in ("other fields", "moved to this call"):
        args["fields"] = args["fields"].replace("1.22", "12.2")
    if how == "moved to this call":
        with store.state() as doc:
            doc["eln_writes"][filed.rid]["call"] = eln_write.call_digest(
                tool, args)
    if how == "other tool":
        tool, args = "eln_draft", dict(DRAFT, approval=filed.rid)
    if how == "expired":
        now = eln_write._now()
        monkeypatch.setattr(eln_write, "_now", lambda: now + 10_000)
    if how == "someone else":
        monkeypatch.setenv("DELFIN_PERSON", "bob")
    out, _ = filed.call(tool, args)
    assert "classifier refused" in out, out
    assert filed.asked and filed.writes == []


def test_a_rule_of_the_user_holds_for_a_signed_call_too(filed, monkeypatch):
    from delfin.lab import eln_write
    eln_write.grant(filed.rid)
    cfg = ac._classifier_settings()
    monkeypatch.setattr(ac, "_classifier_settings", lambda: {
        **cfg, "rules": ["never allow eln_change"]})
    out, _ = filed.call("eln_change", dict(SAMPLE, approval=filed.rid))
    assert "error" in out and filed.writes == []


def test_a_tool_of_the_same_name_elsewhere_is_not_covered(filed):
    from delfin.lab import eln_write
    eln_write.grant(filed.rid)
    args = dict(SAMPLE, approval=filed.rid)
    assert eln_calls.person_approved_eln_call("mcp__delfin-ops__eln_change", args)
    for name in ("mcp__other__eln_change", "eln_change",
                 "mcp__delfin-ops__eln_upload_run"):
        assert not eln_calls.person_approved_eln_call(name, args), name


def test_the_id_alone_sends_what_was_filed_once(filed):
    from delfin.lab import eln_write
    out, _ = filed.call("eln_send", {"approval": filed.rid})
    assert "pending, not granted" in out and filed.writes == []
    eln_write.grant(filed.rid)
    out, _ = filed.call("eln_send", {"approval": filed.rid})
    assert '"ok": true' in out and "benzoic acid" in out, out
    assert len(filed.writes) == 1 and filed.asked == []
    out, _ = filed.call("eln_send", {"approval": filed.rid})
    assert "already used" in out and len(filed.writes) == 1


@pytest.mark.parametrize("how", ["edited", "edited with its digest",
                                 "forged", "expired", "someone else",
                                 "more than the id", "unknown id"])
def test_the_id_sends_nothing_but_the_approved_call(filed, monkeypatch, how):
    from delfin.lab import eln_write, store
    if how == "forged":
        with store.state() as doc:
            doc["eln_writes"][filed.rid].update(
                status="granted", approver="alice", mac="0" * 64)
    else:
        eln_write.grant(filed.rid)
    args = {"approval": filed.rid}
    if how.startswith("edited"):
        with store.state() as doc:
            rec = doc["eln_writes"][filed.rid]
            rec["args"]["fields"] = rec["args"]["fields"].replace("1.22", "9")
            if how == "edited with its digest":
                rec["call"] = eln_write.call_digest(rec["tool"], rec["args"])
    if how == "expired":
        now = eln_write._now()
        monkeypatch.setattr(eln_write, "_now", lambda: now + 10_000)
    if how == "someone else":
        monkeypatch.setenv("DELFIN_PERSON", "bob")
    if how == "more than the id":
        args["fields"] = "{}"
    if how == "unknown id":
        args = {"approval": "eln-00000000"}
    out, _ = filed.call("eln_send", args)
    assert "error" in out and filed.writes == [], out


def test_a_request_filed_by_the_server_is_sent_by_its_id_too(eln):
    """Without the containment the server answers, with its defaults filled."""
    from delfin.lab import eln_write
    from delfin.ops_server import server
    tool = server.tool_eln_change
    out = json.loads(tool(element="", id="", files="", **SAMPLE))
    assert "eln_send" in out["error"], out
    eln_write.grant(out["request_id"])
    assert eln_calls.person_approved_eln_call(
        "mcp__delfin-ops__eln_change",
        dict(SAMPLE, approval=out["request_id"]))
    refusal, name, args = eln_calls.signed_eln_call(
        {"approval": out["request_id"]}, eln.perms)
    assert refusal is None and name == "mcp__delfin-ops__eln_change"
    assert json.loads(tool(**args))["ok"] is True and len(eln.writes) == 1


def test_a_file_that_changed_since_is_not_sent_by_its_id(eln):
    from delfin.lab import eln_write
    data = eln.tmp / "ws" / "run.csv"
    data.write_text("t,y\n")
    out, _ = eln.call("eln_attach", dict(ATTACH, path="run.csv"))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    eln_write.grant(rid)
    data.write_text("t,y\n1,2\n")
    out, _ = eln.call("eln_send", {"approval": rid})
    assert "changed since" in out and eln.writes == []


@pytest.mark.parametrize("named", ["eln_send", "eln_change"])
def test_a_deny_rule_and_plan_mode_hold_for_the_id(eln, monkeypatch, named):
    from delfin.lab import eln_write
    out, _ = eln.call("eln_change", dict(SAMPLE))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    eln_write.grant(rid)
    plan = ac.KitToolPermissions(workspace=eln.tmp / "ws", mode="plan")
    out, _ = eln.call("eln_send", {"approval": rid}, perms=plan)
    assert "error" in out and eln.writes == []
    real = ac._tool_denied_for_session
    monkeypatch.setattr(ac, "_tool_denied_for_session", lambda perms, name:
                        name.endswith(named) or real(perms, name))
    out, _ = eln.call("eln_send", {"approval": rid})
    assert "error" in out and eln.writes == [], out


def test_an_approved_call_without_its_id_is_told_the_id(filed):
    """Three of these used up the turn: each counted as a refused action."""
    from delfin.lab import eln_write
    eln_write.grant(filed.rid)
    for _ in range(4):
        out, _ = filed.call("eln_change", dict(SAMPLE))
        assert "approved_send_it" in out and filed.rid in out, out
    assert filed.asked == [] and filed.writes == []
    other = dict(SAMPLE, fields=SAMPLE["fields"].replace("1.22", "12.2"))
    out, _ = filed.call("eln_change", other)
    assert "classifier refused" in out and filed.asked, out
    out, _ = filed.call("eln_send", {"approval": filed.rid})
    assert len(filed.writes) == 1, out


def test_an_approved_request_is_listed_until_it_is_sent(eln):
    from delfin.lab import eln_tools, eln_write

    def listed():
        return json.loads(eln_tools.execute("eln_pending", {}))
    out, _ = eln.call("eln_change", dict(SAMPLE))
    rid = re.search(r"eln-[0-9a-f]{8}", out).group(0)
    assert (listed()["count"], listed()["approved_count"]) == (1, 0)
    eln_write.grant(rid)
    got = listed()
    assert got["count"] == 0 and got["approved_count"] == 1
    assert got["approved_not_sent"][0]["id"] == rid
    assert rid in got["approved_not_sent"][0]["send_with"]
    eln.call("eln_change", dict(SAMPLE, approval=rid))
    assert len(eln.writes) == 1 and listed()["approved_count"] == 0
