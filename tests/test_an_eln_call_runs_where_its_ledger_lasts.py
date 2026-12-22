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
