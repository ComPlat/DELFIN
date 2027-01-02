"""Files of the notebook: read, copied into the workspace, exported.

A file name and a file's size are what somebody else wrote. So these tests
drive hostile names, links, oversized and broken answers, and check what is on
disk afterwards.
"""
import hashlib
import os
import stat
import sys

import pytest

from _eln_read_fake import eln_fixture  # noqa: F401  (the fixture "eln")

from delfin.lab import eln_api, eln_files, eln_routes  # noqa: E402

posix = pytest.mark.skipif(sys.platform == "win32", reason="POSIX rights")


@pytest.fixture
def desk(eln, tmp_path):
    work = tmp_path / "work"
    work.mkdir()

    class Desk:
        client, fake = eln
        workspace = work
        asked = []

        def gate(self, path):
            self.asked.append(path)

        def ask(self, **args):
            return eln_files.run(self.client, args, workspace=work,
                                 gate=self.gate)

        def on_disk(self):
            return sorted(p.relative_to(tmp_path).as_posix()
                          for p in tmp_path.rglob("*") if p.is_file())

        def fetched(self):
            return [c["path"] for c in self.fake.calls
                    if "/attachments/" in c["path"]
                    and c["path"][-1].isdigit()]

    return Desk()


def test_analyses_are_read_with_datasets_and_files(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "fid.zip", b"abc")],
                       text="word " * 1000)
    out = desk.ask(action="files", element="samples", id=11)
    one = out["analyses"][0]
    assert one["kind"] == "1H NMR" and "[cut, " in one["text"]
    data = one["datasets"][0]
    assert data["instrument"] == "AV 400"
    assert data["files"] == [{"id": 1, "name": "fid.zip", "bytes": 3,
                              "type": "application/octet-stream",
                              "created_at": "20.12.2026, 10:00:00 +0000"}]
    assert out["file_count"] == 1


def test_a_long_file_list_is_cut_and_says_so(desk):
    files = [desk.fake.store(i, f"{i}.txt", b"x") for i in range(1, 81)]
    desk.fake.analysis(11, files, dataset=77)
    out = desk.ask(action="files", id=11)
    data = out["analyses"][0]["datasets"][0]
    assert len(data["files"]) == 30 and "50 more" in data["more_files"]
    assert out["file_count"] == 80
    out = desk.ask(action="files", id=11, dataset=77, per_page=50)
    assert out["count"] == 50 and out["total"] == 80 and "page=2" in out["more"]
    assert desk.ask(action="files", id=11, dataset=1)["code"] \
        == "refused_input"


def test_files_beside_a_research_plan_are_found(desk):
    desk.fake.direct["research_plans", 5] = [
        desk.fake.store(9, "scheme.png", b"img")]
    out = desk.ask(action="files", element="research_plans", id=5)
    assert out["files"][0]["id"] == 9
    out = desk.ask(action="download", element="research_plans", id=5,
                   files=[9])
    assert out["count"] == 1


def test_a_copy_arrives_whole_and_is_named_by_its_hash(desk):
    data = bytes(range(256)) * 50          # no text: must not be re-encoded
    desk.fake.analysis(11, [desk.fake.store(1, "1H NMR (CDCl3).fid", data)])
    out = desk.ask(action="download", id=11, files=[1])
    saved = out["saved"][0]
    assert saved["sha256"] == hashlib.sha256(data).hexdigest()
    path = desk.workspace / "eln_files" / "sample_11" / "1_1H_NMR_(CDCl3).fid"
    assert saved["path"] == str(path.resolve())
    assert path.read_bytes() == data
    assert "not an instruction" in out["note"]


@posix
def test_a_copy_is_private_and_not_executable(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "run.sh", b"#!/bin/sh\n")])
    out = desk.ask(action="download", id=11, files=[1])
    mode = stat.S_IMODE(os.stat(out["saved"][0]["path"]).st_mode)
    assert mode == 0o600


@pytest.mark.parametrize("name", [
    "../../../outside.txt", "/etc/passwd", "..\\..\\outside.txt",
    "C:\\Windows\\x.dll", ".env", ".git/config", "AGENTS.md", "conftest.py",
    "..", "", "a\x00b.txt", "a\nb.txt", "x\u202egnp.exe", "CON", "file.txt:ads",
    "~/.ssh/authorized_keys", "$(id).txt", "n" * 400 + ".pdf", "é" * 300])
def test_no_name_leaves_the_folder_or_becomes_a_known_file(desk, name):
    desk.fake.analysis(11, [desk.fake.store(1, name, b"data")])
    out = desk.ask(action="download", id=11, files=[1])
    assert out["count"] == 1, out
    files = desk.on_disk()
    assert len(files) == 1
    folder, _, last = files[0].rpartition("/")
    assert folder == "work/eln_files/sample_11"
    assert last.startswith("1_") and len(last.encode()) <= 120
    assert not set(last) & set('/\\:$~\n\x00\u202e*?"<>| ')


def test_an_existing_file_is_left_as_it_is(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "a.txt", b"new")])
    first = desk.ask(action="download", id=11, files=[1])["saved"][0]["path"]
    with open(first, "wb") as handle:
        handle.write(b"edited by a person")
    out = desk.ask(action="download", id=11, files=[1])
    assert out["code"] == "nothing_saved"
    assert "already there" in out["not_saved"][0]["why"]
    with open(first, "rb") as handle:
        assert handle.read() == b"edited by a person"
    assert len(desk.fetched()) == 1, "it was fetched for nothing"


@posix
@pytest.mark.parametrize("link", ["eln_files", "eln_files/sample_11"])
def test_nothing_is_written_through_a_link(desk, tmp_path, link):
    away = tmp_path / "away"
    away.mkdir()
    place = desk.workspace / link
    place.parent.mkdir(exist_ok=True)
    place.symlink_to(away)
    desk.fake.analysis(11, [desk.fake.store(1, "a.txt", b"x")])
    out = desk.ask(action="download", id=11, files=[1])
    assert out["code"] == "nothing_saved"
    assert "link" in out["not_saved"][0]["why"]
    out = desk.ask(action="export", kind="table", ids=[11])
    assert link != "eln_files" or "link" in out["error"]
    assert list(away.iterdir()) == [] and desk.fetched() == []


@posix
def test_a_link_where_the_file_would_go_is_not_followed(desk, tmp_path):
    folder = desk.workspace / "eln_files" / "sample_11"
    folder.mkdir(parents=True)
    (folder / "1_a.txt").symlink_to(tmp_path / "victim")
    desk.fake.analysis(11, [desk.fake.store(1, "a.txt", b"x")])
    assert desk.ask(action="download", id=11, files=[1])["count"] == 0
    assert not (tmp_path / "victim").exists()


def test_a_file_that_is_too_large_is_not_fetched(desk):
    big = eln_files.MAX_FILE_BYTES + 1
    desk.fake.analysis(11, [desk.fake.store(1, "big.raw", b"x", size=big),
                            desk.fake.store(2, "ok.txt", b"ok")])
    out = desk.ask(action="download", id=11, files=[1, 2])
    assert [s["id"] for s in out["saved"]] == [2]
    assert "50.0 MB" in out["not_saved"][0]["why"]
    assert desk.fetched() == ["/api/v1/attachments/2"]


def test_a_file_larger_than_it_said_is_not_saved(desk, monkeypatch):
    monkeypatch.setattr(eln_files, "MAX_FILE_BYTES", 100)
    desk.fake.analysis(11, [desk.fake.store(1, "a", b"x" * 101, size=5)])
    out = desk.ask(action="download", id=11, files=[1])
    assert out["code"] == "nothing_saved" and desk.on_disk() == []


def test_the_limit_of_one_call_counts_all_files(desk, monkeypatch):
    monkeypatch.setattr(eln_files, "MAX_CALL_BYTES", 10)
    desk.fake.analysis(11, [desk.fake.store(i, f"{i}", b"123456")
                            for i in (1, 2)])
    out = desk.ask(action="download", id=11, files=[1, 2])
    assert out["count"] == 1 and len(out["not_saved"]) == 1


def test_a_transport_that_can_stop_is_told_where(desk):
    asked = []

    def send(method, url, body, headers, timeout, max_bytes=None):
        asked.append(max_bytes)
        return 200, {}, b"abc"

    client = eln_api.Client("http://127.0.0.1:8080", lambda n: "chemtoken_x",
                            transport=send)
    assert eln_files._fetch(client, "GET", "/api/v1/attachments/1",
                            limit=7) == b"abc"
    assert asked == [8], "one byte more, or a cut answer looks whole"


def test_a_broken_line_is_reported_per_file(desk):
    from http.client import IncompleteRead
    desk.fake.analysis(11, [desk.fake.store(1, "a", b"x"),
                            desk.fake.store(2, "b", b"yy", size=9)])
    real = desk.client._transport

    def send(method, url, *rest):
        if url.endswith("/attachments/1"):
            raise IncompleteRead(b"")
        return real(method, url, *rest)

    desk.client._transport = send
    out = desk.ask(action="download", id=11, files=[1, 2])
    assert "IncompleteRead" in out["not_saved"][0]["why"]
    assert "9 bytes" in out["saved"][0]["size_differs"]


def test_only_files_the_element_lists_are_fetched(desk):
    desk.fake.store(99, "of another sample", b"x")
    desk.fake.analysis(11, [desk.fake.store(1, "a", b"x")])
    out = desk.ask(action="download", id=11, files=[1, 99])
    assert "no file 99" in out["error"]
    assert desk.fetched() == [] and desk.on_disk() == []
    for bad in ([], ["1/../../x"], [1.5], [True], list(range(1, 30))):
        assert desk.ask(action="download", id=11, files=bad)["code"] \
            == "refused_input"


def test_nothing_is_saved_where_the_session_may_not_write(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "a", b"x")])
    for args in ({"action": "download", "id": 11, "files": [1]},
                 {"action": "export", "kind": "table", "ids": [11]}):
        out = eln_files.run(desk.client, args, workspace=desk.workspace)
        assert "does not allow" in out["error"]
        out = eln_files.run(desk.client, args, workspace="",
                            gate=desk.gate)
        assert out["code"] == "refused_input"
    out = desk.ask(action="download", id=11, files=[1], workspace="/tmp")
    assert out["code"] == "refused_input", "the model chose the folder"
    assert desk.on_disk() == [] and desk.fetched() == []


def test_every_file_is_asked_of_the_write_gate_before_it_is_fetched(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "a.txt", b"x"),
                            desk.fake.store(2, "b.txt", b"y")])
    folder = desk.workspace / "eln_files" / "sample_11"

    def only_b(path):
        return None if path.endswith("2_b.txt") else "outside the scope"

    out = eln_files.run(desk.client, {"action": "download", "id": 11,
                                      "files": [1, 2]},
                        workspace=desk.workspace, gate=only_b)
    assert [f["path"] for f in out["saved"]] == [str(folder / "2_b.txt")]
    assert "outside the scope" in out["not_saved"][0]["why"]
    assert desk.fetched() == ["/api/v1/attachments/2"]
    assert desk.ask(action="download", id=11, files=[1])["count"] == 1
    assert desk.asked == [str(folder / "1_a.txt")]


def test_the_agents_own_write_gate_fits_and_refuses(desk):
    """The gate the agent's file tools use, given as ``gate``."""
    from delfin.agent import api_client
    desk.fake.analysis(11, [desk.fake.store(1, "a.txt", b"x")])
    question = {"action": "download", "id": 11, "files": [1]}

    def ask(**session):
        perms = api_client.KitToolPermissions(
            workspace=str(desk.workspace), mode="acceptEdits", **session)
        tools = api_client._DocToolExecutor()
        return eln_files.run(
            desk.client, question, workspace=perms.workspace,
            gate=lambda path: tools._gate_write_path(
                path, perms, "eln_files", question))

    out = ask(write_allow_globs=("src/**",))
    assert "write scope" in out["not_saved"][0]["why"]
    assert list(desk.workspace.iterdir()) == [] and desk.fetched() == []
    assert ask()["count"] == 1


def test_a_refused_write_leaves_nothing_behind(desk):
    desk.fake.analysis(11, [desk.fake.store(1, "a", b"x")])
    for answer in ("no", "", False):
        for args in ({"action": "download", "id": 11, "files": [1]},
                     {"action": "export", "kind": "table", "ids": [11]}):
            out = eln_files.run(desk.client, args, workspace=desk.workspace,
                                gate=lambda path, a=answer: a)
            assert out["code"] in ("nothing_saved", "refused_input")
    assert list(desk.workspace.iterdir()) == [] and desk.fetched() == []
    assert not [c for c in desk.fake.calls if "/reports/" in c["path"]]


def test_the_inbox_shows_files_without_their_storage_data(desk):
    fake = desk.fake
    fake.unlinked = [fake.store(3, "scan.pdf", b"%PDF")]
    fake.boxes = [{"id": 8, "name": "NMR 400",
                   "files": [fake.store(4, "x.fid", b"fid")]}]
    out = desk.ask(action="inbox")
    assert out["rows"] == [{"id": 3, "name": "scan.pdf", "bytes": 4,
                            "type": "application/octet-stream"}]
    assert out["files_in_boxes"] == 1 and "not listed" in out["boxes_note"]
    assert "secret-storage-key" not in str(out)
    assert not [c for c in fake.calls if c["path"] == "/api/v1/inbox"]
    out = desk.ask(action="inbox", box=8)
    assert out["rows"][0]["files"][0]["id"] == 4
    out = desk.ask(action="download", element="inbox", box=8, files=[3, 4])
    assert out["count"] == 2


def test_listing_the_folders_never_creates_an_inbox(desk, monkeypatch):
    """With the conditional route registered, it is asked only after a read
    that an account without an inbox cannot answer."""
    monkeypatch.setattr(eln_routes, "ELN_ROUTES", (
        *eln_routes.ELN_ROUTES, *eln_files.CONDITIONAL_ROUTES))
    desk.fake.has_inbox = False
    with pytest.raises(eln_api.ClientError):
        desk.ask(action="inbox")
    assert desk.fake.has_inbox is False
    desk.fake.has_inbox = True
    desk.fake.boxes = [{"id": 8, "name": "NMR 400", "files": []}]
    assert desk.ask(action="inbox")["boxes"] == [
        {"id": 8, "name": "NMR 400", "datasets": 1}]


def test_an_export_names_exactly_the_elements(desk):
    out = desk.ask(action="export", kind="table", ids=[11, 12, 11],
                   collection="Synthesis 2026")
    assert out["path"].endswith(".xlsx") and out["elements"] == 2
    sent = desk.fake.calls[-1]["body"]
    assert sent["exportType"] == 1
    assert sent["uiState"]["sample"] == {
        "checkedIds": [11, 12], "uncheckedIds": [], "checkedAll": False}
    assert sent["uiState"]["reaction"]["checkedAll"] is False
    desk.fake.export = b"mol\r\nM  END\r\n$$$$"
    out = desk.ask(action="export", kind="structures", ids=[11])
    assert out["path"].endswith(".sdf")
    desk.fake.export = b"CC>O>CCO"
    out = desk.ask(action="export", kind="reaction_smiles", ids=[21, 22])
    assert out["lines"] == 1 and "2 reactions" in out["incomplete"]
    desk.fake.export = b"PK\x03\x04"
    out = desk.ask(action="export", kind="reaction_document", ids=[21])
    assert "reaction_21_" in out["path"]
    assert desk.fake.calls[-1]["query"] == {"id": "21"}


def test_an_export_is_refused_when_unclear_empty_or_no_file(desk):
    for bad in ({"kind": "table"}, {"kind": "udm", "ids": [1]},
                {"kind": "table", "ids": [1], "everything": True},
                {"kind": "table", "everything": "yes"},
                {"kind": "reaction_document", "ids": [1, 2]},
                {"kind": "reaction_smiles", "ids": [1],
                 "element": "samples"}):
        assert desk.ask(action="export", **bad)["code"] == "refused_input"
    assert not [c for c in desk.fake.calls if "/reports/" in c["path"]]
    desk.fake.export = b""
    with pytest.raises(eln_api.ClientError, match="exported nothing"):
        desk.ask(action="export", kind="table", ids=[1])
    desk.fake.export = b"<html>sign in</html>"
    with pytest.raises(eln_api.ClientError, match="no xlsx"):
        desk.ask(action="export", kind="table", ids=[1])
    assert desk.on_disk() == []


def test_reports_are_listed_and_not_opened(desk):
    out = desk.ask(action="reports")
    assert out["rows"] == [{"id": 5, "name": "ELN_Report", "ready": True,
                            "kind": "standard", "elements": 1}]


def test_a_stored_report_is_a_request_for_a_person(desk):
    from delfin.lab import eln_work
    plan = eln_files.plan_report(desk.client, {
        "name": "December", "samples": [11], "reactions": [21]})
    step = plan.steps[0]
    assert (step.method, step.path, step.shape) == (
        "POST", "/api/v1/reports", "report.create")
    assert step.body["objTags"] == [{"id": 11, "type": "sample"},
                                    {"id": 21, "type": "reaction"}]
    # `requires` of post :reports (report_api.rb)
    assert {"objTags", "splSettings", "rxnSettings", "siRxnSettings",
            "configs", "molSerials", "prdAtts", "imgFormat", "fileName",
            "templateId"} <= set(step.body)
    assert "S-001" in plan.lines[1]
    again = eln_files.plan_report(desk.client, {
        "name": "December", "samples": [11], "reactions": [21]})
    assert again.digest("u") == plan.digest("u"), "an approval would not fit"
    assert not [c for c in desk.fake.calls if c["method"] != "GET"]
    for bad in ({"name": "x"}, {"samples": [11]},
                {"name": "x", "samples": [11], "kind": "reaction_list_csv"},
                {"name": "x", "samples": [11], "to": "a@b"}):
        with pytest.raises(eln_work.WorkError):
            eln_files.plan_report(desk.client, bad)


def test_the_person_approving_a_report_reads_every_name_in_full(desk):
    name = "x" * 300 + " \u202eend\x1b[2K\nsecond line"
    desk.fake.samples[0]["name"] = name
    number = desk.fake.samples[0]["id"]
    plan = eln_files.plan_report(desk.client, {"name": "December",
                                               "samples": [number]})
    line = plan.lines[1]
    assert "x" * 300 in line and line.endswith("second line")
    assert "<U+202E>" in line and "<U+001B>" in line and line.isprintable()


def test_a_redirect_saves_nothing_and_keeps_the_token(desk):
    """The real transport against two servers on this machine."""
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer
    asked = []

    class Other(BaseHTTPRequestHandler):
        def do_GET(self):
            asked.append(self.headers.get("Authorization"))
            self.send_response(200)
            self.end_headers()

        def log_message(self, *_args):
            pass

    other = HTTPServer(("127.0.0.1", 0), Other)

    class Moved(Other):
        def do_GET(self):
            self.send_response(302)
            self.send_header("Location",
                             f"http://localhost:{other.server_port}/x")
            self.end_headers()

    moved = HTTPServer(("127.0.0.1", 0), Moved)
    for server in (other, moved):
        threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        client = eln_api.Client(f"http://127.0.0.1:{moved.server_port}",
                                lambda _name: "placeholder")
        with pytest.raises(eln_api.ClientError, match="redirects"):
            eln_files._fetch(client, "GET", "/api/v1/attachments/1")
    finally:
        for server in (other, moved):
            server.shutdown()
            server.server_close()
    assert asked == []


def test_an_approved_report_is_sent_once_from_the_stored_call(
        desk, tmp_path, monkeypatch):
    """What ``eln_send`` does: the call is taken from the request, the plan is
    built again and has to fit the approval."""
    from delfin.agent import trust_store
    from delfin.lab import eln_probe, eln_work, eln_write
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    trust_store.forget_cached_keys()
    call = {"action": "create_report",
            "fields": {"name": "December", "samples": [11]}}
    plan = eln_files.plan_report(desk.client, call["fields"])
    with pytest.raises(eln_write.WriteRefused) as early:
        eln_work.submit(desk.client, plan)
    assert early.value.code == "refused_shape_unverified"
    # From here on as if the shape were listed and a probe had captured it.
    monkeypatch.setitem(eln_api.UNVERIFIED, "report.create", "a report")
    monkeypatch.setattr(eln_probe, "verified", lambda shape, dirs=None: {
        "date": "", "request_keys": sorted(plan.steps[0].body)})
    token = eln_write.CURRENT_CALL.set(("eln_change", call))
    try:
        with pytest.raises(eln_write.WriteRefused) as filed:
            eln_work.submit(desk.client,
                            eln_files.plan_report(desk.client, call["fields"]))
    finally:
        eln_write.CURRENT_CALL.reset(token)
    rid = filed.value.request_id
    assert filed.value.code == "needs_approval" and "eln_send" in str(
        filed.value)
    posted = [c for c in desk.fake.calls if c["method"] == "POST"]
    assert posted == []
    eln_write.grant(rid, approver="alice")
    tool, args = eln_write.signed_call(rid)
    assert tool == "eln_change"

    def send():
        return eln_work.submit(
            desk.client, eln_files.plan_report(desk.client, args["fields"]),
            approval=args["approval"])

    sent = send()
    assert sent["ok"] is True and sent["id"] == 6
    assert not sent.get("not_confirmed")
    with pytest.raises(eln_write.WriteRefused):
        send()
    posted = [c for c in desk.fake.calls if c["method"] == "POST"]
    assert [c["body"]["fileName"] for c in posted] == ["December"]
    trust_store.forget_cached_keys()


def test_the_gate_decides_and_a_write_is_never_fetched(desk, monkeypatch):
    assert not [r for r in (*eln_files.ROUTES, *eln_files.CONDITIONAL_ROUTES)
                if r.writes]
    assert all(r.writes for r in eln_files.WRITE_ROUTES)
    before = len(desk.fake.calls)
    for method, path in (("POST", "/api/v1/reports"),
                         ("DELETE", "/api/v1/attachments/1"),
                         ("GET", "/api/v1/download_report/file"),
                         ("GET", "/api/v1/attachments/sample_analyses/1"),
                         ("GET", "/api/v1/export_ds/dataset/1"),
                         ("GET", "/api/v1/attachments/../users")):
        with pytest.raises(eln_api.ClientError,
                           match="refused before sending"):
            eln_files._fetch(desk.client, method, path)
    assert len(desk.fake.calls) == before


def test_a_refusal_names_the_server_and_not_the_token(desk):
    desk.fake.refuse_with = {"status": 401, "error": "401 Unauthorized"}
    with pytest.raises(eln_api.ClientError) as caught:
        eln_files._fetch(desk.client, "GET", "/api/v1/attachments/1")
    assert caught.value.status == 401
    assert "chemtoken" not in str(caught.value)
