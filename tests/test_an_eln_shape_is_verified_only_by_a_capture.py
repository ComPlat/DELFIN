"""A shape counts as verified only when a capture of it exists.

The claim this file protects, in one sentence: DELFIN sends no create whose
request shape was never established from a real instance.

On ``origin/main`` that claim is false in the direction that matters.
:data:`delfin.lab.eln_api.UNVERIFIED` names three shapes -- the attributes a
reaction create requires, the container nesting a fresh sample needs, the body
that maps uploaded keys onto an element -- and the module docstring of
``eln_write`` says such a body "is refused rather than guessed at". Nothing
reads ``UNVERIFIED``: an approved ``eln_draft`` reached
``POST /api/v1/reactions`` with ``name`` + ``collection_id`` and nothing else.
A body the server accepts by filling in defaults is indistinguishable, from
this side, from a right one -- which is why "no error came back" was never
evidence.

What is measured here, each through a product entry point:

* ``delfin-agent eln probe`` through ``delfin.agent.cli.main`` -- the person's
  own command, over a loopback HTTP server, so the request travels the real
  transport, the real route gate and the real header handling;
* the redaction, on the fixture directory that run produced, with a token, an
  e-mail address and a person's name planted in the server's answers;
* the two conditions a create needs (``--test-instance`` AND the address
  typed back), and the cleanup list when a delete is refused;
* ``eln_draft`` / ``eln_attach`` through ``delfin.lab.eln_tools.execute`` --
  the dispatch a model's tool call lands in -- refusing
  ``refused_shape_unverified`` with no request on the wire, and sending once a
  capture exists.

No test here reaches the network beyond 127.0.0.1, and the product skips its
proxy for a loopback address.
"""

from __future__ import annotations

import http.server
import json
import threading
from pathlib import Path

import pytest

import _eln_fake
from _eln_fake import FAKE_URL, FakeELN
from _eln_whole_fake import WholeELN

#: The version the fake names as its own. Read through ``getattr`` so this
#: module still COLLECTS on the base tree, where the fake predates it: a
#: collection error would make every test here red for the wrong reason, and
#: the point of this file is the behaviour, not the import.
SERVER = getattr(_eln_fake, "SERVER", "unspecified")

#: What the server is made to say, so the redaction has something to fail on.
#: The token is the one the fake itself requires as a bearer: if a capture
#: kept it, these tests would see it.
PLANTED_TOKEN = "chemtoken_PLANTED_do_not_capture_9f2a"
PLANTED_EMAIL = "someone.planted@example.test"


@pytest.fixture
def person(tmp_path, monkeypatch):
    """A scratch HOME, lab dir and credential -- and NO capture directory."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "no-captures"))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.agent import credentials
    credentials.set_credential("CHEMOTION_API_TOKEN", PLANTED_TOKEN,
                               store="file")
    return tmp_path


@pytest.fixture
def served(person, monkeypatch):
    """A live loopback ELN serving the fake. Yields ``(base_url, fake)``.

    The product's own transport is used (``eln_api._urlopen_send`` by
    default), not the fake's ``send`` function: a CLI test that swapped the
    transport would skip the gate, the bearer header and the header handling
    a capture records.
    """
    fake = WholeELN(token=PLANTED_TOKEN)

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def _dispatch(self):
            length = int(self.headers.get("Content-Length") or 0)
            body = self.rfile.read(length) if length else None
            url = f"http://{self.headers.get('Host')}{self.path}"
            status, headers, payload = fake.send(
                self.command, url, body, dict(self.headers.items()), 30.0)
            self.send_response(status)
            for key, value in (headers or {}).items():
                self.send_header(key, value)
            # A header the product would read if it copied every header: the
            # capture must carry no e-mail address, this one included.
            self.send_header("X-Debug-Contact", PLANTED_EMAIL)
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        do_GET = do_POST = do_PUT = do_DELETE = _dispatch

        def log_message(self, *a):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=srv.serve_forever, daemon=True)
    thread.start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    monkeypatch.setenv("DELFIN_ELN_URL", base)
    try:
        yield base, fake
    finally:
        srv.shutdown()
        srv.server_close()


def _capture_files(directory: Path) -> list:
    return sorted(Path(directory).glob("*.json"))


def _record(directory: Path) -> dict:
    path = next(p for p in _capture_files(directory)
                if p.name.endswith(".capture.json"))
    return json.loads(path.read_text(encoding="utf-8"))


def _fixture(directory: Path, shape: str) -> dict:
    path = next(p for p in _capture_files(directory)
                if p.name.endswith(f".{shape}.json"))
    return json.loads(path.read_text(encoding="utf-8"))


def _all_text(directory: Path) -> str:
    return "\n".join(p.read_text(encoding="utf-8")
                     for p in _capture_files(directory))


def _created(fake: FakeELN) -> list:
    """The creates that reached the server, whatever the client believes."""
    return [c for c in fake.calls
            if c["method"] == "POST"
            and c["path"] in ("/api/v1/collections", "/api/v1/samples",
                              "/api/v1/reactions", "/api/v1/research_plans",
                              "/api/v1/attachments/upload_chunk")]


# ---------------------------------------------------------------------------
# 1. The command exists, and is reached through cli.main
# ---------------------------------------------------------------------------

def test_the_probe_is_reached_through_the_person_cli(served, tmp_path, capsys):
    """``delfin-agent eln probe`` -- through ``cli.main``, not the helper.

    On the base tree ``eln probe`` is an argparse error: the subcommand does
    not exist, so the process stops before any request. That is the RED this
    test carries, and it is why it is worth writing -- a mechanism nobody can
    reach from the command a person types is not a capability.
    """
    base, fake = served
    out_dir = tmp_path / "captures"
    from delfin.agent import cli

    code = cli.main(["eln", "probe", "--capture", str(out_dir)])
    printed = capsys.readouterr().out
    assert code == 0, printed + capsys.readouterr().err
    assert _capture_files(out_dir), printed
    # The fixture names are ``<stamp>.<shape>.json``; the shape itself carries
    # a dot, so the stamp is dropped from the front and the suffix from the
    # back rather than splitting on every dot.
    shapes = {p.name.split(".", 1)[1][:-len(".json")]
              for p in _capture_files(out_dir) if p.name.count(".") >= 3}
    for shape in ("collections.list", "samples.search", "reactions.search"):
        assert shape in shapes, (shape, shapes)

    record = _record(out_dir)
    assert record["base_url"] == base
    assert record["writes_allowed"] is False
    assert record["created"] == []
    assert _created(fake) == [], "a read-only run created something"
    assert "creates: not attempted" in printed


def test_the_capture_records_the_server_version_it_saw(served, tmp_path):
    """A verified shape carries the version of the server it was captured on."""
    from delfin.agent import cli

    out_dir = tmp_path / "captures"
    assert cli.main(["eln", "probe", "--capture", str(out_dir)]) == 0
    fixture = _fixture(out_dir, "collections.list")
    assert fixture["verified"] is True
    assert fixture["server_version"] == SERVER
    assert fixture["version_source"].startswith("the server's")
    assert fixture["status"] == 200
    # The answer's SHAPE, not its content: keys, types and counts only.
    assert set(fixture["response"]["object"]) == {"own", "shared_with_me"}
    # Three own collections: the fake's two named ones plus the account's
    # locked root collection ``All`` (`collection.rb`: `label: 'All',
    # is_locked: true`), which `serialized_own_collections_for` serves like
    # any other own collection -- so a client that needs a collection to
    # search in can find the one that holds everything.
    assert fixture["response"]["object"]["own"]["array"]["n"] == 3


# ---------------------------------------------------------------------------
# 2. Redaction, measured on the files the run actually wrote
# ---------------------------------------------------------------------------

def test_neither_the_token_nor_an_email_nor_a_sample_name_reaches_a_capture(
        served, tmp_path):
    """The redaction, on the capture a real run produces.

    The server answers with the planted token in no body but with the planted
    e-mail in a header, and with real sample names in every search answer.
    None of the three may appear in ANY file the run wrote.
    """
    from delfin.agent import cli

    out_dir = tmp_path / "captures"
    assert cli.main(["eln", "probe", "--capture", str(out_dir)]) == 0
    text = _all_text(out_dir)
    assert PLANTED_TOKEN not in text
    assert PLANTED_EMAIL not in text
    # A sample's name is somebody's work; a shape does not need it.
    assert "S-001" not in text
    assert "Synthesis 2026" not in text
    # The token is not even in a str length that could be inverted back:
    # no field records the bearer's length, because no header but the
    # server's version is kept at all.
    assert "authorization" not in text.lower()


def test_a_record_that_would_leak_a_secret_is_refused_rather_than_written(
        tmp_path):
    """The last gate: a record carrying a credential is an error, not a file.

    This test can fail: its input is a record holding the token in a field the
    shape descriptor would never produce, which is exactly what a later change
    that starts recording values would create.
    """
    from delfin.lab import eln_probe

    target = tmp_path / "would-be.json"
    with pytest.raises(RuntimeError) as refused:
        eln_probe._write(target, {"format": eln_probe.FORMAT,
                                  "detail": f"bad token {PLANTED_TOKEN}"},
                         [PLANTED_TOKEN])
    assert "refusing to write" in str(refused.value)
    assert not target.exists()


def test_the_shape_descriptor_records_no_string_value():
    """``shape_of`` keeps keys, types, lengths and counts -- never a value."""
    from delfin.lab import eln_probe

    shape = eln_probe.shape_of({"name": "Oxidation of 4a",
                                "collection_id": 3,
                                "tags": ["a", "b"]})
    assert shape["object"]["name"] == {"type": "string",
                                       "len": len("Oxidation of 4a")}
    assert shape["object"]["collection_id"] == {"type": "number"}
    assert shape["object"]["tags"]["array"]["n"] == 2
    assert "Oxidation" not in json.dumps(shape)


# ---------------------------------------------------------------------------
# 3. A create needs the flag AND the address typed back
# ---------------------------------------------------------------------------

def test_the_create_phase_never_runs_without_the_test_instance_flag(
        served, tmp_path):
    base, fake = served
    del base
    from delfin.agent import cli

    assert cli.main(["eln", "probe", "--capture", str(tmp_path / "c")]) == 0
    assert _created(fake) == []
    assert [c for c in fake.calls if c["method"] == "DELETE"] == []


def test_the_confirmation_names_the_address_and_a_wrong_answer_creates_nothing(
        served, monkeypatch, capsys):
    """The confirmation is the person TYPING the base URL, not pressing y."""
    from delfin.agent import cli

    base, fake = served
    prompted: list = []

    def _answer(prompt=""):
        prompted.append(prompt)
        return "http://elsewhere.test"

    monkeypatch.setattr("builtins.input", _answer)
    cli.main(["eln", "probe", "--capture", str(Path(_tmpdir())),
              "--test-instance"])
    out = capsys.readouterr()
    # What the person saw names the instance before anything is created.
    assert base in out.out
    assert "CREATES" in out.out
    assert "creates: not attempted (the confirmation was not given)" in out.out
    # And nothing was created, measured on the server rather than the record.
    assert _created(fake) == []
    assert [c for c in fake.calls if c["method"] == "DELETE"] == []
    # The reason the answer was refused names the address the probe WOULD use,
    # so a person who typed the wrong thing can see which instance is meant.
    assert base in out.err


def _tmpdir() -> str:
    import tempfile
    return tempfile.mkdtemp(prefix="elnprobe-")


def test_the_creates_happen_in_the_probes_own_collection_and_are_removed(
        served, tmp_path, monkeypatch):
    """With the flag and the typed address: creates inside delfin-probe-<date>.

    Every create is inside the collection the probe made, every one is listed
    in the capture, and each is deleted again where the API has a route for
    it -- measured as the collection being absent from the server's own list
    afterwards, not as the record saying "removed".
    """
    from delfin.agent import cli

    base, fake = served
    before = {row["id"] for row in fake.own}
    monkeypatch.setattr("builtins.input", lambda *a: base)
    out_dir = tmp_path / "captures"
    code = cli.main(["eln", "probe", "--capture", str(out_dir),
                     "--test-instance"])
    record = _record(out_dir)
    assert record["confirmed"] is True
    assert record["probe_collection"].startswith(
        f"delfin-probe-{record['captured'][:10]}"), record["probe_collection"]
    assert [row["what"] for row in record["created"]] == \
        ["sample", "reaction", "research_plan", "attachment", "collection",
         "report", "wellplate", "sample", "screen", "cell_line",
         "device_description", "vessel", "macromolecule_sample",
         "generic_element"]
    # What the API cannot delete is named, not passed over.
    assert {row["what"] for row in record["not_removed"]} == {
        "research_plan", "attachment", "report", "screen", "cell_line",
        "generic_element"}
    # The collection the probe made is gone from the server again.
    assert {row["id"] for row in fake.own} == before
    assert [row["what"] for row in record["removed"]] == \
        ["reaction", "material", "material", "material", "collection",
         "wellplate", "sample", "device_description", "vessel",
         "macromolecule_sample", "sample", "collection"], record["not_removed"]
    assert code == 0, record.get("shapes")

    # Every gated shape is now verified -- by THESE captures.
    from delfin.lab import eln_api, eln_probe
    for shape in eln_api.UNVERIFIED:
        got = eln_probe.verified(shape, [out_dir])
        assert got is not None, (shape, record["shapes"])
        assert got["server_version"] == SERVER


@pytest.mark.parametrize("name, runs", [("delfin", True), ("probe", False)])
def test_an_account_named_like_the_program_can_probe(person, monkeypatch,
                                                     name, runs):
    """Its name is in every record ("delfin-probe-..."), and names nobody.
    Any other name the record would carry is still refused."""
    monkeypatch.setenv("DELFIN_PERSON", name)
    if runs:
        assert _capture_files(_eln_fake.seed_captures(person / "own"))
    else:
        with pytest.raises(RuntimeError, match="refusing to write"):
            _eln_fake.seed_captures(person / "own")


def test_what_the_probe_could_not_remove_is_listed_and_printed(
        served, tmp_path, monkeypatch, capsys):
    """A refused delete is reported, not claimed as a cleanup.

    The server answers 403 to every delete -- what a locked collection does
    (``collection_api.rb``: ``error!('A locked collection cannot be deleted',
    403)``). The elements stay, and the run says which, and why.
    """
    from delfin.agent import cli

    base, fake = served
    original = fake.send

    def send(method, url, body, headers, timeout):
        if method == "DELETE":
            return (403, {"content-type": "application/json",
                          "server": SERVER},
                    json.dumps({"error": "403 Forbidden"}).encode())
        return original(method, url, body, headers, timeout)

    fake.send = send
    monkeypatch.setattr("builtins.input", lambda *a: base)
    out_dir = tmp_path / "captures"
    cli.main(["eln", "probe", "--capture", str(out_dir), "--test-instance"])
    record = _record(out_dir)
    assert record["removed"] == []
    listed = [row["what"] for row in record["not_removed"]]
    for what in ("reaction", "sample", "collection"):
        assert what in listed, listed
    by_what = {row["what"]: row for row in record["not_removed"]}
    for what in ("reaction", "sample", "collection"):
        assert "403" in by_what[what]["why"], by_what[what]
    # The attachment is listed too, with ITS reason -- there is no delete
    # route for one, so "could not be removed" is the honest report.
    assert "attachment" in listed, listed
    printed = capsys.readouterr().out
    assert "NOT removed" in printed


def test_an_agent_session_cannot_run_the_create_phase(served, person,
                                                      monkeypatch):
    """``--test-instance`` is a person's command: it creates on the instance.

    The process marker stops it at the CLI, before a client is built -- the
    same gate ``eln approve`` has.
    """
    from delfin.agent import cli

    base, _fake = served
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "4242")
    with pytest.raises(SystemExit) as stop:
        cli.main(["eln", "probe", "--capture", str(person / "c"),
                  "--test-instance"])
    assert stop.value.code == 3


def test_a_read_only_probe_is_still_a_reads_only_run_inside_a_session(
        served, person, monkeypatch, tmp_path):
    """The read half is not refused: a session must be able to see a capture.

    The refusal above is about CREATING. A session that cannot run the
    read-only probe cannot tell what is missing, so this pins the other side
    of the same rule.
    """
    from delfin.agent import cli

    base, fake = served
    del base
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "4242")
    assert cli.main(["eln", "probe", "--capture", str(tmp_path / "c")]) == 0
    assert _created(fake) == []


def test_a_delete_cannot_be_reached_through_an_approval(served, person,
                                                        monkeypatch):
    """The person-only routes are refused by ``send_approved``, ticket or not.

    A delete has no approval ledger entry: it is not a draft, a person cannot
    judge it in advance, and the element model has no undelete. So the
    ``person_only`` entries are refused on the approval path by DESIGN, and
    only ``send_as_person`` reaches them -- with a ticket an agent session
    cannot mint.
    """
    from delfin.lab import eln_api, eln_tools

    fake = WholeELN(token=PLANTED_TOKEN)
    client = eln_api.Client(FAKE_URL, lambda name: PLANTED_TOKEN,
                            transport=fake.send)
    digest = eln_api.person_ticket(base_url=FAKE_URL, method="DELETE",
                                   path="/api/v1/samples/11")
    with pytest.raises(eln_api.ClientError) as refused:
        client.send_approved("DELETE", "/api/v1/samples/11", digest=digest,
                             body=None)
    assert "person" in str(refused.value)
    assert fake.calls == [], fake.calls


def test_a_delete_without_the_persons_ticket_does_not_reach_the_wire(
        served, person, monkeypatch):
    """``send_as_person`` mints nothing inside an agent session, and refuses."""
    from delfin.lab import eln_api

    fake = WholeELN(token=PLANTED_TOKEN)
    client = eln_api.Client(FAKE_URL, lambda name: PLANTED_TOKEN,
                            transport=fake.send)
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "4242")
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    with pytest.raises(eln_api.ClientError) as refused:
        client.send_as_person("DELETE", "/api/v1/samples/11")
    message = str(refused.value)
    assert "person" in message and "agent session" in message, message
    assert fake.calls == [], fake.calls


def test_the_persons_own_process_can_delete_what_it_created(served, person,
                                                            monkeypatch):
    """The control: without the marker the same call reaches the server.

    One deletion of the fake's own sample 11, which every request in this file
    re-creates for itself. Without this test the two refusals above would pass
    on a route that never works at all.
    """
    from delfin.lab import eln_api

    fake = WholeELN(token=PLANTED_TOKEN)
    client = eln_api.Client(FAKE_URL, lambda name: PLANTED_TOKEN,
                            transport=fake.send)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    answer = client.send_as_person("DELETE", "/api/v1/samples/11")
    assert answer.status == 200
    assert fake.deleted == [{"element": "samples", "id": 11}]
    # And a ticket for one path does not cover another: the same ticket on a
    # different element is refused before anything is sent.
    fake.calls.clear()
    ticket = eln_api.person_ticket(base_url=FAKE_URL, method="DELETE",
                                   path="/api/v1/samples/12")
    with pytest.raises(eln_api.ClientError) as refused:
        client.send_as_person("DELETE", "/api/v1/samples/13", ticket=ticket)
    assert "does not cover" in str(refused.value)
    assert fake.calls == [], fake.calls


# ---------------------------------------------------------------------------
# 4. The gate on the write, through the tool dispatch
# ---------------------------------------------------------------------------

def _draft_through_the_tool(fake: FakeELN, **extra) -> dict:
    from delfin.lab import eln_tools
    args = {"element": "reaction", "name": "Oxidation of 4a",
            "collection_id": 3, "_transport": fake.send}
    args.update(extra)
    return json.loads(eln_tools.execute("eln_draft", args, None))


def test_a_draft_without_a_capture_is_refused_and_nothing_is_sent(person):
    """THE change, through the dispatch a model's tool call reaches.

    On the base tree an approved draft reaches ``POST /api/v1/reactions``:
    ``create_draft`` has never read ``UNVERIFIED``. On this branch the same
    call is refused with ``refused_shape_unverified`` before anything is
    filed, and the server sees no request at all -- measured on ``fake.calls``
    and on the approval ledger, not on the return value alone.
    """
    from delfin.lab import eln_write

    fake = WholeELN(token=PLANTED_TOKEN)
    out = _draft_through_the_tool(fake)
    assert out.get("code") == "refused_shape_unverified", out
    assert "reaction.create" in out["error"]
    assert "eln probe" in out["error"], "the refusal names no way forward"
    # Nothing was filed, so a person is never handed an approval id for a
    # request that would then be refused, and nothing reached the server.
    assert not out.get("request_id"), out
    assert eln_write.pending() == []
    assert fake.calls == [], fake.calls


def test_the_same_draft_is_sent_once_the_shape_has_a_capture(
        person, tmp_path, monkeypatch):
    """The control for the test above: same call, a capture present, sent.

    Without this pair the refusal could be any refusal. The capture is
    produced by the REAL probe against the same fake, so what the reader
    accepts is what the probe writes.
    """
    from _eln_fake import seed_captures
    from delfin.lab import eln_write

    fake = WholeELN(token=PLANTED_TOKEN)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures", fake=fake))
    filed = _draft_through_the_tool(fake)
    assert filed.get("code") == "needs_approval", filed
    rid = filed["request_id"]
    eln_write.grant(rid)
    fake.calls.clear()

    out = _draft_through_the_tool(fake, approval=rid)
    assert out.get("ok") is True, out
    posts = [c for c in fake.calls if c["method"] == "POST"]
    assert len(posts) == 1
    assert posts[0]["path"] == "/api/v1/reactions"


def test_an_attachment_without_a_capture_is_refused_before_filing(person):
    """``attachment.attach`` is gated on the same evidence, at the same point."""
    from delfin.lab import eln_tools

    fake = WholeELN(token=PLANTED_TOKEN)
    out = json.loads(eln_tools.execute(
        "eln_attach",
        {"content": b"t,y\n", "element_type": "Sample", "element_id": 11,
         "filename": "run.csv", "_transport": fake.send}, None))
    assert out.get("code") == "refused_shape_unverified", out
    assert "attachment.attach" in out["error"]
    assert not out.get("request_id"), "a request was filed anyway"
    assert [c for c in fake.calls if "attachments" in c["path"]] == []


def test_the_status_lists_every_shape_the_data_names_with_its_reason(
        person, tmp_path, monkeypatch, capsys):
    """``eln probe --status``: one row per UNVERIFIED shape, with the reason.

    The count is asserted against the DATA, not a number written here: a shape
    added to ``UNVERIFIED`` must appear, which is what makes this a guard
    rather than a snapshot of today.
    """
    from delfin.agent import cli
    from delfin.lab import eln_api

    empty = tmp_path / "none"
    assert cli.main(["eln", "probe", "--capture", str(empty),
                     "--status"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert set(out["shapes"]) == set(eln_api.UNVERIFIED)
    assert not any(row["verified"] for row in out["shapes"].values())
    assert out["shapes"]["reaction.create"]["reason"].startswith(
        "the full set of attributes")

    # With captures from the real probe: every create shape reads verified,
    # and the date and version come from the fixture, not from a claim.
    from _eln_fake import seed_captures
    fake = WholeELN(token=PLANTED_TOKEN)
    captures = seed_captures(tmp_path / "lit", fake=fake)
    assert cli.main(["eln", "probe", "--capture", captures, "--status"]) == 0
    after = json.loads(capsys.readouterr().out)
    for shape in eln_api.UNVERIFIED:
        assert after["shapes"][shape]["verified"] is True, after["shapes"]
        assert after["shapes"][shape]["server_version"] == SERVER


@pytest.mark.parametrize("shape", ["", "wellplate.creat", "nobody.declared"])
def test_a_shape_nobody_declared_is_refused(shape, tmp_path):
    from delfin.lab import eln_write
    assert "not in eln_api.UNVERIFIED" in eln_write._unverified(
        shape, [tmp_path], body={"name": "x"})
