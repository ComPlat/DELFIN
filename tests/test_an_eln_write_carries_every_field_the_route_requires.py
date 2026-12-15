"""The create bodies carry the fields the routes declare REQUIRED.

Measured 2026-12-09 against a Chemotion test instance, three answers:

* ``samples.search``: HTTP 400 "selection is missing, collection_id is
  missing" -- the probe sent only ``{page, per_page}``.
* ``sample.create``: HTTP 400 "target_amount_value, target_amount_unit,
  description, purity, location, is_top_secret, container are missing".
* ``reaction.create``: HTTP 400 "container is missing".

Each test below replays one of those answers through a transport that
enforces exactly what the route's ``params`` block declares, and asserts the
request the product actually SENDS now satisfies it. The server side of each
rule is quoted from source in the test that uses it, so the fake cannot
invent a rule:

* ``search_api.rb`` @3657b15 ``params :search_params``: ``requires
  :selection, type: Hash`` (line 34) and ``requires :collection_id, type:
  String`` (line 90).
* ``sample_api.rb`` @3657b15 lines 433-480: ``requires target_amount_value,
  target_amount_unit, description, purity, location, is_top_secret`` and
  ``requires :container``.
* ``reaction_api.rb`` @3657b15 ``post '/'``: ``requires :materials`` and
  ``requires :container``.
* ``update_datamodel.rb``: ``resolve_root`` -> ``create_root`` when
  ``creating``, and ``create_or_update_containers`` walks ``children``.

Red on the base: every body below lacked the field the assertion names.
"""

from __future__ import annotations

import http.server
import json
import threading
from datetime import datetime, timezone

import pytest

from _eln_fake import FakeELN

#: A bearer token the fake accepts (``api.rb`` requires the ``chemtoken``
#: prefix) and that no capture may ever hold. Local to this module: a token
#: imported from another test file would couple two suites' fixtures.
TOKEN = "chemtoken_ROUTE_FIELDS_9f2a"

#: The routes' declared requirements, transcribed from the source lines named
#: in the module docstring. A body missing one is answered 400 with the
#: server's own sentence -- the sentence the test instance printed.
_REQUIRED = {
    "/api/v1/samples": ("target_amount_value", "target_amount_unit",
                        "description", "purity", "location", "is_top_secret",
                        "container"),
    "/api/v1/reactions": ("materials", "container"),
}
_SEARCH_REQUIRED = ("selection", "collection_id")


class StrictELN(FakeELN):
    """The fake, refusing a create body the real route would refuse.

    ``FakeELN`` stores what it is posted; the real create endpoints VALIDATE
    first. Without the validation a test cannot tell a body that works from
    one the server answers 400 to, which is the whole defect this file is
    about. Everything else is the fake's own behaviour, unchanged.

    ``refuse_path`` refuses ONE route (by path prefix) and lets the rest of
    the server answer normally, so a test can put a failure on the route it
    is about instead of on every request the probe makes.
    """

    def __init__(self, **kw) -> None:
        super().__init__(**kw)
        # This server version serves no research-plan search route
        # (search_api.rb declares no research_plans namespace); a client
        # asking anyway is answered 404, which is what the probe measured
        # on 2026-12-09.
        self.refuse_path: dict = {
            "/api/v1/search/research_plans": {"status": 404,
                                              "error": "404 Not Found"}}

    def send(self, method, url, body, headers, timeout):
        from urllib.parse import urlsplit

        path = urlsplit(url).path
        payload = {}
        if body:
            try:
                payload = json.loads(body.decode("utf-8"))
            except Exception:                           # noqa: BLE001
                payload = {}
        for prefix, refusal in self.refuse_path.items():
            if path.startswith(prefix):
                return self._json(refusal["status"],
                                  {"error": refusal["error"]})
        if path.startswith("/api/v1/search/") and method == "POST":
            missing = [key for key in _SEARCH_REQUIRED if key not in payload]
            if missing:
                # search_api.rb: Grape's presence validator, which takes the
                # KEY's presence. The server's own wording, in its own order.
                return self._json(400, {
                    "error": ", ".join(f"{k} is missing" for k in missing)})
        if method == "POST":
            # The CREATE routes only: ``/api/v1/search/samples`` also ends in
            # "samples", and applying the create requirements to a search was
            # this fake's own bug -- the request it refused had every key.
            wanted = _REQUIRED.get(path.rstrip("/"))
            if wanted:
                missing = [key for key in wanted if key not in payload]
                if missing:
                    return self._json(400, {
                        "error": ", ".join(missing) + " are missing"})
        return super().send(method, url, body, headers, timeout)


@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A person's environment pointed at a loopback server speaking ``Strict``.

    The PRODUCT's transport is used (``eln_api._urlopen_send``), so the test
    measures the request that leaves the client -- the gate, the bearer
    header and the body as sent -- rather than a hand-called helper.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()

    fake = StrictELN(token=TOKEN)
    # The credential the PRODUCT reads (``eln_tools._credential`` -> the
    # credential store), not a function handed to the client: a CLI test that
    # injected its own credential function would skip the store the real
    # command goes through.
    from delfin.agent import credentials
    credentials.set_credential("CHEMOTION_API_TOKEN", TOKEN, store="file")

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
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        do_GET = do_POST = do_DELETE = _dispatch

    server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = f"http://127.0.0.1:{server.server_port}"
    monkeypatch.setenv("DELFIN_ELN_URL", url)
    try:
        yield url, fake
    finally:
        server.shutdown()
        server.server_close()


def _client(url: str):
    from delfin.lab import eln_api
    return eln_api.Client(url, lambda name: TOKEN)


@pytest.fixture
def capture(tmp_path):
    """A capture directory for one probe run."""
    return tmp_path / "captures"


@pytest.fixture
def captured(eln, capture, monkeypatch):
    """The captures a write needs before it may be filed at all.

    A create is refused ``refused_shape_unverified`` until a capture of its
    shape exists, so a test that reaches the send path establishes that
    precondition the way an operator does -- by probing, with writes and the
    confirmation -- instead of hand-writing a fixture.
    """
    from delfin.lab import eln_probe

    url, fake = eln
    eln_probe.run(_client(url), capture, allow_writes=True,
                  confirm=lambda address: True,
                  now=datetime.now(timezone.utc))
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(capture))
    assert eln_probe.verified("sample.create", [capture]) is not None
    assert eln_probe.verified("reaction.create", [capture]) is not None
    return capture


# ---------------------------------------------------------------------------
# 1. The probe's search carries selection + collection_id
# ---------------------------------------------------------------------------

def test_the_probes_search_is_scoped_to_a_collection_the_route_accepts(
        eln, capture):
    """RED on the base: the probe sent ``{page, per_page}`` and was answered
    400 'selection is missing, collection_id is missing'.

    The search is asserted on the SERVER's answer: a 400 would leave the
    shape unverified, so ``verified`` is the measurement.
    """
    from delfin.lab import eln_probe

    url, fake = eln
    record = eln_probe.run(_client(url), capture, allow_writes=False)
    for shape in ("samples.search", "reactions.search"):
        row = record["shapes"][shape]
        assert row["status"] == 200, (shape, row)
        assert row["verified"] is True, (shape, row)

    searched = [c for c in fake.calls if c["path"].startswith("/api/v1/search/")]
    assert searched, fake.calls
    for call in searched:
        assert "selection" in call["body"], call["body"]
        assert "collection_id" in call["body"], call["body"]


# ---------------------------------------------------------------------------
# 2. A sample draft carries every field the sample route requires
# ---------------------------------------------------------------------------

def test_a_sample_draft_carries_every_field_the_sample_route_requires(
        eln, captured):
    """RED on the base: the body held name + collection_id and the route
    answered 400 naming seven fields.

    Driven through the tool dispatch (``eln_tools.execute``), not the
    builder: the claim is about the request the product files.
    """
    from delfin.lab import eln_tools, eln_write

    url, fake = eln
    out = json.loads(eln_tools.execute(
        "eln_draft",
        {"element": "sample", "name": "Benzaldehyde test",
         "collection_id": fake.own[0]["id"]}))
    assert out.get("code") == "needs_approval", out
    body = out["draft"]["body"]
    for key in _REQUIRED["/api/v1/samples"]:
        assert key in body, (key, sorted(body))
    assert body["purity"] == 1.0 and body["target_amount_unit"] == "g"
    assert body["is_top_secret"] is False
    assert body["container"]["container_type"] == "root"
    assert body["container"]["is_new"] is True
    assert body["container"]["children"] == []

    # The body the route gets, once a person approves it: the server's own
    # answer is 200, which is the measurement -- not the dict above.
    rid = out["request_id"]
    eln_write.grant(rid)
    sent = json.loads(eln_tools.execute(
        "eln_draft",
        {"element": "sample", "name": "Benzaldehyde test",
         "collection_id": fake.own[0]["id"], "approval": rid}))
    assert sent.get("ok") is True, sent
    assert sent["status"] == 200, sent


def test_a_sample_draft_keeps_the_values_the_agent_passed(eln, captured):
    """The control: the defaults fill a GAP, they do not overwrite.

    A purity the agent measured must reach the server as measured; a value
    this build invented over it would be a wrong number in the ELN.

    ``fields`` is the route ``eln_tools._draft`` takes a caller's own
    attributes on (the flat spelling names only name/collection_id/materials/
    body/description/observation, and the MCP signature names fewer still),
    so this is the shape a draft with a measured purity actually arrives in.
    """
    from delfin.lab import eln_tools

    url, fake = eln
    out = json.loads(eln_tools.execute(
        "eln_draft",
        {"element": "sample", "collection_id": 3,
         "fields": {"name": "weighed", "purity": 0.95,
                    "target_amount_value": 12.5,
                    "target_amount_unit": "mg",
                    "description": "from the balance",
                    "location": "shelf B"}}))
    assert out.get("code") == "needs_approval", out
    body = out["draft"]["body"]
    assert body["purity"] == 0.95
    assert body["target_amount_value"] == 12.5
    assert body["target_amount_unit"] == "mg"
    assert body["description"] == "from the balance"
    assert body["location"] == "shelf B"
    # And the field the caller did NOT set is still filled, not dropped.
    assert body["is_top_secret"] is False
    assert body["container"]["container_type"] == "root"


# ---------------------------------------------------------------------------
# 3. A reaction draft carries the container the reaction route requires
# ---------------------------------------------------------------------------

def test_a_reaction_draft_carries_the_container_the_route_requires(eln,
                                                                  captured):
    """RED on the base: 'container is missing'."""
    from delfin.lab import eln_tools, eln_write

    url, fake = eln
    fields = {"element": "reaction", "name": "Oxidation of 4a",
              "collection_id": fake.own[0]["id"],
              "materials": {"reactants": [{"smiles": "CCO"}]}}
    out = json.loads(eln_tools.execute("eln_draft", dict(fields)))
    assert out.get("code") == "needs_approval", out
    body = out["draft"]["body"]
    for key in _REQUIRED["/api/v1/reactions"]:
        assert key in body, (key, sorted(body))
    assert body["container"]["container_type"] == "root"
    assert body["materials"] == {"reactants": [{"smiles": "CCO"}]}

    rid = out["request_id"]
    eln_write.grant(rid)
    sent = json.loads(eln_tools.execute("eln_draft",
                                        dict(fields, approval=rid)))
    assert sent.get("ok") is True, sent
    assert sent["status"] == 200, sent


# ---------------------------------------------------------------------------
# 4. The route this server version does not serve is recorded as absent
# ---------------------------------------------------------------------------

def test_a_route_this_server_does_not_serve_is_recorded_as_absent(eln,
                                                                  capture):
    """RED on the base: the 404 counted as a failed shape, so the probe
    exited 1 on a server that is simply newer or older than the route set.

    ``search_api.rb`` declares no ``research_plans`` namespace, so the route
    genuinely is not there; the run must say so rather than call it a
    failure, and must still fail on a shape that DOES fail.
    """
    from delfin.lab import eln_probe

    url, fake = eln
    record = eln_probe.run(_client(url), capture, allow_writes=False)
    row = record["shapes"]["research_plans.search"]
    assert row["status"] == 404, row
    assert row["absent"].startswith("route absent on this server"), row
    assert row["verified"] is False

    # The control: the shapes that ARE served are verified in the same run,
    # so `absent` is not a blanket "every non-200 is fine".
    assert record["shapes"]["collections.list"]["verified"] is True
    assert record["shapes"]["samples.search"]["verified"] is True
    assert not record["shapes"]["samples.search"]["absent"]

    # And a 404 on a route that IS in the route set is still a failure: the
    # tolerance is a list of named absent routes, not "every 404 is fine".
    fake_404 = StrictELN(token=TOKEN)
    fake_404.refuse_path["/api/v1/search/samples"] = {
        "status": 404, "error": "404 Not Found"}
    record = eln_probe.run(_client_of(fake_404), capture,
                           allow_writes=False)
    row = record["shapes"]["samples.search"]
    assert row["status"] == 404, row
    assert row["absent"] == "", row
    assert row["verified"] is False


def _client_of(fake):
    from delfin.lab import eln_api
    return eln_api.Client("http://127.0.0.1:9", lambda name: TOKEN,
                          transport=fake.send)


# ---------------------------------------------------------------------------
# 5. The exit code follows the same rule
# ---------------------------------------------------------------------------

def test_the_probe_exits_zero_when_only_an_absent_route_is_missing(
        eln, capture, monkeypatch, capsys):
    """The CLI's own number, not a helper's return value."""
    from delfin.agent import cli

    url, fake = eln
    monkeypatch.setattr("builtins.input", lambda *a: url)
    code = cli.main(["eln", "probe", "--capture", str(capture)])
    out = capsys.readouterr()
    assert code == 0, out.out + out.err
    assert "route absent on this server" in out.out, out.out

# ---------------------------------------------------------------------------
# 6. A collection id the server answers as a digit string is still that id
# ---------------------------------------------------------------------------

def test_a_collection_id_the_server_gives_as_a_digit_string_scopes_the_search(
        eln, capture):
    """RED on the base, and the mutant of ``_as_id``'s string branch dies here.

    ``collection_api.rb`` answers an id as a number or as a digit string
    depending on the entity (``_as_id``'s own docstring). A read-only probe
    has no probe collection, so it searches the FIRST collection the account
    owns -- read from the ``own`` listing -- and ``search_api.rb`` requires
    ``collection_id`` in the body. Read as a string id it must still be that
    id: a digit string dropped to ``None`` leaves the search body without
    ``collection_id``, the route answers 400, and the shape is unverified.
    """
    from delfin.lab import eln_probe

    url, fake = eln
    fake.own = [{"id": "3", "label": "Synthesis 2026",
                 "permission_level": 10, "is_shared": False,
                 "shared_by_id": None}]
    record = eln_probe.run(_client(url), capture, allow_writes=False)
    row = record["shapes"]["samples.search"]
    assert row["status"] == 200, row
    assert row["verified"] is True, row

    searched = [c for c in fake.calls
                if c["path"] == "/api/v1/search/samples"]
    assert searched, fake.calls
    assert str(searched[0]["body"].get("collection_id")) == "3", \
        searched[0]["body"]
