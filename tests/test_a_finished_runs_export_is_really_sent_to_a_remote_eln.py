"""The export a finished run leaves is really SENT, through a person's command.

Measured 2026-12-04 (package x3). ``delfin/lab/chemotion.py::_urlopen`` sent
every non-loopback request through ``(opener or urllib.request).open`` --
``urllib.request`` is a MODULE and has no ``open``, so the first request to a
real Chemotion instance raised ``AttributeError`` before a byte left the
machine. It survived because both existing tests pass ``transport=fake`` into
``upload()``, which returns at line 689 before ``_urlopen`` is reached: the
transport was never executed by any test (coverage: lines 691-704 and 710-726
missing over the whole lab suite), exactly the shape that kept the ELN client
unreachable while its tests were green.

``upload()`` had no product caller either -- ``record.py`` writes the import
zip and never sends it, and nothing in ``delfin/`` called ``upload()`` -- so
the repair alone would have restored a function nobody runs. The run is now
sent by a person's command, ``delfin-agent eln upload RUN_ID --confirm``.

These tests drive that command: ``cli.main([...])``, the dispatch a person's
shell reaches, with only ``urllib.request.urlopen`` replaced -- the lowest
stub there is, so the production body between the command and the socket runs.
Nothing here starts a server or opens a socket.
"""

from __future__ import annotations

import io
import json

import pytest


#: A finished run's import model, as ``record.write`` leaves it beside the zip
#: (``chemotion_import.json``). Two samples and two attachments, so the
#: sequence has a research plan, samples, chunked uploads and the attach step.
MODEL = {
    "format": "delfin.lab.chemotion-import/1",
    "element": {"name": "Automated run run-42", "body": "plan body"},
    "samples": [
        {"name": "S-001", "external_label": "vial-7", "container": {"id": "c1"}},
        {"name": "S-002", "external_label": "vial-8", "container": {"id": "c2"}},
    ],
    "attachments": [{"filename": "record.json", "text": "{}"}],
    "provenance": {"record_sha256": "deadbeef"},
    "fair": {"identifier": "delfin-lab-run:kit-lab-a:run-42"},
    "unverified": [],
}

#: A remote ELN. The point of the defect: the loopback branch worked and this
#: one raised, so every test's fake server hid it.
REMOTE_URL = "https://eln.example.org"


class _Answer(io.BytesIO):
    """What ``urlopen`` yields: readable, with a status and headers."""

    def __init__(self, body: bytes = b'{"ok": true}', status: int = 200):
        super().__init__(body)
        self.status = status
        self.code = status
        self.headers = {"Content-Type": "application/json"}
        self._body = body

    def read(self, *a):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


@pytest.fixture
def person(tmp_path, monkeypatch):
    """A person's own lab store, a remote ELN address and a stored token."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", REMOTE_URL)
    # ``upload`` is a person's action: the marker an agent session sets must
    # be absent, or the command refuses before it reaches the transport.
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import credentials
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    return tmp_path


def _lay_a_finished_run(run_id: str = "run-42") -> None:
    """The import twin ``record.write`` leaves next to the zip."""
    from delfin.lab.workflow import run_dir

    (run_dir(run_id) / "chemotion_import.json").write_text(
        json.dumps(MODEL, indent=1), encoding="utf-8")


def _stub_urlopen(monkeypatch, seen: list, *, status: int = 200):
    """Replace ONLY ``urllib.request.urlopen``; return the recorder.

    The production body of ``_urlopen`` still runs (Request building, header
    assembly, the loopback test, the response handling). ``seen`` collects
    what actually went on the wire: method, URL, body bytes and headers.
    """
    import urllib.request

    def _urlopen(req, timeout=None):
        seen.append({
            "method": req.get_method(),
            "url": req.get_full_url(),
            "body": req.data,
            "headers": dict(req.headers),
            "timeout": timeout,
        })
        return _Answer(status=status)

    monkeypatch.setattr(urllib.request, "urlopen", _urlopen)


def test_the_exporters_transport_reaches_a_remote_server(person, monkeypatch):
    """The defect itself, at the function that existed on the base.

    ``upload()`` is the production exporter; this passes NO ``transport=``, so
    the real body runs and only ``urllib.request.urlopen`` is replaced. On the
    base the same call raised ``AttributeError: module 'urllib.request' has no
    attribute 'open'`` -- before this test's stub was reached -- because the
    remote branch named the module instead of its opener.
    """
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.lab import chemotion

    responses = chemotion.upload(MODEL, REMOTE_URL, token="chemtoken_secret_XYZ",
                                 collection_id=7, confirm=True)

    assert seen, "upload() returned without sending a request"
    assert len(responses) == len(seen)
    assert all(r["status"] == 200 for r in responses)
    assert [r["url"].split(REMOTE_URL, 1)[1] for r in seen][0] == \
        "/api/v1/research_plans"


def test_the_loopback_branch_is_unchanged(person, monkeypatch):
    """The other half: a loopback target still goes through the proxy-free
    opener, so the fix did not swap one branch for the other.

    This one passes on the base as well -- it is the control that shows the
    suite's fakes were exercising only this branch.
    """
    import urllib.request

    used = []
    real_build = urllib.request.build_opener

    class _Opener:
        def open(self, req, timeout=None):
            used.append(req.get_full_url())
            raise AssertionError("stop: the opener was chosen")

    def _build(*handlers):
        used.append(("proxy-free opener", len(handlers)))
        return _Opener()

    monkeypatch.setattr(urllib.request, "build_opener", _build)
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.lab import chemotion

    with pytest.raises(AssertionError, match="the opener was chosen"):
        chemotion._urlopen("GET", "http://127.0.0.1:5000/api/v1/x", b"", {})

    assert used and used[0][1] == 1, used      # ProxyHandler({}) only
    assert seen == [], "a loopback target was sent through urlopen"
    monkeypatch.setattr(urllib.request, "build_opener", real_build)


def test_a_persons_upload_command_sends_the_run_to_a_remote_eln(person, monkeypatch):
    """RED on the base: ``AttributeError: module 'urllib.request' has no
    attribute 'open'``, raised before ``urlopen`` was ever called."""
    _lay_a_finished_run()
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.agent import cli

    code = cli.main(["eln", "upload", "run-42", "--collection", "7",
                     "--confirm"])

    assert code == 0
    assert seen, "the command answered 0 without sending anything"
    # Everything went to the address the person configured, over the wire.
    assert all(r["url"].startswith(REMOTE_URL + "/api/v1/") for r in seen), \
        [r["url"] for r in seen]
    # The whole request sequence went out, in order, and each element of it
    # is named: a run is not "sent" by one request that happened to succeed.
    paths = [r["url"].split(REMOTE_URL, 1)[1] for r in seen]
    assert paths[0] == "/api/v1/research_plans"
    assert "/api/v1/samples" in paths
    assert "/api/v1/attachments/upload_chunk" in paths
    assert "/api/v1/attachments/upload_chunk_complete" in paths
    assert paths[-1] == "/api/v1/attachments"
    # POSTs with a bearer token: the credential travels in the header.
    assert {r["method"] for r in seen} == {"POST"}
    assert all(r["headers"].get("Authorization") == "Bearer chemtoken_secret_XYZ"
               for r in seen)
    # The collection the person named is in the create bodies, not a default.
    creates = [r for r in seen if r["url"].endswith(("/research_plans", "/samples"))]
    assert creates, paths
    for r in creates:
        assert json.loads(r["body"])["collection_id"] == 7


def test_the_upload_refuses_without_confirm_and_sends_nothing(person, monkeypatch):
    """The control: the same command without ``--confirm`` sends no byte.

    A test that only shows the sending case cannot tell "the command sends"
    from "the command always sends"; this pins the refusal, and the pair is
    what makes the first test mean something.
    """
    _lay_a_finished_run()
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.agent import cli

    code = cli.main(["eln", "upload", "run-42"])

    assert code == 1
    assert seen == [], f"a refused upload still sent {len(seen)} request(s)"


def test_the_upload_refuses_for_an_agent_session(person, monkeypatch):
    """A process an agent started cannot send the run at all."""
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "4242")
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    _lay_a_finished_run()
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.agent import cli

    with pytest.raises(SystemExit) as stop:
        cli.main(["eln", "upload", "run-42", "--confirm"])

    assert stop.value.code == 3
    assert seen == [], "an agent session's upload reached the transport"


def test_the_upload_refuses_a_run_that_left_no_import(person, monkeypatch):
    """No import twin on disk: refused by name, not a traceback."""
    seen: list = []
    _stub_urlopen(monkeypatch, seen)

    from delfin.agent import cli

    code = cli.main(["eln", "upload", "no-such-run", "--confirm"])

    assert code == 1
    assert seen == [], "a run with no import still sent a request"
