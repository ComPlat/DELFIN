"""The Chemotion exporter's default transport reaches a remote ELN.

The exporter (``delfin/lab/chemotion.py``) has a transport with two branches:
a loopback target is sent through a proxy-free opener, a remote target through
the module-level ``urllib.request.urlopen``. The only test that sends at all
passes ``transport=`` -- an in-process function -- so neither branch of the
real transport was ever executed, and the remote one could not work:

    with (opener or urllib.request).open(req, timeout=30) as resp:

``opener`` is None for every non-loopback target, so that expression is the
module ``urllib.request``, and the call is ``urllib.request.open(...)``.
``urllib.request`` has ``urlopen`` and no ``open``, so every upload to a real
ELN raised ``AttributeError`` -- which the handlers below (HTTPError, OSError)
do not catch, so it escaped as a crash rather than a ChemotionError.

``delfin/lab/eln_api.py`` had the same line and was fixed on its own branch
(its comment records the defect); this is the same defect in the twin module.

No network here: ``urllib.request.urlopen`` is replaced, the lowest level the
production branch calls.
"""

from __future__ import annotations

import urllib.request

import pytest

from delfin.lab import chemotion


class _Answer:
    """What ``urlopen`` returns: a context manager with status and read()."""

    def __init__(self, status: int = 200, body: bytes = b'{"ok": true}'):
        self.status = status
        self._body = body

    def read(self) -> bytes:
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc) -> None:
        return None


def _body() -> bytes:
    req = chemotion.HttpRequest("POST", "/api/v1/samples", kind="json",
                               data={"name": "S-001", "collection_id": 1})
    return chemotion.json.dumps(req.data).encode("utf-8")


def test_a_remote_target_is_sent_through_urlopen(monkeypatch):
    """A non-loopback URL reaches the module-level urlopen and its answer."""
    called = []

    def fake_urlopen(req, timeout=None):
        called.append((req.get_method(), req.full_url, timeout))
        return _Answer()

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    got = chemotion._urlopen("POST", "https://eln.example.org/api/v1/samples",
                             _body(), {"Content-Type": "application/json"})
    assert got["status"] == 200
    assert got["body"] == '{"ok": true}'
    assert called, "the remote branch did not reach urllib.request.urlopen"
    method, url, timeout = called[0]
    assert method == "POST"
    assert url == "https://eln.example.org/api/v1/samples"
    assert timeout == 30


def test_the_remote_branch_does_not_read_a_missing_module_attribute(monkeypatch):
    """The regression itself: ``urllib.request`` has no ``open``.

    A stand-in is installed on both names, so this fails for the ONE reason
    the defect names -- the remote branch calling the module's ``open`` --
    and not because something else is missing.
    """
    seen = []

    def fake_open(req, timeout=None):                 # the wrong attribute
        seen.append("open")
        return _Answer()

    def fake_urlopen(req, timeout=None):             # the right one
        seen.append("urlopen")
        return _Answer()

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(urllib.request, "open", fake_open, raising=False)
    chemotion._urlopen("POST", "https://eln.example.org/api/v1/samples",
                       _body(), {"Content-Type": "application/json"})
    assert seen == ["urlopen"], (
        "the remote branch must call urllib.request.urlopen, not the "
        f"module attribute `open`; it called {seen}")


def test_a_loopback_target_still_avoids_the_environment_proxy(monkeypatch):
    """The control: the loopback branch passes on the base and on the fix.

    A fake server on this host must not be routed through an ``http_proxy``,
    which is why the opener exists. It uses ``OpenerDirector.open``, the
    method that opener actually has.
    """
    used = []

    class _Opener:
        def open(self, req, timeout=None):
            used.append((req.get_method(), req.full_url))
            return _Answer()

    monkeypatch.setattr(urllib.request, "build_opener",
                        lambda *a, **k: _Opener())
    monkeypatch.setattr(urllib.request, "urlopen",
                        lambda *a, **k: pytest.fail(
                            "a loopback target must not use the proxy-honouring "
                            "default opener"))
    got = chemotion._urlopen("POST", "http://127.0.0.1:5000/api/v1/samples",
                             _body(), {"Content-Type": "application/json"})
    assert got["status"] == 200
    assert used and used[0][1] == "http://127.0.0.1:5000/api/v1/samples"


def test_upload_sends_a_remote_target_with_the_default_transport(monkeypatch):
    """``upload()`` (the product function) reaches the remote branch.

    The existing test passes ``transport=fake_server``, which skips
    ``_urlopen`` entirely; this drives the default one.
    """
    urls = []

    def fake_urlopen(req, timeout=None):
        urls.append(req.full_url)
        return _Answer(body=b'{"id": 1}')

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    model = {
        "element": {"name": "run-42", "body": {"plan": "wf-demo"}},
        "samples": [],
        "attachments": [],
    }
    answers = chemotion.upload(model, "https://eln.example.org",
                               token="chemtoken_test", confirm=True)
    assert answers and answers[0]["status"] == 200
    assert urls, "upload() did not reach the transport"
    assert urls[0] == "https://eln.example.org/api/v1/research_plans"
