"""The ELN token and address are checked before a request leaves.

* A stored token with a trailing newline made ``http.client`` raise a
  ``ValueError`` that quoted the whole ``Authorization`` header; the tool
  layer handed that text to the model. The value is now stripped, one with
  whitespace or control characters inside is refused by its NAME, and a
  transport error is reported by its type only.
* ``is_loopback`` took any host name starting with ``127.`` for this
  machine, so ``http://127.0.0.1.remote.invalid`` passed as plain http.
* The address in the environment or the settings was used as it stood:
  plain http to another machine, or a user name in it, were sent to.
* A path segment could carry ``%2f``, ``;`` or ``#`` through the route gate.

No network: every transport here fails before it connects or is a fake.
"""
from __future__ import annotations

import pytest

from delfin.lab import eln_api, eln_routes, eln_tools

SECRET = "chemtoken_NOTAREALVALUE0123"


class _Perms:
    mode = "default"
    agent_role = ""
    confirm_callback = None


@pytest.mark.parametrize("stored", [SECRET + "\n", SECRET + "\r\n",
                                    "  " + SECRET + "\n"])
def test_a_token_with_a_line_end_is_used_without_it(stored):
    seen = []

    def transport(method, url, body, headers, timeout, **kw):
        seen.append(headers["Authorization"])
        return 200, {}, b"{}"

    client = eln_api.Client("http://127.0.0.1:9", lambda n: stored,
                            transport=transport)
    client.collections()
    assert seen == [f"Bearer {SECRET}"]


@pytest.mark.parametrize("stored", ["chem token", "chem\ntoken", "a\x00b"])
def test_a_token_with_inner_whitespace_is_refused_by_its_name(stored):
    client = eln_api.Client("http://127.0.0.1:9", lambda n: stored,
                            transport=lambda *a, **k: (200, {}, b"{}"))
    with pytest.raises(eln_api.ClientError) as exc:
        client.collections()
    assert eln_api.TOKEN_NAME in str(exc.value)
    assert stored not in str(exc.value)


def test_a_transport_value_error_names_no_header(monkeypatch):
    import urllib.request

    class _Opener:
        def open(self, req, timeout=None):
            raise ValueError(f"Invalid header value {req.headers!r}")

    monkeypatch.setattr(urllib.request, "build_opener",
                        lambda *a, **k: _Opener())
    with pytest.raises(eln_api.ClientError) as exc:
        eln_api._urlopen_send("GET", "http://127.0.0.1:9/api/v1/collections",
                              None, {"Authorization": f"Bearer {SECRET}"}, 1)
    assert SECRET not in str(exc.value)
    assert "ValueError" in str(exc.value)


def test_the_tool_answer_never_carries_the_token(monkeypatch):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, "http://127.0.0.1:9")
    monkeypatch.setattr(eln_tools, "_credential", lambda n: SECRET + "\nX-Other: 1")
    out = eln_tools.execute("eln_find", {"element": "collections"}, _Perms())
    assert SECRET not in str(out)


@pytest.mark.parametrize("url", ["http://127.0.0.1.remote.invalid",
                                 "http://127.remote.invalid:8080",
                                 "http://localhost.remote.invalid"])
def test_a_name_that_starts_like_loopback_is_not_loopback(url):
    assert not eln_api.is_loopback(url)
    with pytest.raises(ValueError):
        eln_tools.normalize_base_url(url)


@pytest.mark.parametrize("url", ["http://127.0.0.1:8080", "http://127.0.0.2",
                                 "http://localhost:3000", "http://[::1]:80"])
def test_this_machine_is_still_loopback(url):
    assert eln_api.is_loopback(url)


@pytest.mark.parametrize("url", ["http://eln.remote.invalid",
                                 "https://user:pw@eln.remote.invalid",
                                 "ftp://eln.remote.invalid",
                                 "http://127.0.0.1.remote.invalid"])
def test_an_unsafe_configured_address_is_never_sent_to(monkeypatch, url):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, url)
    sent = []
    assert eln_tools.base_url() == ""
    with pytest.raises(eln_api.ClientError) as exc:
        eln_tools._client(transport=lambda *a, **k: sent.append(a))
    assert "pw" not in str(exc.value)
    assert sent == []


def test_a_safe_configured_address_is_kept(monkeypatch):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, "https://eln.remote.invalid/")
    assert eln_tools.base_url() == "https://eln.remote.invalid"


@pytest.mark.parametrize("path", ["/api/v1/search/x%2f..%2fy",
                                  "/api/v1/search/x;y", "/api/v1/search/x#y",
                                  "/api/v1/search/x y",
                                  "/api/v1/search/x\r\ny"])
def test_a_smuggled_path_segment_is_refused(path):
    assert not eln_routes.decide_route("POST", path, {}).allowed


def test_a_plain_search_segment_still_passes():
    assert eln_routes.decide_route("POST", "/api/v1/search/samples",
                                   {}).allowed
