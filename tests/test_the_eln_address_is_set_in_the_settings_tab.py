"""The ELN a person's agent uses is chosen in Settings, for any Chemotion instance.

Before this, the address (``lab.eln.base_url``) could only be written into a
JSON file by hand and the token (``CHEMOTION_API_TOKEN``) only stored from a
terminal, and a missing token pointed at a command that does not exist.
"""
from __future__ import annotations

import json

import pytest

from delfin.lab import eln_api, eln_tools


# -- the address a person pastes ---------------------------------------------

@pytest.mark.parametrize("typed, stored", [
    ("https://dolphin-playground.eln.chemotion.scc.kit.edu/home",
     "https://dolphin-playground.eln.chemotion.scc.kit.edu"),
    ("https://eln.example.org/", "https://eln.example.org"),
    ("eln.example.org/mydb", "https://eln.example.org"),
    ("HTTPS://ELN.Example.org:8443/home/", "https://eln.example.org:8443"),
    ("https://example.org/chemotion/home", "https://example.org/chemotion"),
    ("http://localhost:3000/home", "http://localhost:3000"),
    ("https://eln.example.org/home?x=1#top", "https://eln.example.org"),
    ("", ""),
    ("   ", ""),
])
def test_a_browser_address_becomes_the_api_address(typed, stored):
    assert eln_tools.normalize_base_url(typed) == stored


@pytest.mark.parametrize("typed", [
    "http://eln.example.org",              # token readable on the network
    "ftp://eln.example.org",
    "https://",
    "https://user:secret@eln.example.org",  # a credential in the address
    "https://eln.example.org:notaport",
])
def test_an_address_that_cannot_be_the_eln_is_refused(typed):
    with pytest.raises(ValueError):
        eln_tools.normalize_base_url(typed)


def test_a_refused_address_never_echoes_a_password():
    with pytest.raises(ValueError) as err:
        eln_tools.normalize_base_url("https://user:hunter2@eln.example.org")
    assert "hunter2" not in str(err.value)


# -- stored in the person's settings ------------------------------------------

def test_the_address_is_saved_where_base_url_reads_it(tmp_path, monkeypatch):
    from delfin.user_settings import load_settings
    monkeypatch.delenv(eln_tools.BASE_URL_ENV, raising=False)
    path = tmp_path / ".delfin_settings.json"
    path.write_text(json.dumps({"agent": {"provider": "kit"}}), encoding="utf-8")

    got = eln_tools.save_base_url("https://eln.example.org/home", path)

    assert got == "https://eln.example.org"
    payload = load_settings(path)
    assert payload["lab"]["eln"]["base_url"] == "https://eln.example.org"
    assert payload["agent"]["provider"] == "kit"          # nothing else lost


def test_a_refused_address_leaves_the_settings_unchanged(tmp_path, monkeypatch):
    monkeypatch.delenv(eln_tools.BASE_URL_ENV, raising=False)
    path = tmp_path / ".delfin_settings.json"
    eln_tools.save_base_url("https://good.example.org", path)
    before = path.read_text(encoding="utf-8")

    with pytest.raises(ValueError):
        eln_tools.save_base_url("http://plain.example.org", path)

    assert path.read_text(encoding="utf-8") == before


# -- the connection test --------------------------------------------------------

class _FakeEln:
    def __init__(self):
        self.calls = []

    def send(self, method, url, body, headers, timeout):
        self.calls.append((method, url, dict(headers or {})))
        payload = {"own": [{"id": 2, "label": "All"},
                           {"id": 5, "label": "Synthesis"}],
                   "shared_with_me": []}
        return 200, {}, json.dumps(payload).encode()


def test_the_connection_test_reads_the_collections_and_writes_nothing(monkeypatch):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, "https://eln.example.org")
    monkeypatch.setattr(eln_tools, "_credential",
                        lambda name: "tok-123" if name == eln_api.TOKEN_NAME else "")
    fake = _FakeEln()

    got = eln_tools.check_connection(transport=fake.send)

    assert got["ok"] is True
    assert got["collections"] == ["All", "Synthesis"]
    assert [c[0] for c in fake.calls] == ["GET"]
    assert fake.calls[0][1].endswith("/api/v1/collections")
    assert "tok-123" not in json.dumps(got)


def test_without_a_token_nothing_is_sent_and_the_name_is_said(monkeypatch):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, "https://eln.example.org")
    monkeypatch.setattr(eln_tools, "_credential", lambda name: "")
    fake = _FakeEln()

    got = eln_tools.check_connection(transport=fake.send)

    assert got["ok"] is False and got["token"] is False
    assert eln_api.TOKEN_NAME in got["error"]
    assert fake.calls == []


def test_without_an_address_nothing_is_sent(monkeypatch):
    monkeypatch.delenv(eln_tools.BASE_URL_ENV, raising=False)
    monkeypatch.setattr(eln_tools, "base_url", lambda: "")
    fake = _FakeEln()

    got = eln_tools.check_connection(transport=fake.send)

    assert got["ok"] is False and "address" in got["error"]
    assert fake.calls == []


def test_a_missing_token_points_at_a_command_that_exists():
    client = eln_api.Client("https://eln.example.org", lambda name: "")
    with pytest.raises(eln_api.ClientError) as err:
        client.token()
    assert "delfin-agent credentials set" in str(err.value)
    assert "key set`" not in str(err.value)


# -- the dashboard ------------------------------------------------------------------

def test_the_settings_tab_has_the_section_and_stores_the_token_like_any_key():
    from pathlib import Path
    src = Path(__file__).resolve().parents[1].joinpath(
        "delfin", "dashboard", "tab_settings.py").read_text(encoding="utf-8")
    assert "'Electronic Lab Notebook (Chemotion)'" in src
    assert "_optional_section('eln_access'" in src
    assert "'CHEMOTION_API_TOKEN'" in src


def test_the_section_saves_a_good_address_and_refuses_a_bad_one(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import eln_access
    monkeypatch.delenv(eln_tools.BASE_URL_ENV, raising=False)
    stored = {}

    def fake_save(text, settings_path=None):
        url = eln_tools.normalize_base_url(text)
        stored["url"] = url
        return url

    monkeypatch.setattr(eln_tools, "save_base_url", fake_save)
    monkeypatch.setattr(eln_tools, "base_url", lambda: stored.get("url", ""))
    monkeypatch.setattr(eln_tools, "token_present", lambda: False)

    box = eln_access.build()
    address = box.children[1]
    save = box.children[2].children[0]
    status = box.children[3]

    address.value = "https://eln.example.org/home"
    save.click()
    assert stored["url"] == "https://eln.example.org"
    assert address.value == "https://eln.example.org"
    assert "saved" in status.value

    address.value = "http://plain.example.org"
    save.click()
    assert stored["url"] == "https://eln.example.org"
    assert "not saved" in status.value
