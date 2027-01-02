"""A review is sent to the provider that serves the reviewer's model.

``land.kit_chat`` used to post every model id to the KIT gateway. A wave's
reviewers also run on Blablador (``alias-qwen3.8-flash-next``,
``deepseek-v4.1-flash-at-hzdr``), and KIT answers those ids with HTTP 400, so
``swarm wave recall --check`` recorded every case of such a reviewer as
"unusable" and its recall could never be measured.

Two local fake endpoints stand in for KIT and Blablador (no network). Each
lists its own models on ``/v1/models``, answers ``/v1/chat/completions`` for
those and refuses any other id with 400, as the real gateways do. What is
asserted is where each request arrived and with which key:

* a Blablador id reaches the Blablador fake, with the Blablador key;
* a KIT id reaches the KIT fake, with the KIT key, as before;
* an id no provider serves, and an id of a per-token provider, are refused
  with a message that says so, and no chat request reaches either endpoint.
"""
from __future__ import annotations

import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from delfin.agent import credentialed_http
from delfin.agent import model_capabilities as mc
from delfin.agent.swarm import land

_VERDICT = json.dumps({"verdict": "pass", "findings": []})
_KIT_KEY = "kit-fake-key-for-the-test"
_BLA_KEY = "bla-fake-key-for-the-test"


class _Fake:
    """One OpenAI-compatible endpoint serving ``models``; records each request."""

    def __init__(self, models):
        self.models = set(models)
        self.chats: list[dict] = []
        self.listings: list[str] = []
        fake = self

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def _send(self, code, payload):
                body = json.dumps(payload).encode()
                self.send_response(code)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def do_GET(self):
                fake.listings.append(self.headers.get("Authorization", ""))
                if self.path.rstrip("/") == "/v1/models":
                    self._send(200, {"data": [{"id": m, "object": "model"}
                                              for m in sorted(fake.models)]})
                else:
                    self._send(404, {"error": "no such path"})

            def do_POST(self):
                n = int(self.headers.get("Content-Length") or 0)
                req = json.loads(self.rfile.read(n) or b"{}")
                fake.chats.append({"model": req.get("model"), "path": self.path,
                                   "auth": self.headers.get("Authorization", "")})
                if self.path != "/v1/chat/completions" or req.get("model") not in fake.models:
                    self._send(400, {"error": "Unsupported model or no available clients"})
                    return
                self._send(200, {"choices": [{"message": {"content": _VERDICT},
                                              "finish_reason": "stop"}]})

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}/v1"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()

    def close(self):
        self.server.shutdown()
        self.server.server_close()


@pytest.fixture
def endpoints(monkeypatch):
    kit = _Fake({"kit.glm-5.3-flash", "kit.deepseek-v4-flash"})
    bla = _Fake({"alias-qwen3.8-flash-next", "deepseek-v4.1-flash-at-hzdr"})
    for name in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY",
                 "all_proxy", "ALL_PROXY"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1,localhost")
    monkeypatch.setenv("no_proxy", "127.0.0.1,localhost")
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", _KIT_KEY)
    monkeypatch.setenv("BLABLADOR_API_KEY", _BLA_KEY)
    monkeypatch.setattr(land, "REVIEW_KEY_NAME", "KIT_TOOLBOX_API_KEY")
    monkeypatch.setattr(land, "KIT_BASE_URL", kit.url)
    monkeypatch.setattr(mc, "_BLABLADOR_BASE_URL", bla.url)
    # Where a held key may go is the held table's answer (RT-47): the fakes
    # stand in for both endpoints there.
    for provider, fake in (("kit", kit), ("blablador", bla)):
        row = credentialed_http.ENDPOINTS[provider]
        monkeypatch.setitem(credentialed_http.ENDPOINTS, provider, (fake.url, *row[1:]))
    monkeypatch.setattr(mc, "_SERVED_CACHE", {})
    try:
        yield kit, bla
    finally:
        kit.close()
        bla.close()


_MESSAGES = [{"role": "user", "content": "review this"}]


@pytest.mark.parametrize("model", ["alias-qwen3.8-flash-next",
                                   "deepseek-v4.1-flash-at-hzdr"])
def test_a_blablador_id_reaches_blablador_with_its_own_key(endpoints, model):
    kit, bla = endpoints
    reply = land.kit_chat(model, _MESSAGES)
    assert json.loads(reply)["verdict"] == "pass"
    assert [c["model"] for c in bla.chats] == [model]
    assert bla.chats[0]["auth"] == "Bearer " + _BLA_KEY
    assert kit.chats == [], "a Blablador id was also posted to KIT"
    # The KIT key never travels to Blablador, nor the Blablador key to KIT.
    assert all(_KIT_KEY not in a for a in bla.listings + [c["auth"] for c in bla.chats])
    assert all(_BLA_KEY not in a for a in kit.listings)


def test_a_kit_id_reaches_kit_as_before(endpoints):
    kit, bla = endpoints
    land.kit_chat("kit.glm-5.3-flash", _MESSAGES)
    assert [c["model"] for c in kit.chats] == ["kit.glm-5.3-flash"]
    assert kit.chats[0]["path"] == "/v1/chat/completions"
    assert kit.chats[0]["auth"] == "Bearer " + _KIT_KEY
    # A ``kit.`` id is named by its form: no listing is read to place it.
    assert bla.chats == [] and bla.listings == [] and kit.listings == []


def test_an_id_no_provider_serves_is_refused_and_sent_nowhere(endpoints):
    kit, bla = endpoints
    with pytest.raises(RuntimeError, match="no provider is known to serve"):
        land.kit_chat("made-up-reviewer-7b", _MESSAGES)
    assert kit.chats == [] and bla.chats == []


def test_a_per_token_provider_is_refused_and_sent_nowhere(endpoints):
    kit, bla = endpoints
    with pytest.raises(RuntimeError, match="bills per token"):
        land.kit_chat("gpt-5.1", _MESSAGES)
    assert kit.chats == [] and bla.chats == []


def test_the_review_of_a_blablador_reviewer_is_answered_not_unusable(endpoints):
    kit, bla = endpoints
    diff = ("diff --git a/x.py b/x.py\n--- a/x.py\n+++ b/x.py\n"
            "@@ -1 +1 @@\n-a = 1\n+a = 2\n")
    got = land.review_diff("alias-qwen3.8-flash-next", diff, "change a", attempts=1)
    assert got["verdict"] == "pass", got
    assert [c["model"] for c in bla.chats] == ["alias-qwen3.8-flash-next"]
    assert kit.chats == []
