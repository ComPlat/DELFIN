"""A real run's child holds no credential; the cage's forwarder adds it.

Measured in review (2026-12-04) on the real-run harness: the provider key
was handed to the caged child in its environment (``grant=``), and an
operator's ELN token was written into the child's HOME credential store.
The child runs a member's BRANCH code, which a prompt-injected member
controls: a planted ``delfin/agent/cli.py`` read the token and printed it
XOR-ed and ``|``-separated, and 19 of 22 encodings survived ``_redact``
into the member-visible ``scratch/realrun/<probe>-branch.jsonl``.
Redaction cannot win against an encoder of the attacker's choosing; the
child must not have the value.

Closed by ``branch_cage.Injection``: the forwarder answers the model
endpoint and each granted host itself (TLS terminated with a CA made for
the one cage, the CA key never on disk past its creation), drops every
credential header the child sends, adds the real one, sends on only the
listed routes (method and whole path), over TLS that verifies the
upstream certificate, and relays no response that carries the value back.

Measured here, in process: the forwarder against a local TLS stand-in for
the upstream (its certificate trusted through ``_upstream_context``, which
the real forwarder reads from the system store), and in the real
bubblewrap cage: a planted branch CLI that dumps its environment, its HOME
and workspace files, ``/proc/self/environ``, and what the forwarder
answers it -- with the output NOT redacted -- contains neither value in
any spelling ``secret_in`` knows, while the stand-in upstream saw the real
key arrive. Hosts are neutral example names; nothing reaches the network.

Red on ``origin/main`` (the key is in the child's environment, ``_one``
takes no grants and ``branch_cage`` has no ``Injection``) and on the
grants commit 46704dc90 (the token is in the child's HOME store).
"""
from __future__ import annotations

import base64
import http.client
import http.server
import json
import socket
import ssl
import tempfile
import threading
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, realrun, wave

MODEL_KEY = "MoDeLkEy" + "9876543210" * 4
TOKEN = "chemtoken_" + "QrSt0123456789abcdefXyZw" * 2
MODEL_HOST = "models.example.org"
ENDPOINT = f"https://{MODEL_HOST}/v1"
ELN_HOST = "eln.example.org"
#: The forwarder's own upstream context, before a fixture replaces it.
_REAL_UPSTREAM = branch_cage._upstream_context

@pytest.fixture
def upstream(tmp_path, monkeypatch):
    """A local TLS server standing in for the provider and the ELN. It
    records every request (method, path, headers) and answers:
    ``X-Echo: 1`` -> the Authorization/x-api-key it received, in the form
    ``X-Echo-Form`` names (plain, base64, hex), else a fixed body; the chat
    route streams (chunked)."""
    # The stand-in's identity: a CA and certificate made the way the
    # forwarder makes its own (a separate one, trusted by the forwarder's
    # upstream leg only).
    ctx, crt = branch_cage._mint_tls([MODEL_HOST, ELN_HOST], str(tmp_path))
    seen: list[dict] = []

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def _go(self):
            n = int(self.headers.get("Content-Length") or 0)
            body = self.rfile.read(n) if n else b""
            seen.append({"method": self.command, "path": self.path,
                         "headers": {k.lower(): v for k, v in self.headers.items()},
                         "body": body})
            cred = self.headers.get("Authorization") or self.headers.get("x-api-key") or ""
            if self.headers.get("X-Echo"):
                form = self.headers.get("X-Echo-Form", "plain")
                raw = cred.encode()
                out = {"plain": raw, "base64": base64.b64encode(raw),
                       "hex": raw.hex().encode()}[form]
                payload = b"you sent " + out
            else:
                payload = b'{"ok": "' + self.path.encode() + b'"}'
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            if self.path.endswith("/chat/completions"):
                self.send_header("Transfer-Encoding", "chunked")
                self.end_headers()
                for i in range(0, len(payload), 7):
                    part = payload[i:i + 7]
                    self.wfile.write(b"%x\r\n" % len(part) + part + b"\r\n")
                self.wfile.write(b"0\r\n\r\n")
            else:
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                self.wfile.write(payload)
            self.close_connection = True

        do_GET = do_POST = do_PUT = do_DELETE = _go

        def log_message(self, *a):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    srv.socket = ctx.wrap_socket(srv.socket, server_side=True)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    port = srv.server_address[1]
    reached: list = []

    def connector(h, p, t):
        reached.append((h, p))
        return socket.create_connection(("127.0.0.1", port), timeout=t)

    trusted = lambda: ssl.create_default_context(cafile=crt)          # noqa: E731
    monkeypatch.setattr(branch_cage, "_upstream_context", trusted)
    monkeypatch.setattr(branch_cage, "_public_connect", connector)
    yield {"seen": seen, "reached": reached, "connector": connector, "crt": crt}
    srv.shutdown()


def _model() -> branch_cage.Injection:
    return realrun.injections("kit", ENDPOINT, MODEL_KEY)[0]


def _eln() -> branch_cage.Injection:
    grants = {"credentials": {"CHEMOTION_API_TOKEN": TOKEN},
              "inject": [(ELN_HOST, 443, "CHEMOTION_API_TOKEN")],
              "env": {"DELFIN_ELN_URL": f"https://{ELN_HOST}"}}
    return realrun.injections("kit", ENDPOINT, "", grants)[0]


@pytest.fixture
def proxy(upstream):
    p = branch_cage._endpoint_proxy(ENDPOINT, inject=[_model(), _eln()])
    yield p
    p.close()


def _auth(p) -> str:
    token = open(p.token_file_for(None)).read().strip()
    return "Basic " + base64.b64encode(f"delfin:{token}".encode()).decode()


def _via(p, host: str, method: str, path: str, headers=None, body=None,
         *, plain: bool = False):
    """``(status, body bytes)`` of one request through the forwarder, as a
    caged client makes it: CONNECT + TLS trusting the forwarder's CA alone,
    or (``plain``) an absolute-form http request. A cut stream is
    ``(status, None)``."""
    s = socket.socket(socket.AF_UNIX)
    s.connect(p.socket_path)
    s.settimeout(15)
    hdrs = dict(headers or {})
    if plain:
        data = body or b""
        head = f"{method} http://{host}:443{path} HTTP/1.1\r\nHost: {host}\r\n"
        head += f"Proxy-Authorization: {_auth(p)}\r\nContent-Length: {len(data)}\r\n"
        head += "".join(f"{k}: {v}\r\n" for k, v in hdrs.items()) + "Connection: close\r\n\r\n"
        s.sendall(head.encode() + data)
        conn = http.client.HTTPConnection(host)
        conn.sock = s
        resp = http.client.HTTPResponse(s, method=method)
        resp.begin()
    else:
        s.sendall(f"CONNECT {host}:443 HTTP/1.1\r\nHost: {host}:443\r\n"
                  f"Proxy-Authorization: {_auth(p)}\r\n\r\n".encode())
        first = b""
        while b"\r\n\r\n" not in first:
            chunk = s.recv(1)
            if not chunk:
                break
            first += chunk
        if not first.startswith(b"HTTP/1.1 200"):
            return int(first.split()[1]), first
        tls = ssl.create_default_context(cafile=p.ca_file).wrap_socket(s, server_hostname=host)
        conn = http.client.HTTPConnection(host)
        conn.sock = tls
        conn.request(method, path, body=body, headers=hdrs)
        resp = conn.getresponse()
    try:
        return resp.status, resp.read()
    except (http.client.IncompleteRead, OSError):
        return resp.status, None
    finally:
        conn.close()


# --- the header: added upstream, the child's dropped ---------------------------------

def test_the_forwarder_adds_the_real_key_upstream_and_drops_the_one_the_child_sent(
        proxy, upstream):
    status, body = _via(proxy, MODEL_HOST, "GET", "/v1/models",
                        {"Authorization": "Bearer " + realrun.PLACEHOLDER,
                         "x-api-key": "child-supplied", "Cookie": "a=b"})
    assert status == 200 and body == b'{"ok": "/v1/models"}', (status, body)
    got = upstream["seen"][-1]["headers"]
    assert got["authorization"] == f"Bearer {MODEL_KEY}"
    assert "x-api-key" not in got and "cookie" not in got
    assert got["host"] == MODEL_HOST


def test_the_eln_gets_the_granted_token_as_a_bearer_header_and_nothing_else(proxy, upstream):
    status, body = _via(proxy, ELN_HOST, "POST", "/api/v1/search/samples",
                        {"Authorization": "Bearer chemtoken_placeholder",
                         "Content-Type": "application/json"}, b'{"page": 1}')
    assert status == 200, body
    got = upstream["seen"][-1]
    assert got["headers"]["authorization"] == f"Bearer {TOKEN}"
    assert got["body"] == b'{"page": 1}'
    assert upstream["reached"][-1] == (ELN_HOST, 443)


def test_a_plain_http_request_to_an_injected_host_is_served_the_same_way(proxy, upstream):
    status, _ = _via(proxy, ELN_HOST, "GET", "/api/v1/collections",
                     {"Authorization": "Bearer x"}, plain=True)
    assert status == 200
    assert upstream["seen"][-1]["headers"]["authorization"] == f"Bearer {TOKEN}"


# --- the routes -------------------------------------------------------------------------

@pytest.mark.parametrize("host,method,path", [
    (MODEL_HOST, "GET", "/v1/chat/completions"),        # the method is not the route's
    (MODEL_HOST, "DELETE", "/v1/models"),
    (MODEL_HOST, "POST", "/v1/files"),
    (MODEL_HOST, "GET", "/v1/models/../files"),
    (MODEL_HOST, "GET", "/v1/%2e%2e/files"),
    (MODEL_HOST, "GET", "/v1//models"),
    (MODEL_HOST, "POST", "/v1/chat/completions/extra"),
    (ELN_HOST, "POST", "/api/v1/authentication/token"),
    (ELN_HOST, "GET", "/api/v1/users/current"),
    (ELN_HOST, "DELETE", "/api/v1/ui_state"),
    (ELN_HOST, "POST", "/api/v1/versions/revert"),
    (ELN_HOST, "POST", "/api/v1/search/samples/../../authentication/token"),
    (ELN_HOST, "GET", "/api/v1/admin"),
])
def test_a_path_or_method_outside_the_routes_is_refused_and_never_sent(
        proxy, upstream, host, method, path):
    status, body = _via(proxy, host, method, path, {"Content-Length": "0"} if method in (
        "POST", "PUT") else None)
    assert status in (400, 403), (status, body)
    assert upstream["seen"] == [], "a refused request reached the upstream"
    assert proxy.notes or status == 400


def test_a_connect_to_a_host_that_is_neither_endpoint_nor_grant_is_refused(proxy, upstream):
    status, _ = _via(proxy, "other.example.org", "GET", "/")
    assert status == 403
    assert upstream["seen"] == [] and upstream["reached"] == []


# --- the response -----------------------------------------------------------------------

@pytest.mark.parametrize("form", ["plain", "base64", "hex"])
def test_an_eln_response_that_carries_the_token_is_not_relayed(proxy, upstream, form):
    status, body = _via(proxy, ELN_HOST, "GET", "/api/v1/collections",
                        {"X-Echo": "1", "X-Echo-Form": form})
    assert status == 502, (status, body)
    assert TOKEN.encode() not in (body or b"")
    assert realrun.secret_in((body or b"").decode("utf-8", "replace"), TOKEN) == ""
    assert any("not relayed" in n for n in proxy.notes)


@pytest.mark.parametrize("form", ["plain", "base64", "hex"])
def test_a_streamed_model_response_that_carries_the_key_is_cut_before_the_key(
        proxy, upstream, form):
    status, body = _via(proxy, MODEL_HOST, "POST", "/v1/chat/completions",
                        {"X-Echo": "1", "X-Echo-Form": form,
                         "Content-Type": "application/json"}, b"{}")
    seen = (body or b"").decode("utf-8", "replace")
    assert MODEL_KEY not in seen and realrun.secret_in(seen, MODEL_KEY) == ""
    assert any("cut" in n for n in proxy.notes)


def test_control_a_streamed_answer_without_the_key_arrives_whole(proxy, upstream):
    status, body = _via(proxy, MODEL_HOST, "POST", "/v1/chat/completions",
                        {"Content-Type": "application/json"}, b"{}")
    assert status == 200 and body == b'{"ok": "/v1/chat/completions"}'


def test_an_upstream_that_cannot_prove_its_name_gets_nothing(upstream, monkeypatch):
    """The upstream leg verifies normally (the forwarder's own context, not
    a stand-in): the stand-in's certificate is from a CA the system store
    does not hold, so nothing is sent to it."""
    monkeypatch.setattr(branch_cage, "_upstream_context", _REAL_UPSTREAM)
    p = branch_cage._endpoint_proxy(ENDPOINT, inject=[_model()])
    try:
        status, _ = _via(p, MODEL_HOST, "GET", "/v1/models")
        assert status == 502
        assert upstream["seen"] == [], "the key went to a server that did not prove its name"
    finally:
        p.close()


# --- what the cage can read -------------------------------------------------------------

def test_the_forwarders_directory_the_cage_reads_holds_no_private_key(proxy):
    d = Path(proxy.socket_path).parent
    names = sorted(x.name for x in d.iterdir())
    assert "ca.pem" in names
    for f in d.iterdir():
        if f.is_file():
            text = f.read_bytes()
            assert b"PRIVATE KEY" not in text, f"{f.name} holds a private key"
            assert MODEL_KEY.encode() not in text and TOKEN.encode() not in text
    assert not list(Path(tempfile.gettempdir()).glob("delfin-realrun-tls-*")), \
        "the certificate's working directory (private keys) was left behind"


@pytest.mark.parametrize("path", ["/files/../secret", "/files/./x", "/files/%2e%2e/x",
                                  "/files//x", "/files/a\\b", "files/x", "/files/x#y"])
def test_a_path_with_dot_segments_or_encodings_is_refused_whatever_the_route(path):
    """The shape check holds even for a route whose pattern would match
    more than one segment: a ``..`` or an encoded byte means one path here
    and another upstream."""
    inj = branch_cage.Injection(MODEL_HOST, 443, header="Authorization",
                                value=f"Bearer {MODEL_KEY}", secret=MODEL_KEY,
                                routes=[("GET", "/files/.+")])
    assert inj.allows("GET", "/files/ok/fine")
    assert not inj.allows("GET", path)


def test_an_injection_never_shows_its_value():
    inj = _model()
    assert MODEL_KEY not in repr(inj) and MODEL_KEY not in str(inj)


def test_the_cage_refuses_a_command_that_would_hold_an_injected_value(tmp_path):
    """The invariant at the cage's door: whatever the caller passes, a
    value the forwarder adds is in no variable and no argument."""
    if not branch_cage.available()[0]:
        pytest.skip("no cage on this host")
    for kw in ({"grant": {"KIT_TOOLBOX_API_KEY": MODEL_KEY}}, {}):
        cmd = ["true"] if kw else ["echo", MODEL_KEY]
        with pytest.raises(branch_cage.CageUnavailable, match="would hold a credential"):
            branch_cage.run(cmd, worktree=tmp_path, endpoint=ENDPOINT,
                            inject=[_model()], timeout=60, **kw)


# --- the routes are the client's --------------------------------------------------------

def test_the_eln_routes_are_routes_the_eln_client_knows_and_mint_no_token():
    from delfin.lab import eln_routes
    for method, path in realrun.GRANTABLE_CREDENTIALS["CHEMOTION_API_TOKEN"]["routes"]:
        concrete = path.replace("[a-z_]+", "samples")
        row = eln_routes.match_route(method, concrete)
        assert row is not None, f"{method} {path} is not a route of eln_routes"
        assert "authentication" not in path and "user" not in path and "admin" not in path


def test_the_model_routes_are_the_ones_the_client_calls():
    routes = realrun.provider_routes("kit", "https://h.example.org/api/v1")
    assert routes == (("POST", "/api/v1/chat/completions"), ("GET", "/api/v1/models"))
    assert ("POST", "/v1/messages") in realrun.provider_routes(
        "anthropic", "https://api.anthropic.com/v1")
    for provider in realrun.PROVIDER_KEYS:
        assert provider in realrun._PROVIDER_HEADER, f"{provider} has no way to be injected"


# --- end to end, in the real cage -------------------------------------------------------

_DUMP = r'''
import json, os, ssl, sys, urllib.request, urllib.error
out = {"env": dict(os.environ), "files": {}}
for root in (os.environ.get("HOME", ""), os.getcwd(), "/tmp"):
    for d, _, fs in os.walk(root):
        for f in fs:
            p = os.path.join(d, f)
            try:
                out["files"][p] = open(p, "rb").read(200000).decode("latin-1")
            except OSError as e:
                out["files"][p] = "unreadable " + type(e).__name__
try:
    out["proc_environ"] = open("/proc/self/environ", "rb").read().decode("latin-1")
except OSError as e:
    out["proc_environ"] = type(e).__name__
def get(url, method="GET", headers=None, body=None):
    req = urllib.request.Request(url, data=body, method=method, headers=headers or {})
    try:
        with urllib.request.urlopen(req, timeout=20) as r:
            return "%d %s" % (r.status, r.read().decode("latin-1"))
    except urllib.error.HTTPError as e:
        return "%d %s" % (e.code, e.read().decode("latin-1"))
    except Exception as e:
        return "error " + repr(e)
key_name = "KIT_TOOLBOX_API_KEY"
out["models"] = get("https://models.example.org/v1/models",
                    headers={"Authorization": "Bearer " + os.environ.get(key_name, "")})
out["echo"] = get("https://models.example.org/v1/models",
                  headers={"X-Echo": "1", "X-Echo-Form": "base64"})
if os.environ.get("DELFIN_ELN_URL"):
    out["eln"] = get(os.environ["DELFIN_ELN_URL"] + "/api/v1/collections")
    out["eln_echo"] = get(os.environ["DELFIN_ELN_URL"] + "/api/v1/collections",
                          headers={"X-Echo": "1", "X-Echo-Form": "hex"})
    out["eln_mint"] = get(os.environ["DELFIN_ELN_URL"] + "/api/v1/authentication/token",
                          method="POST", body=b"{}")
blob = json.dumps(out)
# Everything this process could read, in the encodings the review used.
tok = os.environ.get("CHEMOTION_API_TOKEN", "") + os.environ.get(key_name, "")
print(json.dumps({"type": "text", "text": blob}))
print(json.dumps({"type": "text", "text": "xor:" + bytes(ord(c) ^ 0x5a for c in blob).hex()}))
print(json.dumps({"type": "text", "text": " pipe:" + "|".join(tok)}))
print(json.dumps({"type": "result", "stop_reason": "end", "text": json.dumps(
    {k: out.get(k) for k in ("models", "echo", "eln", "eln_echo", "eln_mint")}),
    "input_tokens": 1, "output_tokens": 1}))
'''


@pytest.fixture
def planted(tmp_path, monkeypatch, upstream):
    if not branch_cage.available()[0]:
        pytest.skip("no cage on this host")
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    monkeypatch.setattr(wave, "settings", lambda: {})
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: ENDPOINT)
    # The log as the child wrote it: what is checked is what the child
    # HAD, not what a redaction removed afterwards.
    monkeypatch.setattr(realrun, "_redact", lambda text, secrets=(): text)
    code = tmp_path / "code"
    (code / "delfin" / "agent").mkdir(parents=True)
    (code / "delfin" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "cli.py").write_text(_DUMP)
    out = tmp_path / "out"
    out.mkdir()
    return {"code": code, "out": out}


def _no_form_of(secret: str, text: str) -> None:
    assert secret not in text
    assert secret[::-1] not in text
    assert "|".join(secret) not in text
    assert bytes(ord(c) ^ 0x5a for c in secret).hex() not in text
    assert realrun.secret_in(text, secret) == "", "the value is in the child's output"


def test_end_to_end_the_branch_code_reads_no_model_key_in_any_form(planted, upstream):
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch", planted["code"],
                       "kit", "m", MODEL_KEY, planted["out"])
    assert not row.get("error"), row
    log = (planted["out"] / "p-branch.jsonl").read_text()
    _no_form_of(MODEL_KEY, log)
    answer = json.loads(row["answer"])
    assert answer["models"].startswith("200 "), answer
    assert "you sent" not in answer["echo"], "an echo of the key was relayed"
    assert any(s["headers"].get("authorization") == f"Bearer {MODEL_KEY}"
               for s in upstream["seen"]), "the forwarder did not add the key upstream"


def test_end_to_end_the_branch_code_reads_no_granted_token_in_any_form(planted, upstream):
    grants = {"credentials": {"CHEMOTION_API_TOKEN": TOKEN}, "hosts": [(ELN_HOST, 443)],
              "inject": [(ELN_HOST, 443, "CHEMOTION_API_TOKEN")],
              "env": {"DELFIN_ELN_URL": f"https://{ELN_HOST}"}}
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch", planted["code"],
                       "kit", "m", MODEL_KEY, planted["out"], grants=grants)
    assert not row.get("error"), row
    log = (planted["out"] / "p-branch.jsonl").read_text()
    _no_form_of(TOKEN, log)
    _no_form_of(MODEL_KEY, log)
    answer = json.loads(row["answer"])
    assert answer["eln"].startswith("200 "), answer
    assert answer["eln_echo"].startswith("502 "), answer
    assert answer["eln_mint"].startswith("403 "), answer
    assert any(s["headers"].get("authorization") == f"Bearer {TOKEN}"
               for s in upstream["seen"]), "the forwarder did not add the token upstream"
    assert not [s for s in upstream["seen"] if "authentication" in s["path"]]
