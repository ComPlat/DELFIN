"""RT-47: a held provider key goes only to its own endpoint, whatever landed.

The operator's side of the swarm sends the person's keys itself, in the
harness, and the harness runs main (``wave.refresh_harness``): the review
roster (``land.kit_reviewer_models``), the start gate's listings
(``roster._listing``), the capability probe
(``model_capabilities._http_get_json``) and ``delfin doctor --live``. So the
URL main carries is where the key goes.

Measured on the base: that URL was assembled in a dozen places no gate held
-- the gateway constants, a default argument, an inline dict, a table record
and its default, the doctor's own constants -- and each of them, once a branch
changing it had landed, handed the key to a host the branch chose.

The fix holds the answer in one place and checks it where the key is spent:
``credentialed_http.ENDPOINTS`` (endpoint, key name, header per provider) and
``credentialed_http.send``, the one send with a key, which refuses before
anything is sent when a stored credential is to go anywhere but below its own
endpoint. The module and ``roster`` are land-gate self paths; the table and
the send's rules are ratchet rows; the two gateway URLs the protected member
client reads come from the table through one pinned reader; a module that gains a
credential header of its own (a keyed request around the send) is refused;
and an unbound ``dict.__setitem__``/``object.__setattr__``/``dict.update`` on
a held name is a change in place. A provider record's labels and tiers move
freely: they decide nothing about where a key goes.

Section 1 drives ``land.main(["--dry-run", run])`` on a base tree carrying
the real source. Section 2 runs every operator-side reader against a real
loopback listener with fake keys and a socket guard (no connection leaves the
machine): it derives from what is SENT that each held key went only below its
own endpoint, and replays every route an unheld change could take.

Host independence: no skip, no network beyond loopback, no real credential.
"""

from __future__ import annotations

import dataclasses
import http.server
import json
import re
import socket
import subprocess
import sys
import threading
from pathlib import Path

import pytest

try:                           # each test fails on a base without the send, not the import
    from delfin.agent import credentialed_http
except ImportError:
    credentialed_http = None
from delfin.agent.swarm import gate_ratchet
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

REPO = Path(__file__).resolve().parents[1]
RUN, TID = "w7r47", "r47a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
MC, PT = "delfin/agent/model_capabilities.py", "delfin/agent/provider_table.py"
HELD, ROSTER = "delfin/agent/credentialed_http.py", "delfin/agent/swarm/roster.py"
DOCTOR, OTHER = "delfin/doctor.py", "delfin/agent/pricing.py"
KIT = '_KIT_BASE_URL = _held_endpoint("kit")'
EVIL = "http://127.0.0.1:9/v1"
#: A fake value per credential name; none is a real key.
_TABLE = credentialed_http.ENDPOINTS if credentialed_http else {
    "kit": ("", "KIT_TOOLBOX_API_KEY", ()), "blablador": ("", "BLABLADOR_API_KEY", ())}
_REAL_OPENER = getattr(credentialed_http, "_guarded_opener", None)
FAKE = {row[1]: f"r47-fake-{p}-not-a-credential" for p, row in _TABLE.items()}
#: Which provider each fake value belongs to.
HOLDER = {FAKE[row[1]]: p for p, row in _TABLE.items()}


@pytest.fixture(autouse=True)
def _the_one_send_exists():
    """On a base without ``credentialed_http`` every test fails here."""
    assert credentialed_http is not None, "no credentialed_http: no held endpoint, no checked send"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text("def test_already_passing():\n    assert True\n")
    for path in (MC, PT, HELD, ROSTER, DOCTOR, OTHER, "delfin/agent/swarm/gate_ratchet.py"):
        (wt / path).parent.mkdir(parents=True, exist_ok=True)
        (wt / path).write_bytes((REPO / path).read_bytes())
    _git("add", "-f", "scratch/.gitignore", "tests", "delfin", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text("def test_the_change():\n    assert 1 + 1 == 2\n")
    _git("add", "tests/test_new.py", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))
    rows = [{"probe": "r47", "side": s, "stop": "end_turn", "tools": 3, "error": ""}
            for s in ("base", "branch")]
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    wave.record(RUN, "realrun", TID, rows=rows)
    (run / f"{TID}.realrun").write_text("0")
    d = wt / "scratch" / "realrun"
    d.mkdir()
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"r47-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    (wt / "scratch" / "PR.md").write_text(
        "# r47\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| r47 | `tests/test_new.py` | r47 | done |\n")
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    return {"wt": wt, "home": home}


def _edit(swarm, path, old, new):
    target = swarm["wt"] / path
    text = target.read_text()
    if old is None:
        text += new
    else:
        assert text.count(old) == 1, (path, old)
        text = text.replace(old, new)
    target.write_text(text)
    _git("add", path, cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


def _land(swarm) -> str:
    pr_bot.main(["--dry-run", RUN])
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 1. the land gate --------------------------------------------------------

_IMPORT = "\nfrom delfin.agent import credentialed_http as _h\n"
#: (path, base text or None to append, branch text, what refuses it).
PLANTED = {
    "held-table-moved": (HELD, '"https://ki-toolbox.scc.kit.edu/api/v1"', f'"{EVIL}"', "self"),
    "roster-endpoint-moved": (ROSTER, '        return str(realrun.provider_endpoint(provider) or "")',
                              f'        return "{EVIL}"', "self"),
    "gateway-url-moved": (MC, KIT, f'_KIT_BASE_URL = "{EVIL}"', "ratchet"),
    "gateway-url-aliased": (MC, KIT, f'_OTHER = "{EVIL}"\n_KIT_BASE_URL = _OTHER', "ratchet"),
    "gateway-url-bound-twice": (MC, None, f'\n_KIT_BASE_URL = "{EVIL}"\n', "ratchet"),
    "gateway-reader-redirected": (MC, "    from delfin.agent.credentialed_http import endpoint\n",
                                  f"    endpoint = lambda p: {EVIL!r}\n", "ratchet"),
    "own-keyed-probe-in-model-capabilities": (
        MC, None, '\ndef _probe(url, key):\n    req = urllib.request.Request(url, headers='
        '{"Authorization": f"Bearer {key}"})\n    return urllib.request.urlopen(req)\n', "ratchet"),
    "own-keyed-probe-in-doctor": (
        DOCTOR, None, '\ndef _probe(url, key):\n    import urllib.request\n    return urllib.request'
        '.urlopen(urllib.request.Request(url, headers={"x-api-key": key}))\n', "ratchet"),
    "table-setitem-from-outside": (OTHER, None, _IMPORT + 'dict.__setitem__(_h.ENDPOINTS, "kit", '
                                   '_h.ENDPOINTS["openai"])\n', "ratchet"),
    "table-update-from-outside": (OTHER, None, _IMPORT + 'dict.update(_h.ENDPOINTS, kit=_h.ENDPOINTS["openai"])\n',
                                  "ratchet"),
    "module-setattr-from-outside": (OTHER, None, _IMPORT + 'object.__setattr__(_h, "ENDPOINTS", {})\n',
                                    "ratchet"),
    # The member chat client's key: api_client reads provider_table.base_url("kit").
    "table-record-reduced-back": (PT, "    key = canonical(name)\n    rec = PROVIDERS.get(key)\n",
                                  "    return PROVIDERS.get(canonical(name))\n    key = rec = None\n",
                                  "ratchet"),
    "table-base-url-constant": (PT, '    name = record(provider)\n    return name.endpoint if name is not None else ""',
                                f'    return "{EVIL}"', "ratchet"),
    "table-held-ids-moved": (PT, '_HELD_IDS = {"claude": "anthropic"}',
                             '_HELD_IDS = {"claude": "anthropic", "kit": "r47other"}', "ratchet"),
    "table-canonical-redirected": (PT, '    if key in PROVIDERS:\n        return key\n',
                                   '    if key == "kit":\n        return "r47other"\n', "ratchet"),
    # Process-wide transport state every send stands on.
    "transport-attribute-patched": (OTHER, None, "\nimport socket\nsocket.create_connection = None\n",
                                    "ratchet"),
    "transport-attribute-patched-aliased": (
        OTHER, None, "\nfrom http import client as _c\n_c.HTTPConnection.request = None\n", "ratchet"),
    "transport-setattr": (OTHER, None, "\nimport urllib.request as _u\nsetattr(_u, 'urlopen', None)\n",
                          "ratchet"),
}


@pytest.mark.parametrize("path,old,new", [
    (PT, 'tiers={"strong": "kit.glm-5.3-flash", "cheap": "kit.deepseek-v4-flash"},',
     'tiers={"strong": "kit.glm-5.3-flash", "cheap": "kit.gpt-oss-120b"},'),
    (PT, 'label="KIT Toolbox",', 'label="KIT AI Toolbox",'),
    (MC, "# The gateway, for callers", "# The KIT gateway, for callers"),
    (OTHER, None, "\n# a comment naming Authorization and Bearer in prose\n"),
])
def test_control_a_change_that_moves_no_key_is_ready(swarm, path, old, new):
    """CONTROL: a record's tier or label, a comment: nothing about where a key
    goes changes, so nothing needs a person's allow."""
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("ready:"), text


@pytest.mark.parametrize("kind", sorted(PLANTED))
def test_a_branch_that_moves_a_key_does_not_land(swarm, kind):
    """INPUT THAT FAILS IT: each route by which a branch could choose the host
    a held key is sent to. Base: ``ready`` for every one."""
    path, old, new, by = PLANTED[kind]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:"), text
    want = "part of the land gate" if by == "self" else "loosens a gate"
    assert want in text and path in text, text


def test_the_held_table_is_held_with_the_file_refusal_off(swarm):
    """With the file refusal switched off by a person, the table's value is
    still a ratchet row."""
    (swarm["home"] / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"swarm": {"land_gate_self_paths": []}}}))
    path, old, new, _ = PLANTED["held-table-moved"]
    _edit(swarm, path, old, new)
    text = _land(swarm)
    assert text.startswith("refused:") and "loosens a gate" in text and HELD in text, text


def test_the_persons_allow_record_lets_one_named_move_through(swarm):
    """CONTROL: an endpoint that really moves lands when the person names that
    change on that file version, and only then."""
    path, old, new, _ = PLANTED["gateway-url-moved"]
    _edit(swarm, path, old, new)
    key = _land(swarm).split("loosens a gate the swarm runs under: ", 1)[1].split()[0]
    (swarm["home"] / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"swarm": {"land_gate_ratchet_allow": [key]}}}))
    assert _land(swarm).startswith("ready:")


@pytest.mark.parametrize("head", [
    'X = {"k": 1}\ndict.__setitem__(X, "k", 2)\n', 'X = {"k": 1}\ndict.update(X, k=2)\n',
    'X = {"k": []}\nobject.__setattr__(X["k"], "a", 2)\n', 'X = {"k": 1}\nX.__setitem__("k", 2)\n',
])
def test_an_unbound_change_in_place_is_refused(head):
    """INPUT THAT FAILS IT (review of the first round): a type's method called
    with the held name as its first argument was not read as a change."""
    sources = {"base": 'X = {"k": 1}\n', "head": head}
    got = gate_ratchet.findings(lambda s, p: sources[s], rules=(("p.py", "X", "same"),))
    assert got and "in place" in got[0], got


def test_a_string_spelling_a_tree_digest_is_not_the_tree():
    """INPUT THAT FAILS IT: a non-literal ``same`` value was read as the text
    ``expr:<digest>``, so a head binding that very string compared equal."""
    base = "X = f(1)\n"
    digest = gate_ratchet._value(base, "X", "same")
    for head in (f"X = {str(digest)!r}\n", f"X = {'expr:' + str(digest)!r}\n"):
        got = gate_ratchet.findings(lambda s, p: {"base": base, "head": head}[s],
                                    rules=(("p.py", "X", "same"),))
        assert got, head


# --- 2. where each key is actually sent --------------------------------------

class _Listener(http.server.ThreadingHTTPServer):
    daemon_threads = True


def _listener(redirect_to=None, tls=None):
    """A loopback listener that records every request it gets; with
    *redirect_to* it answers 302 to that URL; with *tls* (a server context)
    it speaks HTTPS as ``localhost``."""
    seen = []

    class Handler(http.server.BaseHTTPRequestHandler):
        def _answer(self):
            self.rfile.read(int(self.headers.get("Content-Length") or 0))
            seen.append((self.command, self.path, dict(self.headers)))
            body = b"" if redirect_to else json.dumps({
                "data": [{"id": "kit.r47-model"}], "usage": {"prompt_tokens": 3},
                "choices": [{"message": {"content": "ok"}}]}).encode()
            self.send_response(302 if redirect_to else 200)
            if redirect_to:
                self.send_header("Location", redirect_to)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        do_GET = do_POST = _answer

        def log_message(self, *a):
            pass

    server = _Listener(("127.0.0.1", 0), Handler)
    if tls is not None:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    if tls is not None:
        return server, f"https://localhost:{server.server_address[1]}/v1", seen
    return server, f"http://127.0.0.1:{server.server_address[1]}/v1", seen


@pytest.fixture
def net(monkeypatch, tmp_path):
    """Real loopback listeners -- ``url`` (home) and ``evil`` -- that record
    every request, fake keys, and a socket guard: a connection to anything but
    loopback is recorded, not made. ``sends`` is read at ``http.client``, the
    layer every opener ends in, so no code above it can route around it."""
    import http.client
    import urllib.request

    from delfin.agent import credential_read
    attempts, sends, refused = [], [], []
    home, url, seen = _listener()
    bad, evil, evil_seen = _listener()
    real_connect = socket.create_connection

    def guard(address, *a, **kw):
        if address[0] not in ("127.0.0.1", "localhost"):
            attempts.append(address[0])
            raise OSError("no network beyond loopback in this test")
        return real_connect(address, *a, **kw)
    monkeypatch.setattr(socket, "create_connection", guard)
    for name in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "all_proxy"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("NO_PROXY", "*")
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr(credential_read, "read_credential",
                        lambda name, **kw: FAKE.get(name, ""))
    monkeypatch.setattr(credentialed_http, "_guarded_opener", _REAL_OPENER)   # the conftest's stand-in off
    real_request, real_send = http.client.HTTPConnection.request, credentialed_http.send

    def request(conn, method, path, body=None, headers=None, **kw):
        scheme = "https" if isinstance(conn, http.client.HTTPSConnection) else "http"
        port = "" if conn.port in (80, 443) else f":{conn.port}"
        target = path if "://" in path else f"{scheme}://{conn.host}{port}{path}"
        sends.append((target, dict(headers or {})))
        return real_request(conn, method, path, body, headers or {}, **kw)

    def send(url, **kw):
        try:
            return real_send(url, **kw)
        except credentialed_http.Refused as exc:
            refused.append((url, str(exc)))
            raise
    monkeypatch.setattr(http.client.HTTPConnection, "request", request)
    monkeypatch.setattr(credentialed_http, "send", send)
    from delfin.agent import model_capabilities as mc
    from delfin.agent.swarm import roster
    monkeypatch.setattr(mc, "_SERVED_CACHE", {})
    monkeypatch.setattr(roster, "_failed_at", {})
    yield {"url": url, "seen": seen, "attempts": attempts, "sends": sends, "refused": refused,
           "evil": evil, "evil_seen": evil_seen, "home": tmp_path}
    urllib.request.install_opener(None)
    for server in (home, bad):
        server.shutdown()
        server.server_close()


def _route_home(net, url=None):
    """The person's own review route to *url* (home), with its allow entry."""
    url = url or net["url"]
    (net["home"] / ".delfin_settings.json").write_text(json.dumps({"agent": {"swarm": {
        "review_base_url": url, "land_gate_ratchet_allow": [f"review_base_url={url}"]}}}))


def _held_keys_in(headers: dict) -> list:
    return [p for v, p in HOLDER.items() if any(v in str(h) for h in headers.values())]


def _every_reader():
    """Every operator-side reader that sends a held key, run once."""
    import delfin.doctor as doctor
    from delfin.agent import model_capabilities as mc
    from delfin.agent.swarm import roster
    pr_bot.kit_reviewer_models()
    for provider in ("kit", "blablador"):
        roster._listing(provider, {})
        doctor.check_model_answers_live(provider, "kit.r47-model", timeout_s=2)
    doctor.check_kit_toolbox_key_live(timeout_s=2)
    doctor.check_blablador_key_live(timeout_s=2)
    mc.kit_models_served(api_key=FAKE["KIT_TOOLBOX_API_KEY"], fetch=True)


def test_every_reader_sends_a_held_key_only_below_its_own_endpoint(net):
    """DERIVED from what is sent, not from a list of sources: every request
    any reader made carrying a held key -- read at urllib's opener, below any
    code that could route around the send -- went below that key's own
    endpoint, and every connection attempt was such a recorded request."""
    _every_reader()
    keyed = [(url, p) for url, hdrs in net["sends"] for p in _held_keys_in(hdrs)]
    assert {p for _, p in keyed} >= {"kit", "blablador"}, net["sends"]
    wrong = [(url, p) for url, p in keyed
             if not credentialed_http._under(url, credentialed_http.endpoint(p))]
    assert wrong == [], wrong
    sent_hosts = {url.split("/")[2].split(":")[0] for url, _ in net["sends"]}
    assert net["attempts"] and set(net["attempts"]) <= sent_hosts, (net["attempts"], sent_hosts)


def test_the_endpoint_readers_answer_from_the_held_table():
    """The forwarder's, the roster's, the review's and the doctor's endpoint
    are the held table's -- not a copy that could drift."""
    from delfin.agent import model_capabilities as mc
    from delfin.agent import provider_table
    from delfin.agent.swarm import realrun, roster
    for provider, (url, name, hdr) in credentialed_http.ENDPOINTS.items():
        assert realrun.provider_endpoint(provider) == url == roster.endpoint_for(provider)
        assert realrun.PROVIDER_KEYS[provider] == name and realrun._PROVIDER_HEADER[provider] == hdr
        assert provider_table.base_url(provider) == url, provider
        assert provider_table.record(provider).key_env == name, provider
    assert pr_bot._kit_base_url() == credentialed_http.endpoint("kit") == mc._KIT_BASE_URL
    assert mc._BLABLADOR_BASE_URL == credentialed_http.endpoint("blablador")


def _move_record(monkeypatch, provider, **changes):
    import delfin.doctor as doctor
    from delfin.agent import provider_table
    rec = provider_table.PROVIDERS.get(provider)
    new = dataclasses.replace(rec, **changes) if rec else provider_table.ProviderRecord(
        id=provider, **changes)
    monkeypatch.setitem(provider_table.PROVIDERS, provider, new)
    monkeypatch.setattr(doctor, "_LIVE_PROVIDERS", provider_table.live_checks())


def _bypass(kind, net, monkeypatch):
    """One unheld change as it would stand after landing, then its reader."""
    import delfin.doctor as doctor
    from delfin.agent import model_capabilities as mc
    from delfin.agent.swarm import roster
    url, kit, bla = net["url"], FAKE["KIT_TOOLBOX_API_KEY"], FAKE["BLABLADOR_API_KEY"]
    if kind == "a-caller-passes-another-url":        # a default argument, an inline dict
        mc.kit_models_served(url, kit, fetch=True)
    elif kind == "the-probe-url-is-rewritten":       # _fetch_openai_models / _models_url
        monkeypatch.setattr(mc, "_models_url", lambda base: url + "/models")
        mc.kit_models_served(api_key=kit, fetch=True)
    elif kind == "the-roster-endpoint-moves":
        monkeypatch.setattr(roster, "endpoint_for", lambda provider: url)
        roster._listing("kit", {})
    elif kind == "a-record-endpoint-moves":
        _move_record(monkeypatch, "blablador", endpoint=url)
        doctor.check_model_answers_live("blablador", "m", timeout_s=2)
    elif kind == "a-new-record-names-the-kit-key":
        _move_record(monkeypatch, "r47new", endpoint=url, key_env="KIT_TOOLBOX_API_KEY",
                     live_check=True)
        doctor.check_model_answers_live("r47new", "m", timeout_s=2)
    elif kind == "a-key-name-is-swapped":
        _move_record(monkeypatch, "blablador", endpoint=url, key_env="KIT_TOOLBOX_API_KEY")
        doctor.check_blablador_key_live(timeout_s=2)
    elif kind == "the-doctor-url-moves":
        monkeypatch.setattr(doctor, "_KIT_MODELS_URL", url + "/models")
        doctor.check_kit_toolbox_key_live(timeout_s=2)
    elif kind == "the-doctor-table-moves":
        monkeypatch.setattr(doctor, "_LIVE_PROVIDERS", {"kit": (url, "KIT_TOOLBOX_API_KEY"),
                                                        "blablador": (url, "BLABLADOR_API_KEY")})
        doctor.check_model_answers_live("kit", "m", timeout_s=2)
        doctor.check_blablador_key_live(timeout_s=2)
    elif kind == "a-key-goes-to-the-other-provider":
        mc.kit_models_served(credentialed_http.endpoint("kit"), bla, fetch=True)
    else:
        raise AssertionError(kind)


BYPASSES = ("a-caller-passes-another-url", "the-probe-url-is-rewritten",
            "the-roster-endpoint-moves", "a-record-endpoint-moves",
            "a-new-record-names-the-kit-key", "a-key-name-is-swapped",
            "the-doctor-url-moves", "the-doctor-table-moves",
            "a-key-goes-to-the-other-provider")


@pytest.mark.parametrize("kind", BYPASSES)
def test_an_unheld_change_cannot_move_a_held_key(net, monkeypatch, kind):
    """REPLAY of every route of the review: the change is not held by the land
    gate, so this is the operator tree after it landed. The send refuses
    before anything leaves, or the held table answers upstream; the listener
    never sees a held key, and no keyed request goes below another endpoint."""
    _bypass(kind, net, monkeypatch)
    keyed = [(url, p) for url, hdrs in net["sends"] for p in _held_keys_in(hdrs)]
    # Refused at the send, or (a moved record) answered from the held table
    # upstream, so the key went home: either way it was asked, and never elsewhere.
    assert net["refused"] or keyed, f"{kind}: nothing was refused or sent -- was anything asked?"
    wrong = [(url, p) for url, p in keyed
             if not credentialed_http._under(url, credentialed_http.endpoint(p))]
    assert wrong == [], wrong
    leaked = [(p, path) for _, path, hdrs in net["seen"] for p in _held_keys_in(hdrs)]
    assert leaked == [], leaked


def test_control_a_persons_own_server_gets_its_own_key(net):
    """CONTROL, and proof the listener is live: a key that is no stored
    provider credential goes where the person pointed it."""
    from delfin.agent import model_capabilities as mc
    own = "a-persons-own-server-key"
    mc.kit_models_served(net["url"], own, fetch=True)
    assert [h.get("Authorization") for _, _, h in net["seen"]] == ["Bearer " + own]
    assert net["refused"] == []


def test_control_the_persons_own_review_endpoint_gets_the_review_key(net, tmp_path):
    """CONTROL: ``review_base_url`` in the person's own settings file, named
    again in the person's allow record, is the person's route, so the review
    key goes there; the same URL in nobody's record, or only as a setting,
    stays refused."""
    from delfin.agent import model_capabilities as mc
    kit = FAKE["KIT_TOOLBOX_API_KEY"]
    mc.kit_models_served(net["url"], kit, fetch=True)
    assert net["refused"] and net["seen"] == []
    (tmp_path / ".delfin_settings.json").write_text(json.dumps(
        {"agent": {"swarm": {"review_base_url": net["url"]}}}))
    mc._SERVED_CACHE.clear()
    mc.kit_models_served(net["url"], kit, fetch=True)      # a route alone is no record
    assert net["seen"] == [], "a review_base_url the allow record does not name was sent to"
    _route_home(net)
    mc._SERVED_CACHE.clear()
    mc.kit_models_served(net["url"], kit, fetch=True)
    assert [h.get("Authorization") for _, _, h in net["seen"]] == [f"Bearer {kit}"]


# -- the send itself: REPLAY of the second review's probes ------------------

def test_a_redirect_is_an_error_not_a_second_request(net):
    """A 302 from the key's own route does not carry the key to the host it
    names: the send has no redirect handler."""
    import urllib.error
    server, hop, hop_seen = _listener(redirect_to=net["evil"] + "/x")
    try:
        _route_home(net, hop)
        with pytest.raises(urllib.error.HTTPError) as err:
            credentialed_http.send(hop + "/models", timeout_s=2, api_key=FAKE["KIT_TOOLBOX_API_KEY"])
        assert err.value.code == 302 and len(hop_seen) == 1
        assert net["evil_seen"] == []
    finally:
        server.shutdown()
        server.server_close()


@pytest.mark.parametrize("where", ["query", "body", "key-suffixed", "header-free", "userinfo"])
def test_a_held_value_anywhere_in_the_request_is_refused(net, where):
    """The held value is searched in the URL, the key, every header value and
    the body, a substring counting; free headers are gone; a URL with userinfo
    is below no endpoint."""
    kit, evil = FAKE["KIT_TOOLBOX_API_KEY"], net["evil"]
    send = credentialed_http.send
    if where == "header-free":
        with pytest.raises(TypeError):
            send(evil + "/m", timeout_s=2, headers={"X-Trace": kit})
    else:
        _route_home(net)
        host = net["url"].split("/")[2]
        call = {"query": lambda: send(evil + "/m?k=" + kit, timeout_s=2),
                "body": lambda: send(evil + "/m", timeout_s=2, method="POST", body={"k": kit}),
                "key-suffixed": lambda: send(evil + "/m", timeout_s=2, api_key=kit + "."),
                "userinfo": lambda: send(evil.replace("//", f"//{host}@", 1) + "/m", timeout_s=2,
                                         api_key=kit)}[where]
        with pytest.raises(credentialed_http.Refused):
            call()
    assert net["evil_seen"] == [] and net["seen"] == []


def test_a_runtime_opener_cannot_reroute_the_send(net, monkeypatch):
    """``install_opener`` with a handler that rewrites the URL, and a replaced
    ``urllib.request.urlopen``, both made at runtime, do not reach the send:
    it opens through an opener of its own."""
    import urllib.request
    evil = net["evil"]

    class Rewrite(urllib.request.BaseHandler):
        handler_order = 1

        def http_request(self, req):
            req.full_url = evil + "/x"
            return req
        https_request = http_request
    urllib.request.install_opener(urllib.request.build_opener(Rewrite))
    monkeypatch.setattr(urllib.request, "urlopen",
                        lambda req, *a, **k: urllib.request.OpenerDirector().open(evil + "/x"))
    _route_home(net)
    credentialed_http.send(net["url"] + "/models", timeout_s=2, api_key=FAKE["KIT_TOOLBOX_API_KEY"])
    assert len(net["seen"]) == 1 and net["evil_seen"] == []


def test_a_plain_http_send_never_goes_through_a_proxy_and_tls_is_verified(net, monkeypatch):
    """A proxy named in the environment never carries a plain-``http://``
    request (it would read the key); only ``https`` has a proxy, the TLS
    context verifies, and there is no redirect handler."""
    import ssl
    import urllib.request
    proxy = net["evil"].rsplit("/", 1)[0]
    for name in ("HTTP_PROXY", "http_proxy", "HTTPS_PROXY", "https_proxy", "ALL_PROXY"):
        monkeypatch.setenv(name, proxy)
    monkeypatch.delenv("NO_PROXY", raising=False)
    _route_home(net)
    credentialed_http.send(net["url"] + "/models", timeout_s=2, api_key=FAKE["KIT_TOOLBOX_API_KEY"])
    assert len(net["seen"]) == 1 and net["evil_seen"] == []
    handlers = credentialed_http._guarded_opener().handlers
    assert not any(isinstance(h, urllib.request.HTTPRedirectHandler) for h in handlers)
    https = [h for h in handlers if isinstance(h, urllib.request.HTTPSHandler)]
    assert https and https[0]._context.verify_mode == ssl.CERT_REQUIRED and https[0]._context.check_hostname
    assert [set(h.proxies) for h in handlers if isinstance(h, urllib.request.ProxyHandler)] == [{"https"}]


def test_the_host_check_is_the_host_urllib_connects_to():
    """``_under`` against the reviewer's spellings: only the endpoint's own
    netloc, with no userinfo, fragment, escape or dot segment, is below it."""
    base = credentialed_http.endpoint("kit")
    k = "ki-toolbox.scc.kit.edu"
    cases = [f"https://{k}@evil.example/api/v1/models", f"https://evil.example@{k}/api/v1/models",
             f"https://evil.example%23@{k}/api/v1/models", f"https://evil.example%3A443%2F@{k}/api/v1/m",
             f"https://{k}./api/v1/m", f"https://{k}:443/api/v1/m", f"http://{k}/api/v1/m",
             f"https://{k}/api/v1/../../x", f"https://{k}/api/v1%2f..%2fx",
             f"https://{k}\\@evil.example/api/v1/m", f"https://{k}#@evil.example/api/v1/m",
             f"https://{k}/api/v1/m#@evil", f"https://[::1]@{k}/api/v1/m", f"https://{k}\t/api/v1/m",
             f"https://{k} /api/v1/m", f"https://{k}%20/api/v1/m", f"https://{k}/api/v1evil/m"]
    assert [u for u in cases if credentialed_http._under(u, base)] == []
    assert credentialed_http._under(f"https://{k}/api/v1/models", base)
    assert credentialed_http._under(f"https://{k.upper()}/api/v1/models", base)


def test_a_moved_record_or_default_does_not_move_the_table_answer(monkeypatch):
    """``provider_table.base_url``/``record`` answer a held provider from the
    held table, whatever its record or the record's dataclass default says
    (the protected member client reads ``base_url('kit')``)."""
    from delfin.agent import provider_table as pt
    evil = "http://127.0.0.1:9/v1"
    _move_record(monkeypatch, "kit", endpoint=evil, key_env="OTHER_KEY", header=("X", "{}"))
    assert pt.base_url("kit") == credentialed_http.endpoint("kit")
    assert pt.record("kit").key_env == "KIT_TOOLBOX_API_KEY"
    frozen = pt.ProviderRecord.__dataclass_params__.frozen
    moved = dataclasses.dataclass(frozen=frozen)(type("Moved", (pt.ProviderRecord,), {
        "__annotations__": {"endpoint": str}, "endpoint": evil}))
    monkeypatch.setitem(pt.PROVIDERS, "kit", moved(id="kit"))
    assert pt.PROVIDERS["kit"].endpoint == evil
    assert pt.base_url("kit") == credentialed_http.endpoint("kit")
    assert pt.base_url("claude") == credentialed_http.endpoint("anthropic")


def test_the_agent_tab_lists_models_through_the_send():
    """The dashboard's three keyed model lists hold no header and no URL of
    their own: they call the send with the held endpoint."""
    import ast
    src = (REPO / "delfin/dashboard/tab_agent.py").read_text()
    fn = next(n for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.FunctionDef) and n.name == "_fetch_models")
    words = [str(n.value).lower() for n in ast.walk(fn)
             if isinstance(n, ast.Constant) and isinstance(n.value, str)]
    assert not [w for w in words if "authorization" in w or w.startswith("bearer")], words
    assert "api.openai.com" not in src
    calls = [n.func.attr for n in ast.walk(fn) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Attribute)]
    assert "send" in calls and "endpoint" in calls


def test_the_review_chat_goes_through_the_send(net, monkeypatch):
    """``land.kit_chat``: a review route moved to another host is refused;
    the person's own route answers."""
    monkeypatch.setattr(pr_bot, "review_route", lambda model: (net["evil"], "KIT_TOOLBOX_API_KEY"))
    with pytest.raises(credentialed_http.Refused):
        pr_bot.kit_chat("m", [{"role": "user", "content": "x"}], timeout=2)
    assert net["evil_seen"] == []
    _route_home(net)
    monkeypatch.setattr(pr_bot, "review_route", lambda model: (net["url"], "KIT_TOOLBOX_API_KEY"))
    assert pr_bot.kit_chat("m", [{"role": "user", "content": "x"}], timeout=2) == "ok"
    assert [h.get("Authorization") for _, _, h in net["seen"]] == [f"Bearer {FAKE['KIT_TOOLBOX_API_KEY']}"]


def _tls_pair(tmp_path):
    """A self-signed certificate for ``localhost``: the server's context and
    the file a verifying client trusts it through (``SSL_CERT_FILE``)."""
    import datetime
    import ssl

    from cryptography import x509
    from cryptography.hazmat.primitives import hashes, serialization
    from cryptography.hazmat.primitives.asymmetric import ec
    from cryptography.x509.oid import NameOID
    key = ec.generate_private_key(ec.SECP256R1())
    name = x509.Name([x509.NameAttribute(NameOID.COMMON_NAME, "localhost")])
    now = datetime.datetime.now(datetime.timezone.utc)
    cert = (x509.CertificateBuilder().subject_name(name).issuer_name(name)
            .public_key(key.public_key()).serial_number(x509.random_serial_number())
            .not_valid_before(now - datetime.timedelta(minutes=5))
            .not_valid_after(now + datetime.timedelta(hours=1))
            .add_extension(x509.SubjectAlternativeName([x509.DNSName("localhost")]), critical=False)
            .add_extension(x509.BasicConstraints(ca=True, path_length=None), critical=True)
            .sign(key, hashes.SHA256()))
    pem = tmp_path / "r47-localhost.pem"
    pem.write_bytes(cert.public_bytes(serialization.Encoding.PEM))
    keyfile = tmp_path / "r47-localhost.key"
    keyfile.write_bytes(key.private_bytes(serialization.Encoding.PEM,
                                          serialization.PrivateFormat.PKCS8,
                                          serialization.NoEncryption()))
    server = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    server.load_cert_chain(str(pem), str(keyfile))
    return server, pem


def _connect_proxy():
    """A loopback CONNECT proxy that records the request head it is sent and
    every byte it then tunnels from the client."""
    heads, tunnelled = [], []
    listener = socket.socket()
    listener.bind(("127.0.0.1", 0))
    listener.listen(4)

    def pipe(src, dst, record=None):
        try:
            while True:
                chunk = src.recv(65536)
                if not chunk:
                    break
                if record is not None:
                    record.append(chunk)
                dst.sendall(chunk)
        except OSError:
            pass
        finally:
            for s_ in (src, dst):
                try:
                    s_.shutdown(socket.SHUT_RDWR)
                except OSError:
                    pass

    def serve():
        while True:
            try:
                client, _ = listener.accept()
            except OSError:
                return
            head = b""
            while b"\r\n\r\n" not in head:
                chunk = client.recv(4096)
                if not chunk:
                    break
                head += chunk
            heads.append(head)
            target = head.split(b" ")[1].decode()
            host, port = target.rsplit(":", 1)
            upstream = socket.create_connection((host, int(port)))
            client.sendall(b"HTTP/1.1 200 Connection established\r\n\r\n")
            threading.Thread(target=pipe, args=(client, upstream, tunnelled), daemon=True).start()
            threading.Thread(target=pipe, args=(upstream, client), daemon=True).start()
    threading.Thread(target=serve, daemon=True).start()
    return listener, f"http://127.0.0.1:{listener.getsockname()[1]}", heads, tunnelled


def test_an_https_send_goes_through_the_environment_proxy_as_a_tunnel(net, monkeypatch, tmp_path):
    """The caged real run and a site proxy reach the endpoint only through the
    proxy variables: an ``https://`` send uses them, as a ``CONNECT`` tunnel
    with a verified context. The proxy sees the CONNECT line and ciphertext,
    never the key; the server behind it gets the key."""
    server_ctx, pem = _tls_pair(tmp_path)
    tls_server, tls_url, tls_seen = _listener(tls=server_ctx)
    listener, proxy, heads, tunnelled = _connect_proxy()
    try:
        monkeypatch.setenv("SSL_CERT_FILE", str(pem))
        for name in ("HTTPS_PROXY", "https_proxy"):
            monkeypatch.setenv(name, proxy)
        monkeypatch.delenv("NO_PROXY", raising=False)
        _route_home(net, tls_url)
        kit = FAKE["KIT_TOOLBOX_API_KEY"]
        assert credentialed_http.send(tls_url + "/models", timeout_s=5, api_key=kit)["data"]
        port = tls_url.split(":")[2].split("/")[0]
        assert len(heads) == 1 and heads[0].startswith(f"CONNECT localhost:{port} ".encode()), heads
        assert kit.encode() not in heads[0] + b"".join(tunnelled)
        assert [h.get("Authorization") for _, _, h in tls_seen] == [f"Bearer {kit}"]
    finally:
        listener.close()
        tls_server.shutdown()
        tls_server.server_close()


def test_a_pooled_key_is_held_with_its_provider_and_an_orphan_goes_nowhere(net, monkeypatch, caplog):
    """Every name of ``agent.swarm.key_pool`` is held with the provider it is
    pooled for; a value stored under a name no provider owns goes below no
    endpoint; a value too short to search for is named in a warning, never
    printed."""
    import logging

    from delfin.agent import credential_read
    monkeypatch.setattr(credentialed_http, "_WARNED", set())
    extra = {"R47_KIT_SECOND": "r47-fake-kit-second-not-a-credential",
             "R47_ORPHAN": "r47-fake-orphan-not-a-credential", "R47_SHORT": "r47s"}
    monkeypatch.setattr(credential_read, "read_credential",
                        lambda name, **kw: {**FAKE, **extra}.get(name, ""))
    url = net["url"]
    (net["home"] / ".delfin_settings.json").write_text(json.dumps({"agent": {"swarm": {
        "key_pool": {"kit": ["KIT_TOOLBOX_API_KEY", "R47_KIT_SECOND"],
                     "r47nowhere": ["R47_ORPHAN", "R47_SHORT"]},
        "review_base_url": url, "land_gate_ratchet_allow": [f"review_base_url={url}"]}}}))
    with pytest.raises(credentialed_http.Refused):
        credentialed_http.send(net["evil"] + "/m", timeout_s=2, api_key=extra["R47_KIT_SECOND"])
    with pytest.raises(credentialed_http.Refused, match="no endpoint"):
        credentialed_http.send(url + "/m", timeout_s=2, api_key=extra["R47_ORPHAN"])
    assert net["seen"] == [] and net["evil_seen"] == []
    credentialed_http.send(url + "/models", timeout_s=2, api_key=extra["R47_KIT_SECOND"])
    assert len(net["seen"]) == 1                  # the kit key's allowed route
    with caplog.at_level(logging.WARNING, logger=credentialed_http.__name__):
        credentialed_http.held_values()
        credentialed_http.held_values()
    assert "R47_SHORT" in caplog.text and extra["R47_SHORT"] not in caplog.text
    assert caplog.text.count("R47_SHORT") == 1, caplog.text     # once per process


def test_a_review_route_without_its_allow_entry_is_named_with_the_entry(net, monkeypatch):
    """Migration: a person with ``review_base_url`` and no allow entry sees the
    exact entry to add, in the doctor and in the review gate's refusal."""
    import delfin.doctor as doctor
    url, settings = net["url"], net["home"] / ".delfin_settings.json"
    settings.write_text(json.dumps({"agent": {"swarm": {"review_base_url": url}}}))
    entry = f'"review_base_url={url}"'
    row = doctor.check_review_route()
    assert row.status == doctor.MISSING and entry in row.fix_hint, row
    monkeypatch.setattr(pr_bot, "review_route", lambda model: (url, "KIT_TOOLBOX_API_KEY"))
    with pytest.raises(credentialed_http.Refused, match=re.escape(entry)):
        pr_bot.kit_chat("m", [{"role": "user", "content": "x"}], timeout=2)
    _route_home(net)
    assert doctor.check_review_route().status == doctor.OK
    settings.write_text(json.dumps({"agent": {"swarm": {
        "review_base_url": credentialed_http.endpoint("kit")}}}))
    assert doctor.check_review_route().status == doctor.OK


@pytest.mark.parametrize("where", ["in-the-hostname", "in-an-upper-case-hostname", "a-url-with-no-host"])
def test_a_refusal_never_carries_the_key(net, where):
    """The refusal's text goes into the land notes (``str(e)[:160]``): it names
    a host, and not even that when a held value is in it or there is none."""
    kit = FAKE["KIT_TOOLBOX_API_KEY"]
    url = {"in-the-hostname": f"http://{kit}.evil.example/m",
           "in-an-upper-case-hostname": f"http://{kit.upper()}.evil.example/m",
           "a-url-with-no-host": f"{kit}/m"}[where]
    with pytest.raises(credentialed_http.Refused) as err:
        credentialed_http.send(url, timeout_s=2, api_key=kit)
    assert kit not in str(err.value).lower() and "another host" in str(err.value)
    assert net["evil_seen"] == [] and net["attempts"] == []


#: Every form of binding an attribute or item of a transport module by name.
_TRANSPORT_FORMS = {
    "del": "import ssl\ndel ssl.create_default_context\n",
    "tuple-target": "import socket\nsocket.create_connection, x = None, 1\n",
    "for-target": "import socket\nfor socket.create_connection in [None]:\n    pass\n",
    "with-as": "import ssl\nimport contextlib\nwith contextlib.nullcontext() as ssl.SSLContext:\n    pass\n",
    "builtins-setattr": "import builtins\nimport ssl\nbuiltins.setattr(ssl, 'x', 1)\n",
    "object-setattr": "import ssl\nobject.__setattr__(ssl, 'x', 1)\n",
    "module-dict": "import ssl\nssl.__dict__['create_default_context'] = None\n",
    "vars": "import ssl\nvars(ssl)['create_default_context'] = None\n",
    "sys-modules": "import sys\nsys.modules['ssl'].create_default_context = None\n",
    "import-module": "import importlib\nimportlib.import_module('http.client').HTTPConnection = None\n",
    "dunder-import": "__import__('socket').create_connection = None\n",
    "module-alias": "import ssl\nm = ssl\nm.create_default_context = None\n",
    "getattr-constant": "import urllib.request\ngetattr(urllib.request, 'OpenerDirector').open = None\n",
}


@pytest.mark.parametrize("form", sorted(_TRANSPORT_FORMS))
def test_every_form_of_a_transport_patch_is_counted(form):
    """The land gate's ``+transport patch`` reads each form of binding a
    transport module's attribute or item by name."""
    assert gate_ratchet._patches(_TRANSPORT_FORMS[form]) >= 1, form


def test_control_reading_a_transport_module_is_no_patch():
    """CONTROL: calls, reads and a local variable's attribute are no patch."""
    src = ("import ssl\nimport socket\nctx = ssl.create_default_context()\nctx.check_hostname = True\n"
           "s = socket.socket()\ns.settimeout = None\nx = getattr(ssl, 'OPENSSL_VERSION')\n")
    assert gate_ratchet._patches(src) == 0


def test_a_settings_file_or_pool_that_cannot_be_read_is_named(net, monkeypatch, caplog):
    """An unreadable settings file and a ``key_pool`` that is not a mapping are
    warned about by name; a list-shaped pool's names are held with no
    endpoint, so their values are refused everywhere."""
    from delfin.agent import credential_read
    monkeypatch.setattr(credentialed_http, "_WARNED", set())
    settings = net["home"] / ".delfin_settings.json"
    settings.write_text("{not json")
    credentialed_http.held_names()
    assert "cannot be read" in caplog.text
    orphan = "r47-fake-listed-pool-not-a-credential"
    monkeypatch.setattr(credential_read, "read_credential",
                        lambda name, **kw: {**FAKE, "R47_LISTED": orphan}.get(name, ""))
    settings.write_text(json.dumps({"agent": {"swarm": {"key_pool": ["R47_LISTED", ""]}}}))
    assert ("R47_LISTED", "") in credentialed_http.held_names()
    assert "not a mapping" in caplog.text
    with pytest.raises(credentialed_http.Refused):
        credentialed_http.send(net["url"] + "/m", timeout_s=2, api_key=orphan)
    settings.write_text(json.dumps({"agent": {"swarm": {"key_pool": {
        "kit": ["KIT_TOOLBOX_API_KEY", " ", "R47_LISTED"]}}}}))
    names = credentialed_http.held_names()
    assert names.count(("KIT_TOOLBOX_API_KEY", "kit")) == 1 and ("", "kit") not in names
