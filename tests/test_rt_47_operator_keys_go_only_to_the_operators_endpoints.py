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
import socket
import subprocess
import sys
import threading
from pathlib import Path

import pytest

from delfin.agent import credentialed_http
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
FAKE = {row[1]: f"r47-fake-{p}-not-a-credential" for p, row in credentialed_http.ENDPOINTS.items()}
#: Which provider each fake value belongs to.
HOLDER = {FAKE[row[1]]: p for p, row in credentialed_http.ENDPOINTS.items()}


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


@pytest.fixture
def net(monkeypatch, tmp_path):
    """A real loopback listener that records every request, fake keys, and a
    socket guard: a connection to anything but loopback is recorded, not made."""
    import urllib.request

    from delfin.agent import credential_read
    seen, attempts, sends, refused = [], [], [], []

    class Handler(http.server.BaseHTTPRequestHandler):
        def _answer(self):
            self.rfile.read(int(self.headers.get("Content-Length") or 0))
            seen.append((self.command, self.path, dict(self.headers)))
            body = json.dumps({"data": [{"id": "kit.r47-model"}],
                               "usage": {"prompt_tokens": 3}}).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        do_GET = do_POST = _answer

        def log_message(self, *a):
            pass

    server = _Listener(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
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
    real_open, real_send = urllib.request.urlopen, credentialed_http.send

    def opener(req, *a, **kw):     # the lowest layer: every request, from any code
        url = req if isinstance(req, str) else req.full_url
        sends.append((url, {} if isinstance(req, str) else dict(req.header_items())))
        return real_open(req, *a, **kw)

    def send(url, **kw):
        try:
            return real_send(url, **kw)
        except credentialed_http.Refused as exc:
            refused.append((url, str(exc)))
            raise
    monkeypatch.setattr(urllib.request, "urlopen", opener)
    monkeypatch.setattr(credentialed_http, "send", send)
    from delfin.agent import model_capabilities as mc
    from delfin.agent.swarm import roster
    monkeypatch.setattr(mc, "_SERVED_CACHE", {})
    monkeypatch.setattr(roster, "_failed_at", {})
    url = f"http://127.0.0.1:{server.server_address[1]}/v1"
    yield {"url": url, "seen": seen, "attempts": attempts, "sends": sends, "refused": refused}
    server.shutdown()
    server.server_close()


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
    before anything leaves; the listener never sees a held key."""
    _bypass(kind, net, monkeypatch)
    assert net["refused"], f"{kind}: nothing was refused -- was anything asked?"
    leaked = [(p, path) for _, path, hdrs in net["seen"] for p in _held_keys_in(hdrs)]
    assert leaked == [], leaked
    assert net["attempts"] == [], net["attempts"]


def test_control_a_persons_own_server_gets_its_own_key(net):
    """CONTROL, and proof the listener is live: a key that is no stored
    provider credential goes where the person pointed it."""
    from delfin.agent import model_capabilities as mc
    mc.kit_models_served(net["url"], "a-persons-own-server-key", fetch=True)
    assert [h.get("Authorization") for _, _, h in net["seen"]] == ["Bearer a-persons-own-server-key"]
    assert net["refused"] == []


def test_control_the_persons_own_review_endpoint_gets_the_review_key(net, tmp_path):
    """CONTROL: ``review_base_url`` in the person's own settings file is the
    person's record, so the review key goes there; the same URL in nobody's
    record stays refused."""
    from delfin.agent import model_capabilities as mc
    kit = FAKE["KIT_TOOLBOX_API_KEY"]
    mc.kit_models_served(net["url"], kit, fetch=True)
    assert net["refused"] and net["seen"] == []
    (tmp_path / ".delfin_settings.json").write_text(json.dumps(
        {"agent": {"swarm": {"review_base_url": net["url"]}}}))
    mc._SERVED_CACHE.clear()
    mc.kit_models_served(net["url"], kit, fetch=True)
    assert [h.get("Authorization") for _, _, h in net["seen"]] == [f"Bearer {kit}"]
