"""``/pair`` says what happened, whichever side fails.

Real bridge and gateway code with a fake SimpleX daemon (the rig of
test_every_person_pairs_their_own_phone). Each case ended silently, or with
"No answer from the messenger gateway. Is it running?" while it was:

* a second /pair: the first one's wait ended later and closed the door (and
  the panel) of the new one;
* a request that broke in the gateway (SimpleX timed out) was used up and
  never answered; three of them hid the next request for 15 minutes;
* a pairing that could not be started raised into the button's callback;
* a bridge that did not answer the poll was skipped without a log line;
* a socket file nobody listens on counted as a running messenger;
* a session of the agent service (``/pair`` in the terminal window) was
  taken for an agent's process, always.
"""
from __future__ import annotations

import asyncio
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

import pytest

from _messenger_people_rig import Account
from conftest import child_env
from delfin.agent import security_events
from delfin.agent.approval_guard import ENV_MARKER
from delfin.agent.service import supervisor
from delfin.messenger import accounts, activation, pairing, store
from delfin.messenger.bridge_client import BridgeDown

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def acct(tmp_path, monkeypatch):
    security_events.clear()
    monkeypatch.setattr(pairing, "_unavailable", lambda: "")
    # The door asks who connects; both ends are this process here.
    monkeypatch.setattr(supervisor, "_peer_pid", lambda sock: os.getpid())
    monkeypatch.setattr(pairing, "_OPEN", {})
    yield Account(tmp_path, monkeypatch)
    security_events.clear()


def _pair(acct, shown, threads, *, timeout=10.0, args=""):
    def spawn(fn):
        threads.append(threading.Thread(target=fn, daemon=True))
        threads[-1].start()
    return pairing.session_command(args, requester="dashboard:t", show=shown.append, spawn=spawn,
                                   directory=acct.pairing_dir("anna"), timeout=timeout)


def _until(what, seconds=8.0):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if what():
            return True
        time.sleep(0.05)
    return False


def test_a_second_pair_keeps_its_own_door_and_qr_code(acct):
    first, second, threads = [], [], []
    _pair(acct, first, threads)
    acct.round()
    assert _until(lambda: any("simplex:/" in t for t in first))
    made = acct.daemon.new_invitation

    async def slow():
        await asyncio.sleep(0.8)            # the first wait sees "cancelled" meanwhile
        return await made()
    acct.daemon.new_invitation = slow
    _pair(acct, second, threads)
    acct.round()
    assert _until(lambda: any("simplex:/" in t for t in second)), second
    assert not threads[0].is_alive()
    assert not any("cancelled" in t for t in first), "the old wait would clear the new QR code"
    assert store.invitations()


def test_a_wait_that_runs_out_leaves_a_newer_pairing_alone(acct):
    shown, threads = [], []
    _pair(acct, shown, threads, timeout=0.5)
    time.sleep(0.2)
    _pair(acct, shown, threads, timeout=10)
    threads[0].join(5)
    acct.round()
    assert _until(lambda: any("simplex:/" in t for t in shown)), shown


def test_a_request_that_breaks_in_the_gateway_is_answered(acct, capsys):
    async def broken():
        raise TimeoutError("simplex:/invitation#SECRET timed out")
    acct.daemon.new_invitation = broken
    shown, threads = [], []
    _pair(acct, shown, threads, timeout=3)
    acct.round()
    threads[0].join(5)
    assert shown and "gateway failed at this request" in shown[0], shown
    err = capsys.readouterr().err
    assert "TimeoutError" in err and "SECRET" not in err


def test_open_requests_never_hide_a_new_one(acct):
    path = acct.pairing_dir("anna")
    for i in range(pairing.POLL_PER_PERSON):
        pairing.submit("pair", {"nonce_sha": "a" * 64, "door": "/gone", "pid": 1}, directory=path)
    waiting = pairing.collect(path)
    for item in waiting:
        pairing.mark_picked_up(path, item["id"])
    new = pairing.submit("phones", {}, directory=path)
    assert new in [i["id"] for i in pairing.collect(path)[:pairing.POLL_PER_PERSON]]


def test_the_person_is_told_which_side_did_not_answer(acct):
    shown, threads = [], []
    _pair(acct, shown, threads, timeout=0.3)
    threads[0].join(5)
    assert "nothing picked the request up" in shown[0]
    assert not list(acct.pairing_dir("anna").glob("req-*")), "a request nobody waits for is withdrawn"
    # Read by the bridge, never answered.
    _pair(acct, shown, threads, timeout=0.3)
    acct.client.ask({"cmd": "pairing", "action": "poll"})
    threads[1].join(5)
    assert "has the request but did not answer" in shown[1]


def test_a_pairing_that_cannot_start_says_so(acct, monkeypatch):
    def unsafe(directory=None):
        raise RuntimeError("/tmp/delfin-1 is not a plain directory")
    monkeypatch.setattr(pairing, "_door_dir", unsafe)
    assert "not a plain directory" in _pair(acct, [], [])


def test_a_request_that_cannot_be_written_closes_its_door(acct, monkeypatch):
    def full(*a, **k):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(pairing, "_write", full)
    assert "No space left" in _pair(acct, [], [])
    assert not list(acct.runtime["anna"].glob("pair-*.sock"))


def test_a_request_written_while_the_directory_is_read_is_kept(acct):
    path = acct.pairing_dir("anna")
    rid = pairing.submit("phones", {}, directory=path)
    assert [i["id"] for i in pairing.collect(path, now=time.time() - 1)] == [rid]
    # The control: one from the far future is no request.
    assert not pairing.collect(path, now=time.time() - 3600)
    assert not (path / f"req-{rid}.json").exists()


def test_a_bridge_left_out_of_the_poll_is_logged_once(tmp_path, capsys):
    (tmp_path / "delfin-messenger-bridge-anna").mkdir(mode=0o750)

    class Down:
        def __init__(self, path, uid):
            pass

        def ask(self, command):
            raise BridgeDown("no")
    router = accounts.Bridges(None, tmp_path, active=lambda n: os.getuid(), client=Down)
    router.bridge_of = lambda name: Down(None, 0)
    for _ in range(3):
        assert router.ask({"cmd": "pairing", "action": "poll"}) == {"requests": []}
    said = capsys.readouterr().err
    assert said.count("pairing requests of anna: not read") == 1


@pytest.mark.skipif(not os.path.exists("/proc/net/unix"), reason="Linux")
def test_a_socket_nobody_listens_on_is_no_messenger(monkeypatch):
    short = Path(tempfile.mkdtemp(prefix="dp-", dir="/tmp"))
    try:
        path = short / "messenger.sock"
        monkeypatch.setattr(activation, "_bridge_sockets", lambda: [str(path)])
        server = socket.socket(socket.AF_UNIX)
        server.bind(str(path))
        server.listen(1)
        assert activation.messenger_running()
        server.close()                                   # killed: the file stays
        assert path.exists() and not activation.messenger_running()
    finally:
        shutil.rmtree(short, ignore_errors=True)


def test_the_protected_terminal_chat_names_the_ways_that_work(acct, monkeypatch):
    from types import SimpleNamespace

    from delfin.agent import process_guard, repl_commands
    monkeypatch.setattr(process_guard, "is_protected", lambda: True)
    said = repl_commands._pair(SimpleNamespace(session_id="s", engine=None), "").output
    assert "delfin-agent messenger pair" in said
    assert not acct.pairing_dir("anna").exists() or not list(acct.pairing_dir("anna").glob("req-*"))


# -- the terminal window's session, with real processes ------------------------------

#: Stands for the agent service: serves agent.sock and starts one worker.
_SERVICE = """
import os, socket, subprocess, sys
where = os.path.join(os.environ['DELFIN_RUNTIME_DIR'], f'delfin-{os.getuid()}')
os.makedirs(where, mode=0o700, exist_ok=True)
s = socket.socket(socket.AF_UNIX); s.bind(os.path.join(where, 'agent.sock')); s.listen(8)
env = {k: v for k, v in os.environ.items() if k != 'DELFIN_AGENT_SESSION'}
p = subprocess.Popen([sys.executable, '-c', sys.argv[1], 'delfin.agent.service.worker'], env=env)
sys.exit(p.wait())
"""
_ASKER = """
import sys
from delfin.agent import process_guard
process_guard.protect('tui session')
from delfin.messenger import pairing
rid = pairing.begin('session:x'); print(rid, flush=True)
sys.stdin.readline()
print(repr(pairing.read(rid, 'session:x')), flush=True)
"""
#: The same process started by a command of that worker.
_BELOW = "import subprocess, sys; sys.exit(subprocess.call([sys.executable, '-c', %r, " \
         "'delfin.agent.service.worker']))" % _ASKER
_BRIDGE = """
import json, sys
from delfin.messenger import pairing
from delfin.agent.service import rundir
print(json.dumps(pairing.answer(pairing.directory(), sys.argv[1],
      {'state': 'offered', 'link': 'simplex:/x', 'expires': 0}, door_root=rundir.runtime_dir())))
"""


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="Linux")
@pytest.mark.parametrize("asker, marker, served", [(_ASKER, "", True), (_BELOW, "", False), (_ASKER, "1", False)],
                         ids=["the session itself", "a command below it", "a service an agent started"])
def test_only_the_services_own_session_gets_the_link(tmp_path, asker, marker, served):
    short = tempfile.mkdtemp(prefix="dp-", dir="/tmp")
    env = child_env(tmp_path)
    env.update(DELFIN_RUNTIME_DIR=short, PYTHONPATH=str(REPO))
    env.pop("DELFIN_PROCESS_GUARD", None)              # the suite switches it off; it is the point here
    service = subprocess.Popen(
        [sys.executable, "-c", _SERVICE, asker, "delfin.agent.service.supervisor"],
        env={**env, **({ENV_MARKER: marker} if marker else {})}, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    try:
        rid = service.stdout.readline().strip()
        done = subprocess.run([sys.executable, "-c", _BRIDGE, rid], env=env, capture_output=True,
                              text=True, timeout=60)
        assert json.loads(done.stdout)["delivered"] is served, done.stderr
        out, _ = service.communicate("\n", timeout=30)
        assert ("simplex:/x" in out) is served
        if not served:
            assert "an agent may not" in out
    finally:
        service.kill()
        service.wait()
        shutil.rmtree(short, ignore_errors=True)
