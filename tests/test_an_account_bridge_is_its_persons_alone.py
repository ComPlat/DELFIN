"""An account person's bridge serves only the gateway, and only for them.

Measured with real files, real Unix sockets and real processes of this uid
(the two-account run on Linux users is scripts/pi/messenger_accounts_realrun.sh):

* the router uses an account's bridge only when its directory is a real
  directory of that account's uid, closed to others, and only when the
  process listening on the socket runs as that uid (SO_PEERCRED);
* the gateway's own uid is never taken for an account;
* nothing in the routing opens anything but AF_UNIX sockets, and the units
  written for the accounts listen on no port;
* a person's dashboard finds their own bridge for /pair, and says what is
  wrong when it does not run (no more "not running" while it runs);
* the account starter starts only the service of a request file's OWNER,
  only for an active person; a locked account (expiry reached) is none;
* an account bridge without a running agent service keeps serving and asks
  for the service to be started, instead of exiting.
"""
from __future__ import annotations

import asyncio
import os
import socket
import subprocess
import threading
from pathlib import Path

import pytest

from delfin.messenger import accounts, activation, people
from delfin.messenger.bridge_client import BridgeDown

pytestmark = pytest.mark.skipif(not hasattr(os, "getuid"), reason="POSIX uids")


def _serve_once(path: Path, reply: bytes = b'{"ok": true}\n'):
    server = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    server.bind(str(path))
    server.listen(4)

    def loop():
        while True:
            try:
                conn, _ = server.accept()
            except OSError:
                return
            try:
                with conn:
                    conn.recv(8192)
                    conn.sendall(reply)
            except OSError:
                continue                    # a client that left at once
    threading.Thread(target=loop, daemon=True).start()
    return server


@pytest.fixture
def short_tmp():
    import shutil
    import tempfile
    path = Path(tempfile.mkdtemp(prefix="dab-", dir="/tmp"))
    yield path
    shutil.rmtree(path, ignore_errors=True)


def test_the_directory_must_be_the_accounts_own_and_closed(short_tmp):
    router = accounts.Bridges(None, short_tmp)
    good = short_tmp / "delfin-messenger-bridge-x"
    good.mkdir(mode=0o750)
    os.chmod(good, 0o2750)
    assert router._directory_ok(good, os.getuid())
    assert not router._directory_ok(good, os.getuid() + 1)          # another uid's
    os.chmod(good, 0o2755)
    assert not router._directory_ok(good, os.getuid())              # open to others
    link = short_tmp / "delfin-messenger-bridge-y"
    link.symlink_to(good)
    os.chmod(good, 0o2750)
    assert not router._directory_ok(link, os.getuid())              # a link, never followed


def test_the_listener_must_run_as_the_account(short_tmp):
    path = short_tmp / "messenger.sock"
    server = _serve_once(path)
    try:
        with pytest.raises(BridgeDown):
            accounts.PeerCheckedClient(path, os.getuid() + 1).ask({"cmd": "status"})
        assert accounts.PeerCheckedClient(path, os.getuid()).ask({"cmd": "status"}) == {"ok": True}
    finally:
        server.close()


def test_the_gateways_own_uid_is_never_an_account(short_tmp):
    (short_tmp / "delfin-messenger-bridge-me").mkdir(mode=0o750)
    router = accounts.Bridges(None, short_tmp, active=lambda n: os.getuid())
    assert router.bridge_of("me") is None
    with pytest.raises(BridgeDown):
        router.ask({"cmd": "status", "person": "acct:me"})


def test_an_account_command_never_falls_back_to_the_service_accounts_bridge(short_tmp):
    class Legacy:
        asked = []

        def ask(self, command):
            self.asked.append(command)
            return {"ok": True}
    legacy = Legacy()
    router = accounts.Bridges(legacy, short_tmp, active=lambda n: None)
    for person in ("acct:ghost", "acct:", "acct:../x"):
        with pytest.raises(BridgeDown):
            router.ask({"cmd": "sessions", "person": person})
    assert not legacy.asked
    router.ask({"cmd": "sessions", "person": "anna"})               # people mode: the service account's
    assert legacy.asked == [{"cmd": "sessions", "person": "anna"}]


def test_the_routing_opens_only_unix_sockets(short_tmp, monkeypatch):
    sock_dir = short_tmp / "delfin-messenger-bridge-x"
    sock_dir.mkdir(mode=0o750)
    server = _serve_once(sock_dir / "messenger.sock", b'{"requests": []}\n')
    families = []
    real = socket.socket

    class Recording(real):
        def __init__(self, family=-1, *a, **kw):
            families.append(family)
            super().__init__(family, *a, **kw)
    monkeypatch.setattr(socket, "socket", Recording)
    try:
        router = accounts.Bridges(None, short_tmp, active=lambda n: os.getuid())
        router._uid_of = lambda n: os.getuid()
        # the gateway's own uid is refused (above); here the listener is this uid
        router.bridge_of = lambda n: accounts.PeerCheckedClient(sock_dir / "messenger.sock", os.getuid())
        assert router.ask({"cmd": "pairing", "action": "poll"}) == {"requests": []}
    finally:
        server.close()
    assert families and set(families) == {socket.AF_UNIX}


def _render(tmp_path, script, monkeypatch):
    """The account units pi_messenger.sh writes, rendered by its own functions."""
    src = (Path(__file__).resolve().parents[1] / "scripts" / "pi" / script).read_text()
    head = src.split("# --- main ---")[0]
    conf = tmp_path / "accounts.conf"
    conf.write_text("DELFIN_SHARED_ROOT=/opt/delfin\n")
    body = head.replace('[ "$(id -u)" = "0" ] || die "run as root"', ":")
    stub = tmp_path / "render.sh"
    stub.write_text(body + "\nGW_USER=root\naccount_bridge_unit; echo ===; account_start_unit; echo ===;"
                    " account_start_path_unit; echo ===; account_start_tmpfiles; echo ===; gateway_unit\n")
    env = {**os.environ, "DELFIN_ACCOUNTS_CONF": str(conf), "MESSENGER_UNIT_DIR": str(tmp_path / "units"),
           "MESSENGER_OS_RELEASE": str(tmp_path / "os-release"), "MESSENGER_SERVICE_HOME": str(tmp_path / "svc")}
    (tmp_path / "os-release").write_text("ID=ubuntu\nVERSION_ID=24.04\n")
    out = subprocess.run(["bash", str(stub)], capture_output=True, text=True, env=env, check=False)
    assert out.returncode == 0, out.stderr
    return out.stdout.split("===\n")


@pytest.mark.skipif(os.uname().machine not in {"x86_64", "aarch64"}, reason="pinned platforms")
def test_the_account_units_listen_on_no_port_and_run_as_the_person(tmp_path, monkeypatch):
    bridge, starter, path, tmpfiles, gateway = _render(tmp_path, "pi_messenger.sh", monkeypatch)
    assert "User=%i" in bridge and "RestrictAddressFamilies=AF_UNIX\n" in bridge
    assert "install -d -m 2750 -o %i -g root /run/delfin-messenger-bridge-%i" in bridge
    assert "ExecCondition=+" in bridge and "may-bridge %i" in bridge
    assert "ExecStart=/opt/delfin/.venv/bin/python -m delfin.agent.service.bridge" in bridge
    assert "10-account.conf" in bridge
    assert "RestrictAddressFamilies=AF_UNIX\n" in starter and "start-accounts /run/delfin-account-start /opt/delfin" in starter
    assert "d /run/delfin-account-start 1730 root delfin-people" in tmpfiles
    for unit in (bridge, starter, path):
        for word in ("ListenStream", "ListenDatagram", "--chat-server-port", "AF_INET"):
            assert word not in unit
    assert "DELFIN_MESSENGER_ACCOUNT_BRIDGES=/run" in gateway


# -- a person's dashboard: /pair finds their own bridge ------------------------------------


@pytest.fixture
def host(tmp_path, monkeypatch, short_tmp):
    template = tmp_path / "delfin-messenger-bridge@.service"
    template.write_text("[Unit]\n")
    monkeypatch.setattr(activation, "ACCOUNT_UNIT", str(template))
    monkeypatch.setattr(activation, "PROVISIONED_UNIT", str(tmp_path / "none.service"))
    monkeypatch.setattr(activation, "PROVISIONED_SOCKET", str(tmp_path / "svc" / "messenger.sock"))
    monkeypatch.delenv("DELFIN_MESSENGER_SOCKET", raising=False)
    monkeypatch.setenv(accounts.ROOT_ENV, str(short_tmp))
    import pwd
    name = pwd.getpwuid(os.getuid()).pw_name
    own = short_tmp / f"delfin-messenger-bridge-{name}"
    own.mkdir(mode=0o750)
    return name, own


def test_a_persons_dashboard_finds_their_own_running_bridge(host):
    name, own = host
    server = _serve_once(own / "messenger.sock")
    try:
        assert activation.messenger_running()
        assert activation.pairing_unavailable() == ""
    finally:
        server.close()


def test_a_persons_stopped_bridge_is_named_as_theirs(host):
    name, own = host
    text = activation.pairing_unavailable()
    assert f"delfin-messenger-bridge@{name}" in text and "Your own" in text
    assert text != activation.STOPPED


def test_another_accounts_bridge_is_not_reported_as_stopped(tmp_path, monkeypatch):
    if os.getuid() == 0:
        pytest.skip("root enters every directory")
    closed = tmp_path / "svc"
    closed.mkdir()
    os.chmod(closed, 0o000)
    try:
        monkeypatch.setattr(activation, "ACCOUNT_UNIT", str(tmp_path / "no-template"))
        monkeypatch.setattr(activation, "PROVISIONED_UNIT", str(tmp_path / "bridge.service"))
        (tmp_path / "bridge.service").write_text("[Unit]\n")
        monkeypatch.setattr(activation, "PROVISIONED_SOCKET", str(closed / "messenger.sock"))
        monkeypatch.setattr(activation, "_own_account_socket", lambda: None)
        monkeypatch.delenv("DELFIN_MESSENGER_SOCKET", raising=False)
        text = activation.pairing_unavailable()
        assert "another account" in text and text != activation.STOPPED
    finally:
        os.chmod(closed, 0o700)


# -- the account starter -------------------------------------------------------------------


def _me():
    import pwd
    return pwd.getpwuid(os.getuid()).pw_name


def test_the_starter_starts_only_the_request_files_owner(tmp_path):
    starts = tmp_path / "starts"
    starts.mkdir()
    me = _me()
    (starts / f"start-{me}").write_text("")
    (starts / "start-someoneelse").write_text("")     # my file, another's name
    (starts / "start-linked").symlink_to(starts / f"start-{me}")
    ran = []
    uids = {me: os.getuid(), "someoneelse": os.getuid() + 7, "linked": os.getuid()}

    def run(argv, **kw):
        ran.append(argv)
        return subprocess.CompletedProcess(argv, 0)
    done = people.start_accounts_requested(starts, Path("/opt/delfin"), run=run, active=uids.get)
    assert done == [me]
    assert len(ran) == 1 and f"--uid={os.getuid()}" in ran[0] and f"--unit=delfin-account-{me}" in ran[0]
    assert "/opt/delfin/.venv/bin/python" in ran[0] and "delfin.agent.service.supervisor" in ran[0]
    assert not list(starts.iterdir())                 # every request consumed


def test_an_inactive_or_locked_account_is_never_started(tmp_path):
    starts = tmp_path / "starts"
    starts.mkdir()
    (starts / f"start-{_me()}").write_text("")
    ran = []
    assert people.start_accounts_requested(starts, Path("/opt/delfin"), run=lambda a, **k: ran.append(a),
                                           active=lambda n: None) == []
    assert not ran


def test_a_locked_account_reads_as_expired(tmp_path):
    shadow = tmp_path / "shadow"
    shadow.write_text("anna:!:20000:0:99999:7:::\nben:!:20000:0:99999:7::1:\n")
    assert not people._shadow_expired("anna", shadow=shadow, today=20400)
    assert people._shadow_expired("ben", shadow=shadow, today=20400)
    assert people._shadow_expired("ghost", shadow=shadow, today=20400)          # unknown: locked
    assert people._shadow_expired("anna", shadow=tmp_path / "missing")         # unreadable: locked


# -- the account bridge without a running agent service ------------------------------------


def test_an_account_bridge_asks_for_its_service_and_keeps_serving(short_tmp, monkeypatch):
    from delfin.agent.service.bridge import Bridge, ServiceStarting
    starts = short_tmp / "starts"
    starts.mkdir()
    monkeypatch.setenv(people.ACCOUNT_STARTS_ENV, str(starts))
    monkeypatch.setattr(people, "START_WAIT_S", 0.2)
    bridge = Bridge(allowed_uid=os.getuid() + 1, service_path=short_tmp / "rt" / "agent.sock")
    bridge.OWN_SERVICE_LOOK_S = 0.05
    sock = short_tmp / "b.sock"

    async def run():
        task = asyncio.create_task(bridge.serve(sock))
        await asyncio.sleep(0.4)
        assert not task.done(), task                 # no service: still serving
        assert sock.exists()
        reply = await bridge._run_one({"cmd": "sessions"})
        assert reply.get("starting") is True, reply
        task.cancel()
        await asyncio.gather(task, return_exceptions=True)
    asyncio.run(run())
    for _ in range(50):
        if (starts / f"start-{_me()}").exists():
            break
        import time
        time.sleep(0.02)
    assert (starts / f"start-{_me()}").exists()
    assert oct(os.stat(starts / f"start-{_me()}").st_mode & 0o777) == "0o600"


def test_without_the_account_mode_a_missing_service_is_still_an_error(short_tmp, monkeypatch):
    from delfin.agent.service.bridge import Bridge
    monkeypatch.delenv(people.ACCOUNT_STARTS_ENV, raising=False)
    bridge = Bridge(allowed_uid=os.getuid() + 1, service_path=short_tmp / "rt" / "agent.sock")
    with pytest.raises(OSError):
        bridge._client()
