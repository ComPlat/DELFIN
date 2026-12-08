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
* the account starter starts only the service of a request file's OWNER
  (its uid, never the name in the file name), only for an active person; a
  locked account (expiry reached) is none; every entry is removed, a
  directory included, so nothing a person leaves there wakes the starter
  again and again;
* a person's start request is a new file of theirs (O_EXCL, a random name):
  no entry another person leaves in the directory can block it;
* the service account's bridge never reports a pairing request for an
  account person;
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
    # stopped: the socket directory goes, not only the socket
    assert "ExecStopPost=+/bin/rm -rf --one-file-system /run/delfin-messenger-bridge-%i\n" in bridge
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


def _users(monkeypatch, *entries):
    """A user database of ``(name, uid)`` entries, for pwd's two lookups."""
    import pwd
    rows = [pwd.struct_passwd((name, "x", uid, uid, "", f"/srv/people/{name}", "/bin/bash"))
            for name, uid in entries]

    def by_uid(uid):
        for row in rows:
            if row.pw_uid == uid:
                return row
        raise KeyError(uid)

    def by_name(name):
        for row in rows:
            if row.pw_name == name:
                return row
        raise KeyError(name)
    monkeypatch.setattr(pwd, "getpwuid", by_uid)
    monkeypatch.setattr(pwd, "getpwnam", by_name)


def _starter(starts, active):
    ran = []

    def run(argv, **kw):
        ran.append(argv)
        return subprocess.CompletedProcess(argv, 0)
    done = people.start_accounts_requested(starts, Path("/opt/delfin"), run=run, active=active)
    return done, ran


def test_the_starter_starts_the_request_files_owner_whatever_the_name(tmp_path, monkeypatch):
    starts = tmp_path / "starts"
    starts.mkdir()
    me = os.getuid()
    # anna is this uid; ben is a real, active second person with a uid of his own
    _users(monkeypatch, ("anna", me), ("ben", me + 7))
    (starts / "start-ben").write_text("")               # anna's file, ben's name
    (starts / "start-anna-1f2e").write_text("")         # anna's request as the bridge names it
    done, ran = _starter(starts, {"anna": me, "ben": me + 7}.get)
    assert done == ["anna"]
    assert len(ran) == 1 and f"--uid={me}" in ran[0] and "--unit=delfin-account-anna" in ran[0]
    assert "--working-directory=/srv/people/anna" in ran[0]
    assert "/opt/delfin/.venv/bin/python" in ran[0] and "delfin.agent.service.supervisor" in ran[0]
    assert not any("ben" in arg for arg in ran[0])
    assert not list(starts.iterdir())                   # every request consumed


def test_a_file_of_a_uid_whose_name_is_another_uids_starts_nothing(tmp_path, monkeypatch):
    starts = tmp_path / "starts"
    starts.mkdir()
    me = os.getuid()
    _users(monkeypatch, ("anna", me))
    (starts / "start-anna-1f2e").write_text("")
    # the user database names this uid anna, but the active person anna is another uid
    done, ran = _starter(starts, {"anna": me + 7}.get)
    assert done == [] and not ran
    assert not list(starts.iterdir())


def test_only_a_plain_file_is_a_request(tmp_path, monkeypatch):
    starts = tmp_path / "starts"
    starts.mkdir()
    me = os.getuid()
    _users(monkeypatch, ("anna", me))
    target = tmp_path / "elsewhere"
    target.write_text("")
    (starts / "start-anna-link").symlink_to(target)     # this uid's link
    os.mkfifo(starts / "start-anna-fifo")               # this uid's fifo
    done, ran = _starter(starts, {"anna": me}.get)
    assert done == [] and not ran
    assert not list(starts.iterdir()) and target.is_file()


def test_a_directory_in_the_start_directory_is_removed_and_starts_nothing(tmp_path, monkeypatch):
    starts = tmp_path / "starts"
    starts.mkdir()
    me = os.getuid()
    _users(monkeypatch, ("anna", me), ("ben", me + 7))
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "keep").write_text("kept")
    squat = starts / "start-x"
    (squat / "deeper").mkdir(parents=True)
    (squat / "file").write_text("")
    (squat / "deeper" / "file").write_text("")
    (squat / "out").symlink_to(outside)                 # never followed
    (starts / "start-ben").mkdir()                      # a squat on a name
    (starts / "start-anna").write_text("")              # a real request beside them
    done, ran = _starter(starts, {"anna": me, "ben": me + 7}.get)
    assert done == ["anna"] and len(ran) == 1
    # nothing stays to wake the path unit (PathExistsGlob=.../start-*) again
    assert not list(starts.iterdir())
    assert (outside / "keep").read_text() == "kept"


def test_a_request_is_a_new_file_no_entry_left_there_blocks(short_tmp, monkeypatch):
    import fnmatch
    import re
    import secrets
    starts = short_tmp / "starts"
    starts.mkdir()
    monkeypatch.setenv(people.ACCOUNT_STARTS_ENV, str(starts))
    me = _me()
    target = short_tmp / "target"
    # What another person could leave: the old fixed name as a directory,
    # and a link on the first random name this request tries.
    (starts / f"start-{me}").mkdir()
    (starts / f"start-{me}-aaaa").symlink_to(target)
    tokens = iter(["aaaa", "bbbb"])
    monkeypatch.setattr(secrets, "token_hex", lambda n=None: next(tokens))
    assert people.request_account_start()
    made = starts / f"start-{me}-bbbb"
    info = os.lstat(made)
    assert os.path.isfile(made) and not os.path.islink(made)
    assert info.st_uid == os.getuid() and oct(info.st_mode & 0o777) == "0o600"
    assert not target.exists()                          # the link was not followed
    assert (starts / f"start-{me}-aaaa").is_symlink()
    # the starter's path unit still sees the request
    src = (Path(__file__).resolve().parents[1] / "scripts" / "pi" / "pi_messenger.sh").read_text()
    glob = re.search(r"PathExistsGlob=/run/delfin-account-start/(\S+)", src).group(1)
    assert fnmatch.fnmatchcase(made.name, glob)


def test_a_request_that_finds_every_name_taken_says_so(short_tmp, monkeypatch):
    import secrets
    starts = short_tmp / "starts"
    starts.mkdir()
    monkeypatch.setenv(people.ACCOUNT_STARTS_ENV, str(starts))
    (starts / f"start-{_me()}-aaaa").write_text("")
    monkeypatch.setattr(secrets, "token_hex", lambda n=None: "aaaa")
    why: list = []
    assert not people.request_account_start(why)
    assert why and "taken" in why[0]
    assert [p.name for p in starts.iterdir()] == [f"start-{_me()}-aaaa"]


def test_an_active_account_is_a_member_with_a_real_uid_and_no_expiry(tmp_path, monkeypatch):
    import grp
    import pwd
    users = {"anna": 1500, "ben": 1501, "sys": 999}
    monkeypatch.setattr(pwd, "getpwnam", lambda n: pwd.struct_passwd(
        (n, "x", users[n], users[n], "", f"/srv/people/{n}", "/bin/bash")))
    groups = {"delfin-people": ["anna", "sys"], "other": ["ben"]}
    monkeypatch.setattr(grp, "getgrnam", lambda g: grp.struct_group((g, "x", 900, groups[g])))
    shadow = tmp_path / "shadow"
    shadow.write_text("anna:!:20000:0:99999:7:::\nben:!:20000:0:99999:7:::\nsys:!:20000:0:99999:7:::\n")
    assert people.active_account("anna", shadow=shadow) == 1500
    assert people.active_account("ben", shadow=shadow) is None             # not in the group
    assert people.active_account("ben", group="other", shadow=shadow) == 1501
    assert people.active_account("ghost", shadow=shadow) is None           # no such user
    assert people.active_account("sys", shadow=shadow) is None             # a system uid
    assert people.active_account("anna", group="nogroup", shadow=shadow) is None
    shadow.write_text("anna:!:20000:0:99999:7::1:\n")                     # locked: expiry reached
    assert people.active_account("anna", shadow=shadow) is None
    assert people.active_account("anna", shadow=None) == 1500              # the gateway's view
    assert people.active_account("anna", shadow=tmp_path / "missing") is None
    assert people.active_account("anna", shadow=tmp_path) is None          # unreadable
    shadow.write_text("ben:!:20000:0:99999:7:::\n")                       # no entry: locked
    assert people.active_account("anna", shadow=shadow) is None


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
        if list(starts.glob(f"start-{_me()}-*")):
            break
        import time
        time.sleep(0.02)
    made = list(starts.glob(f"start-{_me()}-*"))
    assert made and all(oct(os.stat(m).st_mode & 0o777) == "0o600" for m in made)


def test_the_service_accounts_bridge_never_speaks_for_an_account_person(short_tmp):
    class Legacy:
        def ask(self, command):
            return {"requests": [{"id": "r1", "person": ""}, {"id": "r2", "person": "anna"},
                                 {"id": "r3", "person": "acct:dirk"}, {"id": "r4", "person": "acct:"}]}
    found = accounts.Bridges(Legacy(), short_tmp, active=lambda n: None).ask(
        {"cmd": "pairing", "action": "poll"})
    assert [item["id"] for item in found["requests"]] == ["r1", "r2"]


def test_without_the_account_mode_a_missing_service_is_still_an_error(short_tmp, monkeypatch):
    from delfin.agent.service.bridge import Bridge
    monkeypatch.delenv(people.ACCOUNT_STARTS_ENV, raising=False)
    bridge = Bridge(allowed_uid=os.getuid() + 1, service_path=short_tmp / "rt" / "agent.sock")
    with pytest.raises(OSError):
        bridge._client()


# -- the real run on a test host -----------------------------------------------------------


def test_the_real_run_refuses_a_host_with_its_test_users_and_deletes_nobody(tmp_path):
    """messenger_accounts_realrun.sh deletes its test users with their homes;
    a host that has one of those names already is refused before anything
    is set up or cleaned up. Run here with the root check, the host paths
    and every system tool replaced: nothing on this host is read or touched."""
    src = (Path(__file__).resolve().parents[1] / "scripts" / "pi" / "messenger_accounts_realrun.sh").read_text()
    for old, new in (('[[ $EUID -eq 0 ]] || die "run as root"', ": stubbed-root-check"),
                     ("/etc/delfin/accounts.conf", str(tmp_path / "accounts.conf")),
                     ("UNIT_DIR=/etc/systemd/system", f"UNIT_DIR={tmp_path / 'units'}")):
        assert old in src, old
        src = src.replace(old, new)
    script = tmp_path / "realrun.sh"
    script.write_text(src)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "log"
    log.write_text("")
    for tool in ("userdel", "useradd", "groupdel", "groupadd", "systemctl", "pkill", "rm", "getent",
                 "install", "cp", "chown", "chmod", "find", "ln", "uv"):
        (bin_dir / tool).write_text(f'#!/usr/bin/env bash\necho "{tool} $*" >> "{log}"\n'
                                    '[[ "$1" == is-system-running ]] && echo running\n'
                                    f'[[ "{tool}" != uv ]]\n')        # uv fails: the run stops early
        (bin_dir / tool).chmod(0o755)
    # a host where dtanna is a real person
    (bin_dir / "id").write_text(f'#!/usr/bin/env bash\necho "id $*" >> "{log}"\n[[ "$1" == dtanna ]]\n')
    (bin_dir / "id").chmod(0o755)
    env = {"PATH": f"{bin_dir}:/usr/bin:/bin", "HOME": str(tmp_path), "DELFIN_REALRUN_TEST_HOST": "1",
           "UV": str(bin_dir / "uv"), "LANG": "C.UTF-8"}
    out = subprocess.run(["bash", str(script)], capture_output=True, text=True, env=env, timeout=60)
    done = log.read_text()
    assert "userdel" not in done and "pkill" not in done and "rm " not in done, done
    assert out.returncode == 100, out.stdout + out.stderr
    assert "dtanna exists already" in out.stderr
