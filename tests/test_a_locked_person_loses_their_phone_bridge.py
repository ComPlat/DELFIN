"""delfin-accounts keeps each person's own phone messenger bridge in step.

The real scripts/pi/delfin_accounts.sh on the fake box of
test_each_person_can_have_an_account_of_their_own (stubbed useradd,
systemctl, runuser ...), with the messenger's bridge template present:

* ``add`` gives the person their phone folder and their own bridge
  (delfin-messenger-bridge@NAME: a drop-in with THEIR home, enabled,
  started);
* ``lock`` and ``remove`` stop and disable that bridge BEFORE the person's
  processes are killed (systemd would start a killed bridge again), remove
  its drop-in and its socket directory (no process of the person can bind a
  socket there afterwards), then unpair the person's phones through the
  gateway's own CLI (``revoke --account NAME``, as the gateway's user);
  nobody else's bridge or phones are touched;
* a missing gateway or a failed revoke is said loudly and makes ``lock`` and
  ``remove`` fail -- after every other step of theirs ran; only "no phone
  was paired" (revoke's NONE_PAIRED) is no error;
* ``unlock`` starts the bridge again (the phone is paired anew);
* ``bridges`` (pi_messenger.sh, delfin-deploy) starts every active
  person's and stops every locked person's;
* without the messenger nothing of this happens.
"""
from __future__ import annotations

import pathlib
import re

from test_each_person_can_have_an_account_of_their_own import ACCOUNTS, _box, _run

# The gateway's CLI, run through runuser with a clean environment: the log
# path and its exit code are written into it.
GW = '''#!/usr/bin/env bash
echo "gateway $*" >> "{log}"
exit {code}
'''


def _messenger(tmp_path, fake, env, code=0):
    units = tmp_path / "units"
    units.mkdir()
    (units / "delfin-messenger-bridge@.service").write_text("[Service]\nUser=%i\n")
    gw = tmp_path / "gw-python"
    gw.write_text(GW.format(log=fake / "log", code=code))
    gw.chmod(0o755)
    with open(fake / "passwd", "a") as fh:
        fh.write(f"delfin-gw:x:999:999::{tmp_path / 'gw'}:/usr/sbin/nologin\n")
    run = tmp_path / "run"
    (run / "delfin-account-start").mkdir(parents=True)
    env.update(MESSENGER_UNIT_DIR=str(units), MESSENGER_GATEWAY_PYTHON=str(gw),
               MESSENGER_STATE_DIR=str(tmp_path / "gw"), MESSENGER_BRIDGE_RUN=str(run),
               MESSENGER_ACCOUNT_STARTS=str(run / "delfin-account-start"))
    return units


def _log(fake):
    return (fake / "log").read_text().splitlines()


def test_a_new_person_gets_their_own_bridge_with_their_own_home(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    units = _messenger(tmp_path, fake, env)
    r = _run(script, env, "add", "anna", "--no-invite")
    assert r.returncode == 0, r.stderr
    home = fake / "home" / "anna"
    dropin = (units / "delfin-messenger-bridge@anna.service.d" / "10-account.conf").read_text()
    assert f"ReadWritePaths={home}\n" in dropin
    assert f"Environment=DELFIN_MESSENGER_WORKSPACES={home}/DELFIN-Handy\n" in dropin
    assert (home / "DELFIN-Handy").is_dir()
    log = _log(fake)
    assert "systemctl enable delfin-messenger-bridge@anna.service" in log
    assert "systemctl restart delfin-messenger-bridge@anna.service" in log


def test_locking_stops_the_bridge_first_and_unpairs_only_that_persons_phones(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    units = _messenger(tmp_path, fake, env)
    for name in ("anna", "ben"):
        assert _run(script, env, "add", name, "--no-invite").returncode == 0
    (fake / "log").write_text("")
    r = _run(script, env, "lock", "anna")
    assert r.returncode == 0, r.stderr
    log = _log(fake)
    stop = log.index("systemctl disable --now delfin-messenger-bridge@anna.service")
    assert stop < log.index("pkill -KILL -u anna")
    assert any(line.startswith("gateway -I -m delfin.messenger revoke --account anna") for line in log)
    assert not (units / "delfin-messenger-bridge@anna.service.d").exists()
    # ben: untouched
    assert not any("@ben" in line or "--account ben" in line for line in log)
    assert (units / "delfin-messenger-bridge@ben.service.d" / "10-account.conf").is_file()
    # unlock: the bridge again, no phone comes back by itself
    (fake / "log").write_text("")
    assert _run(script, env, "unlock", "anna").returncode == 0
    log = _log(fake)
    assert "systemctl restart delfin-messenger-bridge@anna.service" in log
    assert not any("gateway" in line for line in log)


def test_removing_a_person_stops_their_bridge_and_unpairs_their_phones(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    units = _messenger(tmp_path, fake, env)
    assert _run(script, env, "add", "anna", "--no-invite").returncode == 0
    (fake / "log").write_text("")
    _run(script, env, "remove", "anna", "--keep-home")
    log = _log(fake)
    assert "systemctl disable --now delfin-messenger-bridge@anna.service" in log
    assert any(line.startswith("gateway -I -m delfin.messenger revoke --account anna") for line in log)
    assert not (units / "delfin-messenger-bridge@anna.service.d").exists()


def test_bridges_starts_the_active_and_stops_the_locked(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    _messenger(tmp_path, fake, env)
    for name in ("anna", "ben"):
        assert _run(script, env, "add", name, "--no-invite").returncode == 0
    assert _run(script, env, "lock", "anna").returncode == 0
    (fake / "log").write_text("")
    r = _run(script, env, "bridges")
    assert r.returncode == 0, r.stderr
    log = _log(fake)
    assert "systemctl disable --now delfin-messenger-bridge@anna.service" in log
    assert "systemctl restart delfin-messenger-bridge@ben.service" in log
    assert "systemctl restart delfin-messenger-bridge@anna.service" not in log


def test_without_the_messenger_no_bridge_is_made(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    env["MESSENGER_UNIT_DIR"] = str(tmp_path / "no-units")
    env["MESSENGER_GATEWAY_PYTHON"] = str(tmp_path / "no-gateway")
    assert _run(script, env, "add", "anna", "--no-invite").returncode == 0
    assert _run(script, env, "lock", "anna").returncode == 0
    assert not any("messenger" in line or "gateway" in line for line in _log(fake))
    assert not pathlib.Path(tmp_path / "no-units").exists()


def _socket_dir(tmp_path, name):
    sock_dir = tmp_path / "run" / f"delfin-messenger-bridge-{name}"
    sock_dir.mkdir()
    (sock_dir / "messenger.sock").write_text("")
    return sock_dir


def test_locking_kills_the_processes_before_the_phones_and_removes_the_socket_directory(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    _messenger(tmp_path, fake, env)
    for name in ("anna", "ben"):
        assert _run(script, env, "add", name, "--no-invite").returncode == 0
    anna, ben = _socket_dir(tmp_path, "anna"), _socket_dir(tmp_path, "ben")
    (fake / "log").write_text("")
    r = _run(script, env, "lock", "anna")
    assert r.returncode == 0, r.stderr
    log = _log(fake)
    stop = log.index("systemctl disable --now delfin-messenger-bridge@anna.service")
    kill = log.index("pkill -KILL -u anna")
    revoke = next(i for i, line in enumerate(log) if "revoke --account anna" in line)
    assert stop < kill < revoke
    assert not anna.exists()                             # the directory, not only the socket
    assert (ben / "messenger.sock").exists()


def test_a_missing_gateway_is_loud_and_the_lock_still_runs_to_the_end(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    units = _messenger(tmp_path, fake, env)
    assert _run(script, env, "add", "anna", "--no-invite").returncode == 0
    (tmp_path / "gw-python").unlink()
    (fake / "log").write_text("")
    r = _run(script, env, "lock", "anna")
    assert r.returncode != 0
    assert "NOT unpaired" in r.stderr and "phones unpaired" not in r.stdout
    log = _log(fake)
    assert "systemctl disable --now delfin-messenger-bridge@anna.service" in log
    assert "pkill -KILL -u anna" in log
    assert ":1:" in next(line for line in (fake / "shadow").read_text().splitlines()
                         if line.startswith("anna:"))    # locked all the same
    assert not (units / "delfin-messenger-bridge@anna.service.d").exists()


def test_a_failed_revoke_is_no_phone_unpaired(tmp_path):
    fake, script, env, _, _ = _box(tmp_path)
    _messenger(tmp_path, fake, env, code=1)              # e.g. a store that fails its check
    assert _run(script, env, "add", "anna", "--no-invite").returncode == 0
    (fake / "log").write_text("")
    r = _run(script, env, "lock", "anna")
    assert r.returncode != 0
    assert "NOT unpaired" in r.stderr and "no paired phone" not in r.stdout
    assert "pkill -KILL -u anna" in _log(fake)
    userdel = pathlib.Path(env["STUB_BIN"]) / "userdel"
    userdel.write_text('#!/usr/bin/env bash\necho "userdel $*" >> "$FAKE/log"\n')
    userdel.chmod(0o755)
    r = _run(script, env, "remove", "anna", "--keep-home")
    assert r.returncode != 0 and "NOT unpaired" in r.stderr
    assert "userdel anna" in _log(fake)                  # the removal itself still ran


def test_nothing_paired_is_no_error(tmp_path):
    from delfin.messenger.__main__ import NONE_PAIRED
    assert re.search(r"^GW_NONE_PAIRED=(\d+)$", ACCOUNTS.read_text(), re.M).group(1) == str(NONE_PAIRED)
    fake, script, env, _, _ = _box(tmp_path)
    _messenger(tmp_path, fake, env, code=NONE_PAIRED)
    assert _run(script, env, "add", "anna", "--no-invite").returncode == 0
    r = _run(script, env, "lock", "anna")
    assert r.returncode == 0, r.stderr
    assert "no paired phone" in r.stdout and "NOT unpaired" not in r.stderr
