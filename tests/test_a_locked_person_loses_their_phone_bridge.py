"""delfin-accounts keeps each person's own phone messenger bridge in step.

The real scripts/pi/delfin_accounts.sh on the fake box of
test_each_person_can_have_an_account_of_their_own (stubbed useradd,
systemctl, runuser ...), with the messenger's bridge template present:

* ``add`` gives the person their phone folder and their own bridge
  (delfin-messenger-bridge@NAME: a drop-in with THEIR home, enabled,
  started);
* ``lock`` and ``remove`` stop and disable that bridge BEFORE the person's
  processes are killed (systemd would start a killed bridge again), remove
  its drop-in, and unpair the person's phones through the gateway's own CLI
  (``revoke --account NAME``, as the gateway's user); nobody else's bridge
  or phones are touched;
* ``unlock`` starts the bridge again (the phone is paired anew);
* ``bridges`` (pi_messenger.sh, delfin-deploy) starts every active
  person's and stops every locked person's;
* without the messenger nothing of this happens.
"""
from __future__ import annotations

import pathlib

from test_each_person_can_have_an_account_of_their_own import _box, _run

# The gateway's CLI, run through runuser with a clean environment: the log
# path is written into it.
GW = '''#!/usr/bin/env bash
echo "gateway $*" >> "{log}"
'''


def _messenger(tmp_path, fake, env):
    units = tmp_path / "units"
    units.mkdir()
    (units / "delfin-messenger-bridge@.service").write_text("[Service]\nUser=%i\n")
    gw = tmp_path / "gw-python"
    gw.write_text(GW.format(log=fake / "log"))
    gw.chmod(0o755)
    with open(fake / "passwd", "a") as fh:
        fh.write(f"delfin-gw:x:999:999::{tmp_path / 'gw'}:/usr/sbin/nologin\n")
    env.update(MESSENGER_UNIT_DIR=str(units), MESSENGER_GATEWAY_PYTHON=str(gw),
               MESSENGER_STATE_DIR=str(tmp_path / "gw"))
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
