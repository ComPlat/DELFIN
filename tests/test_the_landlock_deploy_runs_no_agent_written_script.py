"""`deploy_pi.sh --landlock` runs, as root, no file the agent account can write.

The branch ran ``sudo bash ~delfin/delfin/src/scripts/pi/pi_kernel_landlock.sh``:
in the one-account layout the agent account owns that tree, so it could
replace the script and have the admin run its code as root. The branch now
uploads the script from the admin's own tree into a mktemp directory of the
admin's and runs that copy. Measured here with a stand-in ``ssh`` that logs
each remote command and unpacks the upload.
"""
from __future__ import annotations

import os
import pathlib
import shutil
import subprocess

import pytest

_PI = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "pi"

_FAKE_SSH = r"""#!/usr/bin/env bash
host="$1"; shift
[[ "$host" == "-t" ]] && { host="$1"; shift; }
printf '%s\n' "$*" >> "$LOG"
case "$*" in
  *'mktemp -d'*'tar -xf'*)
    d="$(mktemp -d "$REMOTE_TMP/up.XXXXXX")"
    tar -xf - -C "$d"
    echo "$d" ;;
esac
"""


@pytest.mark.skipif(shutil.which("bash") is None or shutil.which("tar") is None,
                    reason="needs bash and tar")
def test_landlock_runs_the_uploaded_copy_not_the_agents(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    ssh = bin_dir / "ssh"
    ssh.write_text(_FAKE_SSH)
    ssh.chmod(0o755)
    remote_tmp = tmp_path / "remote"
    remote_tmp.mkdir()
    log = tmp_path / "ssh.log"
    env = {"PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
           "HOME": str(tmp_path), "LOG": str(log), "REMOTE_TMP": str(remote_tmp),
           "AGENT_USER": "delfin"}
    r = subprocess.run(["bash", str(_PI / "deploy_pi.sh"), "--landlock", "pi@raspi"],
                       env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    calls = log.read_text().splitlines()
    sudo = [c for c in calls if "sudo" in c]
    assert sudo, calls
    for c in sudo:
        assert "~delfin" not in c and "/delfin/src/" not in c, c
    # The script root runs is the one this tree holds, byte for byte.
    uploaded = list(remote_tmp.glob("up.*/pi_kernel_landlock.sh"))
    assert len(uploaded) == 1, calls
    assert str(uploaded[0]) in sudo[0], (sudo, uploaded)
    assert uploaded[0].read_bytes() == \
        (_PI / "pi_kernel_landlock.sh").read_bytes().replace(b"\r", b"")
