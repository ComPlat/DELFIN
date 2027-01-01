"""The stand-in installer reads its exit code only once it is there.

``install.go`` is created by a truncating write: the file exists before its
bytes land.  The installer's handshake used to test existence (``-f``), so a
reader that woke in that window ran ``exit ""`` and bash answered 2 -- the
install read as ``failed`` under load (run 50825708526, shard 2, where
``install_ends(0)`` returned ``failed`` instead of ``complete``).

The script under test is the one the batch tests run, driven here through a
real bash, with the gap made deterministic: the file is present and empty
when the installer starts, and gets its code 0.2 s later.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tests"))

from test_a_batch_waits_for_its_install_without_holding_the_turn import (  # noqa: E402
    _FAKE_INSTALLER,
)


def test_the_installer_waits_for_the_code_and_not_for_the_empty_file(tmp_path):
    state = tmp_path / "state"
    state.mkdir()
    script = tmp_path / "installer.sh"
    script.write_text(_FAKE_INSTALLER, encoding="utf-8")
    script.chmod(0o755)
    (state / "install.go").write_text("")          # created, content not yet there
    env = {"FAKE_STATE": str(state), "PATH": "/usr/bin:/bin", "HOME": str(tmp_path)}
    proc = subprocess.Popen(["bash", str(script)], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    # The handshake comes after the installer's own `nice` sleep; wait for
    # that to have finished, so the empty file is what the loop meets.
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline:
        try:
            if (state / "install.nice").read_text().strip():
                break
        except OSError:
            pass
        time.sleep(0.02)
    time.sleep(0.2)
    assert proc.poll() is None, "the installer exited on the empty file"
    (state / "install.go").write_text("0")
    out, err = proc.communicate(timeout=10)
    assert proc.returncode == 0, f"exit {proc.returncode}: {err}"
