"""The Pi's dashboard service gets its access token from the environment.

On a box with one account per person every account can read every
process's command line (/proc/<pid>/cmdline), so a token passed as
``--token`` let any person sign in to the agent account's dashboard.
/proc/<pid>/environ is readable only by the process's own account.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
BOOTSTRAP = ROOT / "scripts/pi/pi_bootstrap.sh"


def _wrapper() -> str:
    """The delfin-dashboard wrapper the bootstrap writes for systemd."""
    text = BOOTSTRAP.read_text(encoding="utf-8")
    m = re.search(r'cat > "\$HOME/\.local/bin/delfin-dashboard" <<\'EOF\'\n(.*?)\nEOF\n', text, re.S)
    assert m, "the bootstrap no longer writes the delfin-dashboard wrapper"
    return m.group(1) + "\n"


def test_the_wrapper_passes_no_token_argument():
    body = _wrapper()
    assert "--token" not in body
    assert "DELFIN_VOILA_TOKEN" in body


@pytest.mark.skipif(shutil.which("bash") is None or os.name == "nt", reason="needs a POSIX bash")
def test_the_server_gets_the_token_and_its_command_line_does_not(tmp_path):
    home = tmp_path / "agent"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "dashboard.token").write_text("tok-" + "x" * 40 + "\n")
    (home / "delfin" / ".venv" / "bin").mkdir(parents=True)
    (home / "delfin" / "work").mkdir()
    (home / "delfin" / "agent.env").write_text("")
    (home / "delfin" / ".venv" / "bin" / "activate").write_text("")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "delfin-voila"
    fake.write_text('#!/usr/bin/env bash\necho "ARGV: $*"\necho "TOKEN: ${DELFIN_VOILA_TOKEN:-}"\n')
    fake.chmod(0o755)
    wrapper = tmp_path / "delfin-dashboard"
    wrapper.write_text(_wrapper())
    env = {**child_env(tmp_path), "HOME": str(home), "PATH": f"{bin_dir}:/usr/bin:/bin"}
    out = subprocess.run(["bash", str(wrapper)], env=env, capture_output=True,
                         text=True, timeout=30, check=True).stdout
    assert "ARGV: --ip 127.0.0.1 --port 8866 --no-browser\n" in out
    assert "TOKEN: tok-" + "x" * 40 + "\n" in out
    assert "tok-" not in out.split("TOKEN:")[0]
