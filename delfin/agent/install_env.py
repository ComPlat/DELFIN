"""The shared installation's security environment, read by every agent start.

Found 2026-12-01: in accounts mode the delfin-accounts block (MCP isolation,
sandbox keys, settings defaults) sits in each person's ``.bashrc`` behind the
interactive guard, and sshd starts non-interactive commands. The SSH door
set the values itself (``remote_gate.shared_install_env``), so its agent ran
with the box's cage — but any other non-interactive start (cron, a scheduled
job, a script over ssh, a service) still missed them, and ran without MCP
isolation.

This module is the ONE reader of the shared installation's ``agent.env``:
``cli.main`` calls it before parser work, and the agent service's
supervisor and worker, which a systemd unit or an sbatch script start without
``cli.main``, call it first thing too; so every start — interactive,
non-interactive, service, door — gets the same security environment in both
Pi modes (people mode and accounts mode). The door calls the same function.

What a shared installation's agent.env may set: the agent's cage and the
box's tool settings, as a person's login shell gets them.
"""

from __future__ import annotations

import os
import re
import stat
import sys
from pathlib import Path
from typing import Optional

#: What a shared installation's agent.env may set: the agent's cage and the
#: box's tool settings, as a person's login shell gets them.
_AGENT_ENV_KEYS = frozenset({
    "DELFIN_AGENT_SANDBOX", "DELFIN_AGENT_SANDBOX_NETWORK", "DELFIN_AGENT_SANDBOX_TIMEOUT",
    "DELFIN_MCP_ISOLATION", "PLAYWRIGHT_BROWSERS_PATH", "DELFIN_QM_TOOLS_ROOT",
})
_ENV_LINE_RE = re.compile(r"export ([A-Z_]+)=(\S*)")
_ENV_VALUE_RE = re.compile(r"[A-Za-z0-9_./:-]*")


def _root_file(path: Path) -> bool:
    """A plain file of root's that no one else may change."""
    try:
        st = path.lstat()
    except OSError:
        return False
    return stat.S_ISREG(st.st_mode) and st.st_uid == 0 and not st.st_mode & 0o022


def shared_install_env(root: Optional[Path] = None) -> dict:
    """What a person's login shell gives DELFIN in the one-account-per-person
    layout, applied by the agent's own start (``cli.main``) and by the door,
    which run without the login shell.

    sshd runs a forced command in a non-interactive shell, and the shell
    block of delfin-accounts sits behind ``.bashrc``'s interactive guard.
    Without this the agent would run without the box's MCP isolation and its
    defaults — the door used to set them for itself alone, and every other
    non-interactive start missed them. Only root's files of the installation
    the agent runs from (``<root>/agent.env``, ``<root>/settings-defaults.json``,
    root = the venv's parent), only the keys above, and a value already in
    the environment wins. Returns what was set."""
    if root is None:
        root = Path(sys.prefix).resolve().parent
    applied: dict = {}
    env_file = root / "agent.env"
    if _root_file(env_file):
        for line in env_file.read_text(encoding="utf-8", errors="replace").splitlines():
            m = _ENV_LINE_RE.fullmatch(line.strip())
            if not m or m.group(1) not in _AGENT_ENV_KEYS or m.group(1) in os.environ:
                continue
            value = m.group(2).strip("'\"")
            if _ENV_VALUE_RE.fullmatch(value):
                os.environ[m.group(1)] = applied[m.group(1)] = value
    defaults = root / "settings-defaults.json"
    if "DELFIN_SETTINGS_DEFAULTS" not in os.environ and _root_file(defaults):
        os.environ["DELFIN_SETTINGS_DEFAULTS"] = applied["DELFIN_SETTINGS_DEFAULTS"] = str(defaults)
    return applied
