"""Every agent start gets the shared installation's security environment.

Found 2026-12-01: in accounts mode the delfin-accounts block (MCP isolation,
sandbox keys, settings defaults) sits in each person's ``.bashrc`` behind the
interactive guard, and sshd starts non-interactive commands. The SSH door set
the values itself, so its agent ran with the box's cage — every other
non-interactive start (cron, a timer, a script over ssh) missed them, because
nothing in ``delfin-agent``'s own start read the shared root's ``agent.env``.

The fix: ``cli.main`` calls ``delfin.agent.install_env.shared_install_env``
before parser work — the same one reader the door now calls (item 2), so the
guarantee holds for interactive, non-interactive and service starts alike, in
both Pi modes: the shared root is named the same way in both (the venv's
parent), so the identical start path covers both; the modes differ only in
which root that is on a deployed box.

These tests drive the real entry point, ``cli.main`` — not the helper.
"""
from __future__ import annotations

import os
import sys

import pytest

from delfin.agent import cli as agent_cli


def _shared_root(tmp_path):
    """A fixture shared installation (as the Pi tests build one): root's
    agent.env with the box's cage plus two lines it must never apply."""
    root = tmp_path / "opt-delfin"
    root.mkdir()
    (root / "agent.env").write_text(
        "# root's\n"
        "export DELFIN_AGENT_SANDBOX=auto\n"
        "export DELFIN_MCP_ISOLATION=builtin\n"
        "export PLAYWRIGHT_BROWSERS_PATH=/opt/delfin/ms-playwright\n"
        "export LD_PRELOAD=/tmp/evil.so\n"
        "export DELFIN_AGENT_SANDBOX_NETWORK=$(id)\n", encoding="utf-8")
    (root / "settings-defaults.json").write_text("{}", encoding="utf-8")
    return root


def _clean_env():
    """An ``env -i``-style start: nothing of the security keys is in it —
    the state of a cron job or a forced command, not a login shell."""
    return {k: v for k, v in os.environ.items() if k not in (
        "DELFIN_MCP_ISOLATION", "DELFIN_AGENT_SANDBOX", "DELFIN_AGENT_SANDBOX_NETWORK",
        "PLAYWRIGHT_BROWSERS_PATH", "LD_PRELOAD", "DELFIN_SETTINGS_DEFAULTS")}


def _start(cli_args=("--version",)):
    """Start DELFIN through the product entry point; argparse's --version
    ends the start after parser work (SystemExit), which is exactly the
    point the security environment must already be in place."""
    with pytest.raises(SystemExit) as exc:
        agent_cli.main(list(cli_args))
    assert exc.value.code == 0


def test_a_non_interactive_start_gets_the_box_security_environment(tmp_path, monkeypatch):
    """On main the reader module does not exist, so this fails before the
    start; with the module but without the call in cli.main it fails on the
    first assertion (measured by removing the call). Green here: the start
    applies root's agent.env —
    allow-listed keys only, a plain value only, the defaults path included."""
    root = _shared_root(tmp_path)
    env = _clean_env()
    monkeypatch.setattr(os, "environ", env)   # the start writes os.environ: a private copy
    monkeypatch.setattr("delfin.agent.install_env._root_file", lambda path: True)
    monkeypatch.setattr(sys, "prefix", str(root / ".venv"))
    _start()
    assert os.environ["DELFIN_MCP_ISOLATION"] == "builtin"
    assert os.environ["DELFIN_AGENT_SANDBOX"] == "auto"
    assert os.environ["PLAYWRIGHT_BROWSERS_PATH"] == "/opt/delfin/ms-playwright"
    assert os.environ["DELFIN_SETTINGS_DEFAULTS"] == str(root / "settings-defaults.json")
    assert "LD_PRELOAD" not in os.environ              # not on the allow-list
    assert "DELFIN_AGENT_SANDBOX_NETWORK" not in os.environ   # not a plain value


def test_a_value_already_in_the_environment_wins(tmp_path, monkeypatch):
    """Passes on BOTH sides of the moved lines' behaviour (the door had it;
    the start must keep it): what the person's shell set is not overwritten."""
    root = _shared_root(tmp_path)
    env = _clean_env()
    env["DELFIN_AGENT_SANDBOX"] = "bwrap"
    monkeypatch.setattr(os, "environ", env)
    monkeypatch.setattr("delfin.agent.install_env._root_file", lambda path: True)
    monkeypatch.setattr(sys, "prefix", str(root / ".venv"))
    _start()
    assert os.environ["DELFIN_AGENT_SANDBOX"] == "bwrap"


@pytest.mark.parametrize("module", ["supervisor", "worker"])
def test_a_service_started_without_cli_main_gets_it_too(tmp_path, monkeypatch, module):
    """The agent service's supervisor (a systemd unit's or an sbatch
    script's ExecStart) and its worker are started with ``-m``, not through
    cli.main. Each reads the box's security environment before parser work:
    --help ends the start there, and the keys must already be set."""
    import importlib
    entry = importlib.import_module(f"delfin.agent.service.{module}")
    root = _shared_root(tmp_path)
    monkeypatch.setattr(os, "environ", _clean_env())
    monkeypatch.setattr("delfin.agent.install_env._root_file", lambda path: True)
    monkeypatch.setattr(sys, "prefix", str(root / ".venv"))
    with pytest.raises(SystemExit) as exc:
        entry.main(["--help"])
    assert exc.value.code == 0
    assert os.environ["DELFIN_MCP_ISOLATION"] == "builtin"
    assert os.environ["DELFIN_SETTINGS_DEFAULTS"] == str(root / "settings-defaults.json")
    assert "LD_PRELOAD" not in os.environ


@pytest.mark.skipif(os.name == "nt" or getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="needs POSIX ownership and a non-root user")
def test_an_installation_that_is_not_roots_sets_nothing(tmp_path, monkeypatch):
    """Passes on BOTH sides: a person's own installation (their files, not
    root's — the _root_file rule unpatched) gives the start nothing, and the
    start itself proceeds normally."""
    root = _shared_root(tmp_path)
    env = _clean_env()
    monkeypatch.setattr(os, "environ", env)
    monkeypatch.setattr(sys, "prefix", str(root / ".venv"))
    _start()
    assert "DELFIN_MCP_ISOLATION" not in os.environ
    assert "DELFIN_SETTINGS_DEFAULTS" not in os.environ
