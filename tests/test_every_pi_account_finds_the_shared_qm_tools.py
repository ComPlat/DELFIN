"""Every account of a shared Pi installation finds the QM tools.

Measured on the Pi on 2026-12-01: xtb and crest were installed into the
install account's own ~/.delfin/qm_tools (0700). Every person's agent
answered "xtb: command not found", while the deploy's smoke test, run as
the install account, reported xtb ok. In the one-account layout the
install account and the working account were the same, so it never showed.

One copy for everyone, as the browsers already are: pi_install.sh installs
into $ROOT/qm_tools in the shared layout and its own status check and
smoke test look there; delfin-deploy names it in root's agent.env, which
every person's login shell loads; the Claude Code door takes it too.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
INSTALL = (ROOT / "scripts/pi/pi_install.sh").read_text(encoding="utf-8")
DEPLOY = (ROOT / "scripts/pi/delfin_deploy.sh").read_text(encoding="utf-8")


def _qm_root_lines() -> str:
    """The lines of pi_install.sh that decide the layout and the QM root."""
    start = INSTALL.index("SHARED=0\n")
    shared = INSTALL[start:INSTALL.index("\n", INSTALL.index('case "$ROOT/" in', start)) + 1]
    qm = INSTALL[INSTALL.index('PI_QM_ROOT="$HOME/.delfin/qm_tools"'):]
    qm = qm[:qm.index("\nfi\n") + 4]
    return shared + qm


def _run(tmp_path, root: Path, home: Path) -> str:
    script = f'ROOT={root}\n' + _qm_root_lines() + 'echo "root=$PI_QM_ROOT env=${DELFIN_QM_TOOLS_ROOT:-}"\n'
    env = {**child_env(tmp_path), "HOME": str(home)}
    return subprocess.run(["bash", "-c", script], env=env, capture_output=True, text=True,
                          timeout=30, check=True).stdout.strip()


def test_the_shared_layout_installs_and_checks_one_copy_for_everyone(tmp_path):
    home, shared = tmp_path / "var-lib-delfin-install", tmp_path / "opt-delfin"
    home.mkdir()
    shared.mkdir()
    assert _run(tmp_path, shared, home) == f"root={shared}/qm_tools env={shared}/qm_tools"


def test_the_one_account_layout_keeps_its_own_copy(tmp_path):
    home = tmp_path / "home-delfin"
    (home / "delfin").mkdir(parents=True)
    assert _run(tmp_path, home / "delfin", home) == f"root={home}/.delfin/qm_tools env="


def test_the_deploy_names_the_shared_copy_in_roots_agent_env():
    body = DEPLOY[DEPLOY.index("root_agent_env() {"):]
    body = body[:body.index("\n}\n")]
    assert "export DELFIN_QM_TOOLS_ROOT=$ROOT/qm_tools" in body
    assert "grep -q '^export DELFIN_QM_TOOLS_ROOT=' \"$f\"" in body


def test_the_door_takes_the_qm_root_from_roots_agent_env(tmp_path, monkeypatch):
    from delfin.agent import remote_gate as gate
    root = tmp_path / "opt-delfin"
    root.mkdir()
    (root / "agent.env").write_text("export DELFIN_QM_TOOLS_ROOT=/opt/delfin/qm_tools\n")
    monkeypatch.setattr("delfin.agent.install_env._root_file", lambda path: True)
    env = {k: v for k, v in os.environ.items() if k != "DELFIN_QM_TOOLS_ROOT"}
    monkeypatch.setattr(gate.os, "environ", env)
    applied = gate.shared_install_env(root)
    assert applied.get("DELFIN_QM_TOOLS_ROOT") == "/opt/delfin/qm_tools"
    assert env["DELFIN_QM_TOOLS_ROOT"] == "/opt/delfin/qm_tools"


def test_the_agents_shell_finds_delfins_qm_tools_after_the_persons_own(tmp_path, monkeypatch):
    """The agent's shell gets DELFIN's QM tool folder at the END of PATH:
    "xtb" by name works, and a person's own xtb (earlier on PATH) wins."""
    from delfin.agent import api_client as A
    qm = tmp_path / "opt-delfin" / "qm_tools"
    (qm / "bin").mkdir(parents=True)
    (qm / "bin" / "xtb").write_text("#!/bin/sh\necho shared-xtb\n")
    (qm / "bin" / "xtb").chmod(0o755)
    own = tmp_path / "own-bin"
    own.mkdir()
    monkeypatch.setenv("DELFIN_QM_TOOLS_ROOT", str(qm))
    monkeypatch.setenv("PATH", f"{own}:/usr/bin:/bin")
    path = A._scrubbed_bash_env()["PATH"].split(os.pathsep)
    assert str(qm / "bin") in path
    assert path.index(str(own)) < path.index(str(qm / "bin")), "the person's own PATH comes first"
    found = subprocess.run(["bash", "-c", "xtb"], env={"PATH": os.pathsep.join(path)},
                           capture_output=True, text=True, timeout=30)
    assert found.stdout.strip() == "shared-xtb"


def test_the_install_account_may_write_the_shared_qm_folder():
    """The shared root is root's: the folder must be made for the install
    account, in the bootstrap and before every build (an existing box)."""
    boot = (ROOT / "scripts/pi/pi_bootstrap.sh").read_text(encoding="utf-8")
    assert "for d in src .venv python ms-playwright qm_tools .install; do" in boot
    build = DEPLOY[DEPLOY.index("build_and_finish() {"):]
    build = build[:build.index("\n}\n")]
    made = build.index('install -d -m 755 -o "$INSTALLER" -g "$INSTALLER" "$ROOT/qm_tools"')
    assert made < build.index('pi_install.sh" shared-build')


def test_xtb_is_installed_unless_the_file_is_where_everyone_looks():
    """The status check of the xtb group is the file in PI_QM_ROOT, not
    DELFIN's resolver: that also finds the install account's own copy, and
    the shared one was never made."""
    loop = INSTALL[INSTALL.index("install_optional_groups() {"):]
    loop = loop[:loop.index("\n}\n")]
    assert '[[ -x "$PI_QM_ROOT/bin/xtb" ]] && ! qm_outdated && continue' in loop
    xtb_branch = loop[loop.index('if [[ "$g" == xtb ]]; then'):loop.index("else")]
    assert "group_status" not in xtb_branch


def test_the_shared_qm_tools_are_writable_by_the_install_account_alone():
    """Every account runs xtb from the shared folder; conda leaves its files
    group-writable, so the install step takes group and other write away."""
    src = (ROOT / "scripts" / "pi" / "pi_install.sh").read_text()
    body = src[src.index("install_xtb_group() {"):]
    body = body[:body.index("\n}\n")]
    assert 'chmod -R go-w "$PI_QM_ROOT"' in body
