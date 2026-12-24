"""No test installs a package into a real environment.

Finding A2-F01: with the on/off switches of ``installer.switch_env``
inverted (mutant P6-M4), one installer test ran the real AI-tools installer,
whose ``"$DELFIN_PYTHON" -m pip install`` put 108 packages into the shared
environment running the suite. The guard is tests/hermetic_install_guard.py,
installed for the whole session by tests/conftest.py.

Input: install commands as a product or a test would spawn them, and the
inverted switch planted into the real installer path.
Output: an install outside a temporary directory is refused at the spawn
(recorded, so the test that did it fails); a child installer inherits
package managers that are told to stay offline; the suite interpreter's
site-packages does not change.

Nothing here can install anything even without the guard: every real pip
call is ``--dry-run`` into a ``--target`` under tmp_path, of a name that is
not a package, and the spawn check runs on argv only.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

import external_agent_guard
import hermetic_install_guard as G
import spawn_hooks
from delfin import installer

PROBE = "delfin-hermetic-probe-not-a-package"


def _stand_in(directory: Path, name: str, text: str = "#!/bin/sh\nexit 0\n") -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / name
    path.write_text(text)
    path.chmod(0o755)
    return path


#: An interpreter outside any temporary directory on every host (it need not
#: exist: a program the guard cannot place counts as the host's).
HOST_PY = "/usr/bin/python3"

REFUSED = [
    [HOST_PY, "-m", "pip", "install", "requests"],
    [HOST_PY, "-I", "-m", "pip", "install", "-U", "numpy"],
    [HOST_PY, "-m", "pip", "uninstall", "-y", "numpy"],
    ["micromamba", "install", "-y", "-n", "base", "xtb"],
    ["conda", "create", "-y", "-p", "/opt/somewhere", "python"],
    ["npm", "install", "-g", "typescript"],
    ["bash", "-c", f"cd . && {HOST_PY} -m pip install rxnmapper"],
    ["bwrap", "--ro-bind", "/", "/", "bash", "-lc", f"{HOST_PY} -m pip install x"],
    f"{HOST_PY} -m pip install molsimplify; echo done",
]


@pytest.mark.parametrize("argv", REFUSED, ids=lambda a: str(a)[:60])
def test_an_install_into_a_real_environment_is_named(argv):
    assert G.refusal(argv, cwd=os.path.expanduser("~"), env={"PATH": os.environ["PATH"]})


def test_an_install_into_a_temporary_place_or_through_a_stand_in_is_not(tmp_path):
    fake = tmp_path / "fakebin"
    pip = _stand_in(fake, "pip")
    mamba = _stand_in(fake, "micromamba")
    venv = tmp_path / "venv"
    (venv / "bin").mkdir(parents=True)
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n")
    os.symlink(sys.executable, venv / "bin" / "python")
    env = {"PATH": f"{fake}{os.pathsep}{os.environ['PATH']}"}
    for argv in (
        [sys.executable, "-m", "pip", "install", "--target", str(tmp_path / "site"), "x"],
        [sys.executable, "-m", "pip", "install", "--dry-run", "x"],
        [str(venv / "bin" / "python"), "-m", "pip", "install", "x"],
        [str(pip), "install", "x"],
        ["pip", "install", "x"],
        [str(mamba), "create", "-y", "-n", "base", "xtb"],
        ["micromamba", "install", "-y", "xtb"],
        ["env", "MAMBA_NO_BANNER=1", "conda", "create", "-y", "-p", str(tmp_path / "env"), "xtb"],
        ["npm", "install", "three"],
        ["bash", "-c", f"{sys.executable} -m pip install --target {tmp_path}/s x"],
        [sys.executable, "-m", "pip", "list"],
        ["git", "commit", "-m", "pip install"],
        ["bash", "-c", "echo pip install x"],
        ["bash", "-c", '"$UV" pip install --python "$PY" x'],      # not literal
    ):
        assert G.refusal(argv, cwd=str(tmp_path), env=env) is None, argv


def test_a_spawned_install_is_refused_and_fails_the_test(tmp_path):
    """Through the real ``subprocess.run``: refused before the child starts,
    and recorded for the per-test fixture."""
    G.take_trips()
    with pytest.raises(PermissionError, match="package install outside a temporary"):
        subprocess.run([HOST_PY, "-m", "pip", "install", "--no-deps", PROBE],
                       env={**os.environ, "PIP_NO_INDEX": "1"}, cwd=str(tmp_path),
                       capture_output=True, timeout=120)
    with pytest.raises(PermissionError):
        os.system(f"{HOST_PY} -m pip install --no-deps {PROBE} >/dev/null 2>&1")
    trips = G.take_trips()            # taken, so this test itself stays green
    assert len(trips) == 2 and all(PROBE in t for t in trips), trips


def test_the_inverted_switch_reaches_pip_only_offline(tmp_path, monkeypatch):
    """P6-M4 planted into the real path: ``installer.install`` ->
    ``_install_family`` -> the family script (a stand-in that turns every
    switch it is given into one pip call of the REAL interpreter running
    this suite) -> ``"$DELFIN_PYTHON" -m pip``.

    The grandchild pip is out of reach of any in-process check; what it
    inherits is what stops it. Red without the guard (``PIP_NO_INDEX``
    unset), whatever else the host has.
    """
    real_switch_env = installer.switch_env
    monkeypatch.setattr(installer, "switch_env", lambda group, wanted: {
        name: ("0" if value == "1" else "1")
        for name, value in real_switch_env(group, wanted).items()})
    root = tmp_path / "ai_tools"
    log = tmp_path / "installer.log"
    _stand_in(root, "install_ai_tools.sh", f"""#!/bin/bash
printf 'switches_on=%s\\n' "$(env | grep -c '^INSTALL_[A-Z0-9_]*=1$')" >> '{log}'
printf 'PIP_NO_INDEX=%s\\n' "${{PIP_NO_INDEX-unset}}" >> '{log}'
"$DELFIN_PYTHON" -m pip install --dry-run --no-deps --disable-pip-version-check \\
    --target '{tmp_path}/pip-target' {PROBE} >> '{log}' 2>&1
echo "pip_exit=$?" >> '{log}'
""")
    monkeypatch.setattr(installer, "_stage", lambda group: root)
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(root))
    monkeypatch.setenv("DELFIN_PYTHON", sys.executable)
    before = {d: sorted(os.listdir(d)) for d in G.watched_dirs()}

    installer.install(["rxembed"])

    text = log.read_text()
    on = int(text.split("switches_on=", 1)[1].split()[0])
    assert on > 1, text                                    # the planted switch ran
    assert "PIP_NO_INDEX=1" in text, text                  # and pip was offline
    assert "pip_exit=0" not in text, text
    assert "NewConnectionError" not in text and "Retrying" not in text, text
    assert {d: sorted(os.listdir(d)) for d in G.watched_dirs()} == before
    assert not (tmp_path / "pip-target").exists()


def _both_guards_refuse(agent_cli: Path, tmp_path: Path) -> None:
    with pytest.raises(external_agent_guard.ExternalAgentTripwire):
        subprocess.run([str(agent_cli), "-p", "hello"], capture_output=True, timeout=30)
    with pytest.raises(external_agent_guard.ExternalAgentTripwire):
        os.posix_spawn(str(agent_cli), [str(agent_cli)], dict(os.environ))
    agent_trips = external_agent_guard.take_trips()
    assert len(agent_trips) == 2, agent_trips
    env = {**os.environ, "PIP_NO_INDEX": "1"}
    with pytest.raises(G.HermeticInstallRefused):
        subprocess.run([HOST_PY, "-m", "pip", "install", "--no-deps", PROBE],
                       env=env, cwd=str(tmp_path), capture_output=True, timeout=120)
    with pytest.raises(G.HermeticInstallRefused):
        os.posix_spawn(HOST_PY, [HOST_PY, "-m", "pip", "install", "--no-deps", PROBE], env)
    install_trips = G.take_trips()
    assert len(install_trips) == 2 and all(PROBE in t for t in install_trips), install_trips


def test_both_guards_hold_through_the_one_spawn_hook(tmp_path, monkeypatch):
    """The install guard and the external-agent guard share one set of
    spawn hooks (tests/spawn_hooks.py): neither wraps the other, both stay
    in force, and neither depends on which was registered first."""
    assert spawn_hooks.is_hooked()
    order = spawn_hooks.checks()
    assert {external_agent_guard.SPAWN_CHECK, G.SPAWN_CHECK} <= set(order)

    agent_cli = tmp_path / "hostbin" / "claude"
    _stand_in(agent_cli.parent, "claude", "#!/bin/sh\necho REAL-CLI-RAN\n")
    monkeypatch.setitem(external_agent_guard._STATE, "real",
                        external_agent_guard._STATE["real"] | {str(agent_cli.resolve())})
    G.take_trips()
    external_agent_guard.take_trips()

    _both_guards_refuse(agent_cli, tmp_path)
    saved = {name: spawn_hooks._CHECKS[name] for name in order}
    try:
        for name in order:                        # re-register in reverse
            spawn_hooks._CHECKS.pop(name)
        for name in reversed(order):
            spawn_hooks._CHECKS[name] = saved[name]
        assert spawn_hooks.checks() == tuple(reversed(order))
        assert spawn_hooks.is_hooked()
        _both_guards_refuse(agent_cli, tmp_path)
    finally:
        spawn_hooks._CHECKS.clear()
        spawn_hooks._CHECKS.update(saved)
    assert spawn_hooks.checks() == order
