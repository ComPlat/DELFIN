"""An update keeps the working environment until the new one works.

Updating a tool that is installed runs DELFIN's installer with
FORCE_REINSTALL=1. It ran ``micromamba create -y -p <the existing
environment>``, which removes that environment first; offline, micromamba
printed "Could not connect", exited 0 and created nothing -- one click on
"Update all" without a network deleted every working tool it touched.

Now the new environment is built beside the old one and swapped in only when
it is complete and imports; a create that fetched nothing is a failure (by
what is there, not by the exit code), the old environment stays untouched and
the update is reported as failed. Each tool environment has a lock file next
to it: an update holds it exclusively, a build of that tool holds it shared,
so an update in one kernel and a build or another update in another never meet
in the same environment.

Every environment here is a directory under tmp_path, micromamba, curl and the
environments' python are stand-ins that only record; ~/.delfin is never
touched.
"""

from __future__ import annotations

import hashlib
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin import installer
from delfin.common import external_builders as eb

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "ai_tools" / "install_ai_tools.sh"
ARCHIVE = b"fake-archive"

#: micromamba as it behaves: "create -p" removes the prefix first. FAKE_MAMBA=offline is the
#: run without a network (nothing fetched, exit 0); otherwise each spec is recorded in
#: conda-meta, the way micromamba does.
MICROMAMBA = r'''#!/bin/sh
echo "micromamba $*" >> "$LOGDIR/calls.log"
prefix=""; specs=""
while [ $# -gt 0 ]; do
  case "$1" in
    -p) prefix="$2"; shift ;;
    -c) shift ;;
    -y|create|--override-channels) ;;
    *) specs="$specs $1" ;;
  esac
  shift
done
rm -rf "$prefix"
if [ "$FAKE_MAMBA" = offline ]; then
  echo "critical libmamba Could not connect to conda-forge"
  exit 0
fi
mkdir -p "$prefix/bin" "$prefix/conda-meta"
for spec in $specs; do echo '{}' > "$prefix/conda-meta/${spec%%=*}-1.0-0.json"; done
printf '#!/bin/sh\nPREFIX="%s" exec "%s" "$@"\n' "$prefix" "$FAKEBIN/fakepython" > "$prefix/bin/python"
chmod 755 "$prefix/bin/python"
touch "$prefix/new-env"
'''

#: The python of an environment the stand-in micromamba made: pip only records; the tool
#: imports once it was installed. FAKE_PIP_HANG makes pip hang, to be interrupted.
FAKEPYTHON = r'''#!/bin/sh
echo "python $*" >> "$LOGDIR/calls.log"
case "$*" in *"pip install"*)
  if [ -n "$FAKE_PIP_HANG" ]; then touch "$LOGDIR/hanging"; sleep 60; fi
  case "$*" in *"--no-deps"*) touch "$PREFIX/installed" ;; esac ;;
esac
case "$*" in *"import "*) [ -e "$PREFIX/installed" ] || exit 1 ;; esac
exit 0
'''

CURL = r'''#!/bin/sh
while [ $# -gt 0 ]; do [ "$1" = "-o" ] && dest="$2"; shift; done
printf "fake-archive" > "$dest"
'''


@pytest.fixture()
def stand_ins(tmp_path):
    fake = tmp_path / "fakebin"
    fake.mkdir()
    for name, text in (("micromamba", MICROMAMBA), ("fakepython", FAKEPYTHON), ("curl", CURL)):
        (fake / name).write_text(text)
        (fake / name).chmod(0o755)
    return fake


def _old_env(root: Path) -> Path:
    """rxembed installed and working, the way the last install left it."""
    env_dir = root / ".mamba_env" / "rxembed"
    (env_dir / "bin").mkdir(parents=True)
    (env_dir / "bin" / "python").write_text("#!/bin/sh\nexit 0\n")
    (env_dir / "bin" / "python").chmod(0o755)
    package = env_dir / "lib" / "python3.12" / "site-packages" / "rxembed"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("")
    (env_dir / "old-env").write_text("the working environment\n")
    return env_dir


def _run_env(tmp_path: Path, fake: Path, root: Path, mode: str, **extra) -> dict:
    return {"PATH": os.pathsep.join([str(fake), "/usr/bin", "/bin"]), "HOME": str(tmp_path),
            "LOGDIR": str(tmp_path), "FAKEBIN": str(fake), "FAKE_MAMBA": mode,
            "MAMBA_EXE": str(fake / "micromamba"), "DELFIN_PYTHON": sys.executable,
            "DELFIN_AI_TOOLS_ROOT": str(root), "INSTALL_RXEMBED": "1", "FORCE_REINSTALL": "1",
            "RXEMBED_SHA256": hashlib.sha256(ARCHIVE).hexdigest(), **extra}


def _script(tmp_path, fake, root, mode, **extra) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(SCRIPT)], capture_output=True, text=True, timeout=120,
                          env=_run_env(tmp_path, fake, root, mode, **extra))


def _leftovers(root: Path) -> list:
    return sorted(p.name for p in (root / ".mamba_env").iterdir()
                  if p.name.startswith(".rxembed.") and p.name != ".rxembed.lock")


# ---- B2: the old environment stays until the new one works ----------------------

def test_an_update_without_a_network_keeps_the_environment_and_fails(tmp_path, stand_ins,
                                                                     monkeypatch):
    """Through DELFIN's installer, as the Update button and --update run it."""
    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)
    for key, value in _run_env(tmp_path, stand_ins, root, "offline").items():
        monkeypatch.setenv(key, value)
    from delfin import runtime_setup

    monkeypatch.setattr(installer, "_stage",
                        lambda group: runtime_setup.stage_packaged_ai_tools(root))
    said = []

    outcome = installer.install(["rxembed"], update=True, on_line=said.append)

    assert (env_dir / "old-env").is_file() and (env_dir / "bin" / "python").is_file()
    assert not env_dir.is_symlink()
    assert outcome["ok"] is False, said[-20:]
    assert any("rxembed update failed" in line and "kept as it was" in line for line in said)
    assert _leftovers(root) == []                       # the half-built one is gone
    assert installer.present(installer.find("rxembed"))

    # the Tools panel's Update says so, in the installer's words
    from delfin import hpc_guard
    from delfin.dashboard import tool_updates

    monkeypatch.setattr(hpc_guard, "login_build_env", lambda env=None: {})
    ok, message = tool_updates.update(["rxembed"])
    assert not ok and "did not finish" in message and "kept as it was" in message
    assert (env_dir / "old-env").is_file()


def test_the_script_itself_fails_when_micromamba_fetched_nothing(tmp_path, stand_ins):
    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)

    done = _script(tmp_path, stand_ins, root, "offline")

    assert done.returncode != 0
    assert (env_dir / "old-env").is_file()
    assert "Could not connect" in done.stdout
    calls = (tmp_path / "calls.log").read_text()
    assert f"create -y -p {root}/.mamba_env/.rxembed.env-" in calls   # beside it, not over it
    assert f"create -y -p {env_dir} " not in calls


def test_an_update_that_works_is_swapped_in(tmp_path, stand_ins):
    from delfin.dashboard import tool_updates

    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)

    done = _script(tmp_path, stand_ins, root, "ok")

    assert done.returncode == 0, done.stderr[-2000:]
    assert env_dir.is_symlink() and (env_dir / "new-env").is_file()
    assert not (env_dir / "old-env").exists()
    assert _leftovers(root) == [os.readlink(env_dir)]   # the old one is removed
    assert f"rxembed installed: {env_dir}/bin/python" in done.stdout
    assert eb.managed_python("rxembed", {"DELFIN_AI_TOOLS_ROOT": str(root)}) == str(
        env_dir / "bin" / "python")
    # the pins it was built with, as the Tools panel compares them
    stamp = dict(line.split("=", 1) for line in (env_dir / ".delfin-pins").read_text().splitlines())
    pin = tool_updates.pins()["rxembed"]
    assert stamp == {"conda": pin.conda, "pip": pin.deps}

    # and a second update replaces the link, removing the one it replaces
    first = os.readlink(env_dir)
    time.sleep(1.1)
    again = _script(tmp_path, stand_ins, root, "ok")
    assert again.returncode == 0, again.stderr[-2000:]
    assert os.readlink(env_dir) != first and _leftovers(root) == [os.readlink(env_dir)]


def test_an_interrupted_update_leaves_the_old_environment(tmp_path, stand_ins):
    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)
    proc = subprocess.Popen(["bash", str(SCRIPT)], stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True,
                            env=_run_env(tmp_path, stand_ins, root, "ok", FAKE_PIP_HANG="1"))
    try:
        deadline = time.monotonic() + 60
        while not (tmp_path / "hanging").exists():
            assert time.monotonic() < deadline and proc.poll() is None, "pip was never reached"
            time.sleep(0.1)
    finally:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.wait(timeout=30)

    assert (env_dir / "old-env").is_file() and not env_dir.is_symlink()
    assert len(_leftovers(root)) == 1                    # the half-built one, beside it

    done = _script(tmp_path, stand_ins, root, "ok")      # the next update sweeps it away
    assert done.returncode == 0, done.stderr[-2000:]
    assert _leftovers(root) == [os.readlink(env_dir)]


def test_a_swap_interrupted_between_its_renames_is_undone(tmp_path, stand_ins):
    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)
    env_dir.rename(root / ".mamba_env" / ".rxembed.old-12345")

    done = _script(tmp_path, stand_ins, root, "offline")

    assert (env_dir / "old-env").is_file()
    assert "interrupted update was undone" in done.stderr


# ---- N2: one lock file per tool environment ------------------------------------

HOLDER = r'''
import sys, time, os
from delfin.common import external_builders as eb
held, release, mode = sys.argv[1], sys.argv[2], sys.argv[3]
with eb.env_lock("rxembed", exclusive=(mode == "exclusive")):
    open(held, "w").close()
    while not os.path.exists(release):
        time.sleep(0.05)
'''


@pytest.fixture()
def managed(tmp_path, monkeypatch):
    root = tmp_path / "ai_tools"
    env_dir = _old_env(root)
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(root))
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("DELFIN_RXEMBED_PYTHON", raising=False)
    return env_dir


def _hold(tmp_path: Path, mode: str):
    held, release = tmp_path / f"held-{mode}", tmp_path / f"release-{mode}"
    proc = subprocess.Popen([sys.executable, "-c", HOLDER, str(held), str(release), mode],
                            cwd=str(REPO), env=dict(os.environ))
    deadline = time.monotonic() + 60
    while not held.exists():
        assert proc.poll() is None and time.monotonic() < deadline, "the holder never took the lock"
        time.sleep(0.05)
    return proc, release


def _let_go(proc, release: Path) -> None:
    release.write_text("")
    proc.wait(timeout=30)


def test_the_lock_file_is_next_to_the_environment(managed):
    assert eb.env_lock_path("rxembed") == managed.parent / ".rxembed.lock"
    assert eb.env_lock_path("mace").name == ".epic_mace.lock"


def test_while_another_process_updates_no_build_and_no_second_update_starts(tmp_path, managed,
                                                                           monkeypatch):
    proc, release = _hold(tmp_path, "exclusive")
    try:
        ran = []
        monkeypatch.setattr(installer, "_install_family", lambda *a, **k: ran.append(a) or (True, []))
        said = []
        outcome = installer.install(["rxembed"], update=True, on_line=said.append)
        assert outcome["ok"] is False and ran == []
        assert outcome["results"][0]["busy"] == ["rxembed"]
        assert any("in use" in line for line in said)

        monkeypatch.setattr(eb.subprocess, "Popen",
                            lambda *a, **k: pytest.fail("a build started during an update"))
        frames, error = eb.build_frames("rxembed", "N->[Pt](<-N)(Cl)Cl")
        assert frames == [] and "being installed or updated" in error
    finally:
        _let_go(proc, release)

    outcome = installer.install(["rxembed"], update=True)
    assert ran and outcome["results"][0].get("busy") is None


def test_while_a_build_runs_its_environment_is_not_updated(tmp_path, managed, monkeypatch):
    proc, release = _hold(tmp_path, "shared")
    try:
        monkeypatch.setattr(installer, "_install_family",
                            lambda *a, **k: pytest.fail("updated under a running build"))
        outcome = installer.install(["rxembed"], update=True)
        assert outcome["ok"] is False and outcome["results"][0]["busy"] == ["rxembed"]

        # another build of the same tool is not held up by it
        def no_start(*_a, **_k):
            raise OSError("stand-in: not started")

        monkeypatch.setattr(eb.subprocess, "Popen", no_start)
        _frames, error = eb.build_frames("rxembed", "N->[Pt](<-N)(Cl)Cl")
        assert "could not be started" in error
    finally:
        _let_go(proc, release)


def test_a_first_install_of_another_tool_is_not_held_up(tmp_path, managed, monkeypatch):
    proc, release = _hold(tmp_path, "exclusive")
    try:
        ran = []
        monkeypatch.setattr(installer, "_install_family", lambda *a, **k: ran.append(a) or (True, []))
        monkeypatch.setattr(installer, "present", lambda tool: True)
        installer.install(["molassembler"], update=True)
        assert ran
    finally:
        _let_go(proc, release)


def _no_family_run(monkeypatch) -> list:
    ran = []
    monkeypatch.setattr(installer, "_install_family", lambda *a, **k: ran.append(a) or (True, []))
    return ran


def test_a_custom_root_is_where_the_installer_installs_looks_and_locks(tmp_path, monkeypatch):
    """DELFIN_AI_TOOLS_ROOT: the installer runs there, DELFIN looks for the
    environment there, and the lock it holds is the one beside that environment
    -- not ~/.delfin/ai_tools for the install and the variable for the rest."""
    custom = tmp_path / "custom_root"
    home = tmp_path / "home"
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(custom))
    monkeypatch.delenv("DELFIN_RXEMBED_PYTHON", raising=False)
    monkeypatch.delenv("DELFIN_HELD_ENV_LOCKS", raising=False)
    seen = {}

    def fake_run(command, *, cwd, env, on_line, timeout):
        seen.update(cwd=Path(cwd), root=env.get("DELFIN_AI_TOOLS_ROOT"), script=Path(command[1]),
                    held=env.get("DELFIN_HELD_ENV_LOCKS", ""))
        with pytest.raises(eb.EnvBusy):                   # held while the installer runs
            with eb.env_lock("rxembed", exclusive=False):
                pass
        return True, []

    monkeypatch.setattr(installer, "_run", fake_run)

    installer.install(["rxembed"], update=True)

    assert seen["cwd"] == custom and seen["script"].parent == custom
    assert seen["root"] == str(custom)
    assert Path(eb.managed_python("rxembed")).parents[3] == custom
    assert eb.env_lock_path("rxembed") == custom / ".mamba_env" / ".rxembed.lock"
    assert "rxembed" in seen["held"].split()
    assert not (home / ".delfin" / "ai_tools").exists()


def test_a_lock_file_that_cannot_be_written_still_locks(tmp_path, managed):
    """A shared root whose lock file the person may read and not write: flock
    works on a descriptor opened for reading, so the lock is still held."""
    if os.geteuid() == 0:
        pytest.skip("root writes any file")
    lock = eb.env_lock_path("rxembed")
    lock.write_text("")
    lock.chmod(0o400)

    with eb.env_lock("rxembed", exclusive=True) as held:
        assert held == lock
        with pytest.raises(eb.EnvBusy):
            with eb.env_lock("rxembed", exclusive=False):
                pass
    with eb.env_lock("rxembed", exclusive=False) as held:
        assert held == lock


def test_an_update_is_refused_when_no_lock_can_be_taken(tmp_path, managed, monkeypatch):
    """No lock file and none can be made: the update is refused and says why,
    rather than running without a lock. A build changes nothing there and runs."""
    if os.geteuid() == 0:
        pytest.skip("root writes any directory")
    ran = _no_family_run(monkeypatch)
    lock = eb.env_lock_path("rxembed")
    managed.parent.chmod(0o500)
    try:
        said = []
        outcome = installer.install(["rxembed"], update=True, on_line=said.append)
        with eb.env_lock("rxembed", exclusive=False) as held:
            assert held is None
    finally:
        managed.parent.chmod(0o700)

    assert ran == [] and outcome["ok"] is False
    assert any(str(lock) in line and "not updated" in line for line in said), said
    assert outcome["results"][0].get("busy") is None
    assert not lock.exists() and (managed / "old-env").is_file()


def test_a_lock_file_that_is_a_symbolic_link_is_refused(tmp_path, managed, monkeypatch):
    """The lock file is opened without following a link: a link there is not
    the lock DELFIN made, and what it points at is neither made nor touched."""
    ran = _no_family_run(monkeypatch)
    lock = eb.env_lock_path("rxembed")
    pointed_at = tmp_path / "somewhere" / "else"
    pointed_at.parent.mkdir()
    lock.symlink_to(pointed_at)
    said = []

    outcome = installer.install(["rxembed"], update=True, on_line=said.append)

    assert ran == [] and outcome["ok"] is False
    assert any(str(lock) in line for line in said), said
    assert not pointed_at.exists() and lock.is_symlink()
    with eb.env_lock("rxembed", exclusive=False) as held:   # a build: unlocked, nothing made
        assert held is None
    assert not pointed_at.exists()


# ---- B2: only a directory an earlier update built is ever removed -----------------

@pytest.mark.parametrize("target", [".rxembed.env-1/../../../victim", "VICTIM"])
def test_an_environment_linked_anywhere_else_is_left_untouched(tmp_path, stand_ins, target):
    """.mamba_env/rxembed a link whose target is not a plain .rxembed.env-STAMP-PID
    beside it: no update replaces it, sweeps beside it or removes what it names."""
    root = tmp_path / "ai_tools"
    victim = _old_env(tmp_path / "victim_root").rename(tmp_path / "victim")
    mamba_env = root / ".mamba_env"
    leftover = mamba_env / ".rxembed.env-1"
    (leftover / "keep").mkdir(parents=True)
    env_dir = mamba_env / "rxembed"
    env_dir.symlink_to(str(victim) if target == "VICTIM" else target)
    assert (env_dir / "old-env").is_file()                 # the link names a working environment
    link = os.readlink(env_dir)

    done = _script(tmp_path, stand_ins, root, "ok")

    assert done.returncode != 0
    assert "left as it is" in done.stderr, done.stderr[-2000:]
    assert os.readlink(env_dir) == link
    assert (victim / "old-env").is_file() and (leftover / "keep").is_dir()
    calls = tmp_path / "calls.log"
    assert not calls.exists() or "create" not in calls.read_text()


# ---- the installer script run by hand takes the same lock -------------------------

def test_the_script_run_by_hand_takes_the_environments_lock(tmp_path, stand_ins, managed):
    """bash install_ai_tools.sh started by hand while a build runs from rxembed (or
    DELFIN updates it) leaves that environment alone; DELFIN's installer, which
    holds the lock already, says so (DELFIN_HELD_ENV_LOCKS) and is not refused."""
    root = managed.parent.parent
    proc, release = _hold(tmp_path, "shared")
    try:
        done = _script(tmp_path, stand_ins, root, "ok")
        assert done.returncode != 0
        assert "in use" in done.stderr, done.stderr[-2000:]
        assert (managed / "old-env").is_file() and not managed.is_symlink()
    finally:
        _let_go(proc, release)

    proc, release = _hold(tmp_path, "exclusive")
    try:
        done = _script(tmp_path, stand_ins, root, "ok", DELFIN_HELD_ENV_LOCKS="rxembed")
        assert done.returncode == 0, done.stderr[-2000:]
        assert managed.is_symlink() and (managed / "new-env").is_file()
    finally:
        _let_go(proc, release)

    done = _script(tmp_path, stand_ins, root, "ok")           # nobody holds it: runs
    assert done.returncode == 0, done.stderr[-2000:]


# ---- the build worker asks for everything a build imports ------------------------

def test_the_worker_calls_a_tool_missing_a_dependency_not_installed(tmp_path, monkeypatch):
    """MeCoBi's own package without stk: 'not installed', not a failed build."""
    import dataclasses

    site = tmp_path / "site"
    (site / "fakemecobi").mkdir(parents=True)
    (site / "fakemecobi" / "__init__.py").write_text("")
    (site / "fakemecobi" / "pipeline.py").write_text("")
    monkeypatch.syspath_prepend(str(site))
    monkeypatch.setitem(eb.TOOLS, "mecobi", dict(eb.TOOLS["mecobi"], module="fakemecobi"))
    tools = tuple(dataclasses.replace(t, modules=("fakemecobi.pipeline", "fake_stk_absent"))
                  if t.name == "mecobi" else t for t in installer.TOOLS)
    monkeypatch.setattr(installer, "TOOLS", tools)
    request, result = tmp_path / "request.json", tmp_path / "result.json"
    request.write_text(json.dumps({"smiles": "N->[Pt](<-N)(Cl)Cl", "work": str(tmp_path),
                                   "options": {}, "spec": None}))

    eb._worker("mecobi", str(request), str(result))

    answer = json.loads(result.read_text())
    assert answer.get("not_installed") is True, answer
    assert "not installed" in answer["error"]
