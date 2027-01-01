"""An update keeps the working Packmol environment until the new one exists.

Updating a tool runs DELFIN's installer with FORCE_REINSTALL=1. In
delfin/analysis_tools/install_analysis_tools.sh that ran
``micromamba create -y -p <the existing environment>``, which removes the
prefix first; offline micromamba printed "Could not connect", exited 0 and
created nothing, so one `delfin tools update` without a network deleted a
working Packmol. It now builds the replacement in a sibling directory beside
the old one and swaps it in only when the new prefix really holds packmol
(judged by what is there, not by micromamba's exit code); on failure the old
environment is untouched and the run exits non-zero.

The stand-in micromamba below behaves like the real one: it removes the prefix
it is handed before solving, as `micromamba create` does, and prints
"Could not connect" and exits 0 in offline mode.  No network and no real
tool is used; every path is under tmp_path.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "analysis_tools" / "install_analysis_tools.sh"

#: micromamba as it behaves: "create -p" removes the prefix first. OFFLINE=1
#: prints the offline error and exits 0 without creating anything.
MICROMAMBA = r'''#!/bin/sh
prefix=""; offline=0
while [ $# -gt 0 ]; do
  case "$1" in
    -p) prefix="$2"; shift ;;
  esac
  shift
done
rm -rf "$prefix"
if [ "${OFFLINE:-0}" = "1" ]; then
  echo "critical libmamba Could not connect to conda-forge"
  exit 0
fi
mkdir -p "$prefix/bin"
printf '#!/bin/sh\necho packmol\n' > "$prefix/bin/packmol"
chmod 755 "$prefix/bin/packmol"
touch "$prefix/new-env"
'''

SWITCHES = {f"INSTALL_{name}": "0"
            for name in ("ANMR", "CCLIB", "CENSO", "MORFEUS", "MULTIWFN", "NGLVIEW",
                         "TBLITE")}


def _working_env(root: Path) -> Path:
    """The Packmol environment the last install left: packmol and its marker."""
    env_dir = root / ".mamba_env" / "packmol"
    (env_dir / "bin").mkdir(parents=True)
    packmol = env_dir / "bin" / "packmol"
    packmol.write_text("#!/bin/sh\necho the working packmol\n")
    packmol.chmod(0o755)
    (env_dir / "old-env").write_text("the working environment\n")
    return env_dir


def _run(tmp_path: Path, root: Path, *, offline: bool,
         mamba_script: str | None = None) -> tuple[subprocess.CompletedProcess, Path]:
    fake = tmp_path / "fakebin"
    fake.mkdir(exist_ok=True)
    (fake / "micromamba").write_text(mamba_script or MICROMAMBA)
    (fake / "micromamba").chmod(0o755)
    venv = tmp_path / "venv"
    if not (venv / "bin" / "python").exists():
        subprocess.run([sys.executable, "-m", "venv", "--without-pip", str(venv)], check=True)
    env = {
        "PATH": os.pathsep.join([str(fake), "/usr/bin", "/bin"]),
        "HOME": str(tmp_path),
        "DELFIN_PYTHON": str(venv / "bin" / "python"),
        "DELFIN_ANALYSIS_TOOLS_ROOT": str(root),
        "MAMBA_EXE": str(fake / "micromamba"),
        "INSTALL_PACKMOL": "1",
        "FORCE_REINSTALL": "1",
        **SWITCHES,
    }
    if offline:
        env["OFFLINE"] = "1"
    done = subprocess.run(["bash", str(SCRIPT)], capture_output=True, text=True,
                          timeout=180, env=env, cwd=str(root))
    return done, venv / "bin" / "packmol"


def test_an_offline_update_keeps_the_working_packmol_environment(tmp_path):
    """FORCE_REINSTALL=1 over a working env, offline: the old env survives."""
    root = tmp_path / "analysis_tools"
    root.mkdir()
    env_dir = _working_env(root)

    done, link = _run(tmp_path, root, offline=True)

    said = done.stdout + done.stderr
    assert done.returncode != 0, "an update that installed nothing must not report success\n" + said
    assert (env_dir / "old-env").read_text() == "the working environment\n", said
    assert (env_dir / "bin" / "packmol").is_file(), said
    # Nothing half-built was left beside it.
    leftovers = [p.name for p in (root / ".mamba_env").iterdir() if p.name != "packmol"]
    assert leftovers == [], leftovers
    assert "kept as it was" in said, said


def test_an_update_with_no_micromamba_keeps_the_env_and_fails(tmp_path):
    """An update that cannot find micromamba installed nothing: exit non-zero.

    The script is copied into a directory of its own so no fetcher sits
    beside it: ``find_micromamba`` gives up at once and no download is tried.
    """
    isolated = tmp_path / "isolated"
    isolated.mkdir()
    script = isolated / "install_analysis_tools.sh"
    script.write_text(SCRIPT.read_text(encoding="utf-8"), encoding="utf-8")
    root = tmp_path / "analysis_tools"
    root.mkdir()
    env_dir = _working_env(root)
    fake = tmp_path / "fakebin"
    fake.mkdir()
    venv = tmp_path / "venv"
    if not (venv / "bin" / "python").exists():
        subprocess.run([sys.executable, "-m", "venv", "--without-pip", str(venv)], check=True)
    env = {
        "PATH": os.pathsep.join([str(fake), "/usr/bin", "/bin"]),
        "HOME": str(tmp_path),
        "DELFIN_PYTHON": str(venv / "bin" / "python"),
        "DELFIN_ANALYSIS_TOOLS_ROOT": str(root),
        "MAMBA_EXE": str(fake / "no-such-micromamba"),
        "INSTALL_PACKMOL": "1",
        "FORCE_REINSTALL": "1",
        **SWITCHES,
    }
    done = subprocess.run(["bash", str(script)], capture_output=True, text=True,
                          timeout=180, env=env, cwd=str(root))

    said = done.stdout + done.stderr
    assert "kept as it was" in said, said
    assert (env_dir / "old-env").read_text() == "the working environment\n", said
    assert done.returncode != 0, (
        "an update that found no micromamba and installed nothing must not report success\n" + said)


def test_a_successful_update_builds_beside_and_swaps_in(tmp_path):
    """Control: with a micromamba that works, the update succeeds and swaps in.

    The stand-in records which prefix it was given; it must be a sibling of
    the old environment, not the old environment itself (micromamba create
    removes the prefix it is handed).
    """
    root = tmp_path / "analysis_tools"
    root.mkdir()
    env_dir = _working_env(root)
    # A recorder in front of the micromamba stand-in.
    recorder = (
        '#!/bin/sh\nprintf "%s\\n" "$*" >> "' + str(tmp_path / "calls.log") + '"\n'
        + MICROMAMBA.split("\n", 1)[1])

    done, link = _run(tmp_path, root, offline=False, mamba_script=recorder)

    said = done.stdout + done.stderr
    assert done.returncode == 0, said
    assert (env_dir / "new-env").is_file(), said
    assert (env_dir / "bin" / "packmol").is_file(), said
    assert not (env_dir / "old-env").exists(), "the replaced environment is removed after the swap"
    assert link.is_symlink() and os.readlink(link) == str(env_dir / "bin" / "packmol"), said
    called = (tmp_path / "calls.log").read_text()
    # The build prefix was a sibling of env_dir, never env_dir itself.
    assert f"-p {env_dir} " not in called and f"-p {env_dir}\n" not in called, called
    assert ".mamba_env/.packmol.env-" in called, called
