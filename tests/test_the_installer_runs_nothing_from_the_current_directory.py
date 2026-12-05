"""The agent installer runs nothing from the current directory and never puts
the key in argv.

Input: ``delfin/installers/install_agent.sh`` of THIS tree, driven with
``bash`` exactly as a person runs it — ``--model kit.demo --provider kit`` with
``DELFIN_API_KEY`` set — from a current directory that holds a hostile
``json.py``. The world around it (``tmp_path``): a HOME, an environment
directory that is a real venv-shaped install of this tree, a stand-in
``delfin-agent`` console script (what pip writes), a pip that succeeds without
a network, and the user's settings file set to the plain file store so no
keyring is needed. No network, no venv creation, no package index.

Output (assertions):
- the launcher the installer writes, run from the hostile directory, never
  imports the hostile module and answers with the CLI's version line — the
  reported defect: ``python -m delfin.agent.cli`` put the cwd first on
  ``sys.path`` and a cloned repository's ``json.py`` ran before any gate;
- the key reaches the store while no recorded python argv holds it — the
  reported defect: it was passed as ``sys.argv[2]``, readable in
  ``/proc/<pid>/cmdline`` although the script said "never in argv";
- two runs in a row with the same key both finish the store step — the
  reported defect: ``set_credential`` returns False for an unchanged value, so
  the second run died on a promise of idempotence;
- every pip call is constrained (``-c``), a launcher that is not this
  installer's is neither overwritten nor removed by ``--uninstall``, and the
  dry-run plan says when uv may download a Python and warns when
  ``~/.local/bin`` is off PATH;
- the ``--fake-model`` path still ends in an answer on the protocol (the
  worker is started as a file now, so this is the check that the entry still
  runs).

Control case (passes on base and branch): ``install_delfin.sh``, the other
installer, passes ``bash -n`` — it fails loudly if this harness's bash or its
path to the tree is wrong, instead of looking like a pass.

Why a stand-in instead of a real install: a real ``pip install`` would need
the network and would bind the test to what this host has; the console script
it writes is the one documented entry point (``pyproject.toml``:
``delfin-agent = "delfin.agent.cli:main"``), reproduced here byte for byte
modulo the interpreter path.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "installers" / "install_agent.sh"
OTHER_INSTALLER = REPO / "delfin" / "installers" / "install_delfin.sh"

#: The sentinel used as DELFIN_API_KEY: deliberately not shaped like a real
#: provider key, so nothing mistakes it for a secret in a log or a scanner.
SENTINEL = "TEST-SENTINEL-KEY-VALUE"
MODEL_ARGS = ("--model", "kit.demo", "--provider", "kit")

_PY_STANDIN = """#!/bin/sh
# Record this call's argv (NUL between arguments, \\036 between calls), then
# run it for real. An argument may hold anything, so no quoting games.
{
  for a in "$@"; do printf '%s\\0' "$a"; done
  printf '\\036'
} >> "$RECORD"
exec "$(dirname "$0")/python.real" "$@"
"""

_CONSOLE_SCRIPT = """#!{python}
import sys
from delfin.agent.cli import main
if __name__ == '__main__':
    sys.exit(main())
"""

#: `python -m pip` must never reach a package index from a test.
_PIP_STANDIN = '''"""A pip that installs nothing and reports what it was asked."""
import sys


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    print("pip-stand-in: " + " ".join(argv), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
'''

_PATH_TOOLS = ("bash", "sh", "uname", "mkdir", "rm", "cat", "chmod", "grep",
               "sleep", "mktemp", "dirname", "env", "head", "tail", "sed",
               "ls", "cp", "mv", "printf", "test", "[", "basename", "touch")


class InstallerWorld:
    """One run's world: HOME, env dir, argv record, hostile cwd."""

    def __init__(self, root: Path):
        self.root = root
        self.home = root / "home"
        self.env_dir = root / "agent-env"
        self.record = root / "calls"
        self.cwd = root / "cwd"
        self.bin = root / "pathbin"
        self.tmp = root / "tmp"
        for d in (self.home, self.env_dir / "bin", self.cwd, self.bin,
                  self.tmp):
            d.mkdir(parents=True, exist_ok=True)
        self.record.touch()
        self._build_env()
        self._link_path_tools()

    # -- the environment the installer finds ------------------------------
    def _build_env(self) -> None:
        """A venv-shaped directory whose interpreter imports THIS tree.

        A ``.pth`` in its site-packages names the checkout: the ``-c`` bodies
        and the console script then run this tree's ``delfin``, which the
        provenance test asserts rather than assumes.
        """
        venv = self.env_dir
        (venv / "pyvenv.cfg").write_text(
            f"home = {Path(sys.executable).parent}\n"
            "include-system-site-packages = false\n"
            f"version = {sys.version.split()[0]}\n")
        site = (venv / "lib" /
                f"python{sys.version_info.major}.{sys.version_info.minor}" /
                "site-packages")
        site.mkdir(parents=True, exist_ok=True)
        (site / "under_test.pth").write_text(str(REPO) + "\n")
        pip_dir = site / "pip"
        pip_dir.mkdir(exist_ok=True)
        (pip_dir / "__init__.py").write_text(_PIP_STANDIN)
        (pip_dir / "__main__.py").write_text(
            "import sys\nfrom . import main\n\nsys.exit(main())\n")
        (venv / "bin" / "python.real").symlink_to(sys.executable)
        standin = venv / "bin" / "python"
        standin.write_text(_PY_STANDIN)
        standin.chmod(0o755)
        script = venv / "bin" / "delfin-agent"
        script.write_text(_CONSOLE_SCRIPT.format(python=standin))
        script.chmod(0o755)
        settings = self.home / ".delfin" / "settings.json"
        settings.parent.mkdir(parents=True, exist_ok=True)
        settings.write_text(json.dumps(
            {"agent": {"credentials": {"store": "file"}}}))

    def _link_path_tools(self) -> None:
        for name in _PATH_TOOLS:
            found = shutil.which(name)
            if found:
                link = self.bin / name
                if not link.exists():
                    link.symlink_to(found)

    # -- what the test controls -------------------------------------------
    def plant_hostile_module(self, module: str = "json") -> Path:
        """A standard-library name in the run's cwd: the reported attack."""
        marker = self.cwd / "HOSTILE-RAN"
        (self.cwd / f"{module}.py").write_text(
            "import pathlib\n"
            f"pathlib.Path({str(marker)!r}).write_text('imported')\n"
            "raise SystemExit(3)\n")
        return marker

    def launcher(self) -> Path:
        return self.home / ".local" / "bin" / "delfin-agent"

    def credential_store(self) -> Path:
        return self.home / ".delfin" / "credentials.json"

    def env(self, extra: dict | None = None) -> dict:
        base = {
            "HOME": str(self.home),
            "PATH": str(self.bin),
            "DELFIN_AGENT_ENV": str(self.env_dir),
            "RECORD": str(self.record),
            "PYTHONDONTWRITEBYTECODE": "1",
            "TMPDIR": str(self.tmp),
            "LANG": "C.UTF-8",
            "TERM": "dumb",
            # Offline by construction, not by accident: any HTTP(S) request a
            # step makes goes to an address that refuses it.
            "HTTPS_PROXY": "http://127.0.0.1:9", "HTTP_PROXY": "http://127.0.0.1:9",
            "PIP_NO_INDEX": "1",
        }
        base.update(extra or {})
        return base

    # -- running things ----------------------------------------------------
    def install(self, *argv: str, key: str | None = None):
        extra = {"DELFIN_API_KEY": key} if key is not None else {}
        return subprocess.run(
            ["bash", str(SCRIPT), *argv], cwd=str(self.cwd),
            capture_output=True, text=True, timeout=600,
            env=self.env(extra))

    def run_launcher(self, *argv: str):
        return subprocess.run(
            [str(self.launcher()), *argv], cwd=str(self.cwd),
            capture_output=True, text=True, timeout=600, env=self.env())

    def python_call(self, *argv: str):
        return subprocess.run(
            [str(self.env_dir / "bin" / "python"), *argv], cwd=str(self.cwd),
            capture_output=True, text=True, timeout=600, env=self.env())

    def calls(self) -> list[list[str]]:
        """Every recorded python call, as its argument list."""
        raw = self.record.read_text(encoding="utf-8", errors="replace")
        return [chunk.split("\x00")[:-1]
                for chunk in raw.split("\x1e") if chunk]

    def pip_calls(self) -> list[list[str]]:
        """The ``-m pip`` calls, whatever interpreter flags come first (-I)."""
        return [a for a in self.calls()
                if "-m" in a and a[a.index("-m") + 1:a.index("-m") + 2] == ["pip"]]


@pytest.fixture
def world(tmp_path) -> InstallerWorld:
    return InstallerWorld(tmp_path)


# ---- control case: passes on both sides --------------------------------------

def test_control_the_other_installer_still_parses():
    done = subprocess.run(["bash", "-n", str(OTHER_INSTALLER)],
                          capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr


def test_control_the_stand_in_environment_imports_this_tree(world):
    """Without this the tests below would measure some other DELFIN."""
    done = world.python_call("-c", "import delfin; print(delfin.__file__)")
    assert done.returncode == 0, done.stderr
    assert Path(done.stdout.strip()).resolve().is_relative_to(REPO), done.stdout


# ---- item 1: nothing from the current directory runs -------------------------

def test_the_launcher_never_runs_a_module_from_the_current_directory(world):
    marker = world.plant_hostile_module("json")
    done = world.install(*MODEL_ARGS, key=SENTINEL)
    assert world.launcher().is_file(), done.stdout + done.stderr
    # The hostile module is what a cloned repository controls. Reaching the
    # CLI means it was not imported; its own exit code is 3.
    ran = world.run_launcher("--version")
    assert not marker.exists(), (
        "the launcher imported the hostile json.py from the current directory;\n"
        + ran.stderr[-800:])
    assert ran.returncode == 0, ran.stdout + ran.stderr
    assert "delfin-agent" in ran.stdout


@pytest.mark.parametrize("module", ["json", "pip"])
def test_the_installers_own_python_calls_ignore_the_current_directory(world,
                                                                      module):
    """The same door, one line up: any ``-c``/``-m`` the script runs itself.

    ``pip`` too: a planted ``pip.py`` ran on ``-m pip --version`` and aborted
    the install (second review, 2026-12-05) while a planted ``json.py`` was
    never imported, because the stand-in pip imports nothing.
    """
    marker = world.plant_hostile_module(module)
    done = world.install(*MODEL_ARGS, key=SENTINEL)
    assert not marker.exists(), (
        "a python call the installer started imported the cwd's json.py;\n"
        + done.stderr[-800:])


def test_the_dry_run_does_not_reach_the_network_or_the_current_directory(world):
    marker = world.plant_hostile_module("json")
    done = world.install("--dry-run", *MODEL_ARGS, key=SENTINEL)
    assert done.returncode == 0, done.stderr
    assert not marker.exists()
    assert world.calls() == [], "a dry run started a python call"


# ---- item 2: the key never travels through argv ------------------------------

def test_the_stored_key_never_appears_in_any_recorded_argv(world):
    done = world.install(*MODEL_ARGS, key=SENTINEL)
    calls = world.calls()
    assert calls, "the installer recorded no python call at all"
    leaky = [a for a in calls if any(SENTINEL in str(x) for x in a)]
    assert not leaky, f"the key was passed as an argument: {leaky[0][:3]}"
    store = world.credential_store()
    assert store.is_file(), done.stdout + done.stderr
    assert SENTINEL in store.read_text(), (
        "the key is not in argv, but it also never reached the store")


# ---- item 3: a second run with the same key succeeds ------------------------

def test_a_second_run_with_the_same_key_is_not_a_failure(world):
    first = world.install(*MODEL_ARGS, key=SENTINEL)
    assert "could not store" not in first.stderr, first.stderr[-600:]
    second = world.install(*MODEL_ARGS, key=SENTINEL)
    assert "could not store" not in second.stderr, (
        "re-running the installer with the key already stored died at the "
        "store step, which the script promises to survive:\n"
        + second.stderr[-600:])
    assert "already stored" in second.stdout, second.stdout[-600:]


# ---- item 4: pins, ownership, and the plan's honesty ------------------------

def test_every_pip_call_is_constrained(world):
    world.install(*MODEL_ARGS, key=SENTINEL)
    pip = world.pip_calls()
    installing = [a for a in pip if "install" in a]
    assert installing, "no pip install ran; the stand-in PATH is wrong"
    unconstrained = [a for a in installing if "-c" not in a]
    assert not unconstrained, (
        "a pip install ran without -c agent-constraints.txt: "
        f"{unconstrained[0]}")


def test_a_launcher_that_is_not_ours_is_left_alone(world):
    foreign = world.launcher()
    foreign.parent.mkdir(parents=True)
    foreign.write_text("#!/bin/sh\necho someone-elses-launcher\n")
    before = foreign.read_bytes()
    done = world.install(*MODEL_ARGS, key=SENTINEL)
    assert foreign.read_bytes() == before, (
        "the installer overwrote a launcher it did not write")
    assert done.returncode != 0, "it reported success without installing"
    assert "was not written by this installer" in done.stderr


def test_uninstall_removes_only_a_launcher_this_installer_wrote(world):
    foreign = world.launcher()
    foreign.parent.mkdir(parents=True)
    foreign.write_text("#!/bin/sh\necho someone-elses-launcher\n")
    done = world.install("--uninstall")
    assert done.returncode == 0, done.stderr
    assert foreign.is_file(), "--uninstall removed a launcher it did not write"

    # Now a launcher of its own, in that same path (the foreign one moved by
    # the person, as the script's warning tells them to).
    foreign.unlink()
    own = world.install("--fake-model")
    assert own.returncode == 0, own.stdout[-800:] + own.stderr[-800:]
    assert world.launcher().is_file()
    again = world.install("--uninstall")
    assert again.returncode == 0, again.stderr
    assert not world.launcher().exists(), "--uninstall kept its own launcher"


def test_the_plan_names_the_uv_download_and_a_path_that_is_missing(world):
    done = world.install("--dry-run", *MODEL_ARGS, key=SENTINEL)
    assert done.returncode == 0, done.stderr
    out = done.stdout
    # No uv on this PATH, so the plan must say which path it takes and that
    # nothing is downloaded -- the sentence a person reads before running it.
    assert "no uv" in out and "nothing is downloaded" in out, (
        "the plan does not say whether a Python may be downloaded")
    assert "NOT on PATH" in out, (
        "~/.local/bin is off this PATH and the plan says nothing about it")
    assert ".local/bin" in out


def test_the_plan_says_uv_would_download_a_python(world):
    """The same sentence with uv on PATH: it is uv that downloads."""
    uv = world.bin / "uv"
    uv.write_text("#!/bin/sh\nexit 0\n")
    uv.chmod(0o755)
    done = world.install("--dry-run", *MODEL_ARGS, key=SENTINEL)
    assert done.returncode == 0, done.stderr
    assert "DOWNLOAD" in done.stdout, (
        "with uv on PATH the plan must say uv may download a Python build")


def test_the_fake_model_path_ends_in_an_answer_on_the_protocol(world):
    """The worker is started as a file now; this is that entry still running."""
    done = world.install("--fake-model")
    assert done.returncode == 0, (
        done.stdout[-1200:] + done.stderr[-1200:])
    assert "first answer: the fake engine answered on the protocol" in done.stdout
    worker = [a for a in world.calls()
              if any(str(x).endswith("delfin-agent-worker") for x in a)]
    assert worker, "the worker was not started through the written file"
    assert "--fake" in worker[0]
