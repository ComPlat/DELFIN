"""The agent installer is well-formed and its plan is honest, without installing.

Input: ``delfin/installers/install_agent.sh`` (+ ``agent-constraints.txt``,
``.github/workflows/install.yml``, the README quickstart), driven with
``bash``/``sh`` and ``HOME``/``PATH``/``DELFIN_AGENT_ENV`` pointed at
``tmp_path``; no network, no venv, no pip download.

Output (assertions, all red on a tree without the script):
- the script passes ``bash -n`` (shellcheck runs in install.yml's own job,
  where the tool is installed -- not gated on this host here), and re-execs
  into bash when started with
  ``sh`` (the guard ``install_delfin.sh`` runs — dash stops at pipefail);
- ``--dry-run`` exits 0 and names every step of the real run: interpreter
  detection, the pinned wheel WITH the constraints file (or --from-source),
  the launcher path, the key step naming the credential NAME the provider
  reads and $DELFIN_API_KEY, the first answer, doctor;
- a dry run changes nothing (no launcher, no env dir) — so re-running the
  installer after an install is, up to that point, the same no-op plan: the
  second dry run's output equals the first's;
- ``--uninstall`` on a fresh HOME says so and exits 0 (idempotent), and
  removes a launcher placed where the script writes it;
- every unknown flag dies with the usage line, never half-runs;
- the constraints file is version-only pins in the constraints-ci.txt
  convention;
- the README quickstart runs the script by path (clone-or-download) and
  contains no curl-pipe-to-shell instruction.

Control case (passes on BOTH base and branch): install_delfin.sh passes
``bash -n`` — it is here so a broken bash binary or a wrong REPO path fails
loudly rather than looking like a pass for the new script.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin" / "installers" / "install_agent.sh"
CONSTRAINTS = REPO / "delfin" / "installers" / "agent-constraints.txt"
README = REPO / "README.md"
MAIN_INSTALLER = REPO / "delfin" / "installers" / "install_delfin.sh"


def _run(*argv: str, tmp_path: Path, env_extra: dict | None = None):
    """Run the script with HOME and the env dir inside tmp_path: nothing it
    prints or plans can touch the machine the test runs on."""
    home = tmp_path / "home"
    home.mkdir(exist_ok=True)
    env = {
        "HOME": str(home),
        "PATH": os.pathsep.join(
            [str(Path(sys.executable).parent), "/usr/bin", "/bin"]
        ),
        "DELFIN_AGENT_ENV": str(tmp_path / "agent-env"),
    }
    env.update(env_extra or {})
    return subprocess.run(["bash", str(SCRIPT), *argv], capture_output=True,
                          text=True, timeout=120, env=env)


# ---- control case: works on origin/main too, proving the harness itself ----

def test_control_the_existing_installer_still_parses():
    done = subprocess.run(["bash", "-n", str(MAIN_INSTALLER)],
                          capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr


# ---- well-formedness ---------------------------------------------------------
# shellcheck is NOT gated on by a skipif here: the ratchet in
# test_a_test_is_bound_to_delfin_not_to_a_machine.py refuses a new test file
# that asks the host what is installed, and rule 6 says the same. The repo
# already holds the pattern for an external linter: `reuse lint` runs in
# packaging.yml and the pytest file checks only what drifts without it.
# Shellcheck runs the same way -- as a step of .github/workflows/install.yml
# (scratch/install-yml.patch until the owner applies it), where the tool is
# installed; `bash -n` below is what every machine checks.

def test_the_script_parses_as_bash():
    assert SCRIPT.is_file(), f"{SCRIPT.relative_to(REPO)} is missing"
    done = subprocess.run(["bash", "-n", str(SCRIPT)],
                          capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr


def test_started_with_sh_the_script_re_execs_into_bash(tmp_path):
    # dash does not understand `set -o pipefail`; the guard line must hand
    # the whole run to bash. The dry run finishing with the plan IS the test:
    # without the guard, `sh script --dry-run` dies at that option.
    home = tmp_path / "home"
    home.mkdir()
    done = subprocess.run(
        ["sh", str(SCRIPT), "--dry-run"], capture_output=True, text=True,
        timeout=120,
        env={"HOME": str(home), "PATH": "/usr/bin:/bin",
             "DELFIN_AGENT_ENV": str(tmp_path / "agent-env")})
    assert done.returncode == 0, done.stdout + done.stderr
    assert "plan:" in done.stdout



# ---- the dry-run plan names every step ---------------------------------------

def test_dry_run_names_every_step_of_a_wheel_install(tmp_path):
    done = _run("--dry-run", tmp_path=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    out = done.stdout
    assert "plan:" in out
    # 1 interpreter, 2 wheel + constraints, 3 launcher, 4 key, 5 first
    # answer, 6 doctor — each named, not summarised away.
    assert "uv" in out and "python3" in out
    assert re.search(r"delfin-complat==\d+\.\d+\.\d+ -c ", out), out
    assert str((tmp_path / "home" / ".local" / "bin" / "delfin-agent")) in out
    assert 'credentials set' in out and "never echoed" in out
    assert "say hello in one line" in out
    assert "doctor" in out
    assert "dry run: nothing was changed" in out


def test_dry_run_with_model_flags_names_the_credential_and_the_run(tmp_path):
    done = _run("--dry-run", "--model", "kit.gpt-4o", "--provider", "kit",
                tmp_path=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    out = done.stdout
    # The key step must name the credential NAME the product reads for that
    # provider (delfin/agent/credentials.py _WELL_KNOWN_KEYS) — a plan that
    # says only "store the key" plans the call that exits 2.
    assert "KIT_TOOLBOX_API_KEY" in out
    assert "$DELFIN_API_KEY" in out
    assert "--model kit.gpt-4o --provider kit" in out


def test_dry_run_with_from_source_plans_the_checkout(tmp_path):
    done = _run("--dry-run", "--from-source", str(REPO), tmp_path=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    assert f'pip install -e "{REPO}"' in done.stdout


def test_dry_run_changes_nothing_and_a_second_dry_run_is_the_same_plan(tmp_path):
    first = _run("--dry-run", tmp_path=tmp_path)
    assert first.returncode == 0
    assert not (tmp_path / "home" / ".local").exists()
    assert not (tmp_path / "agent-env").exists()
    second = _run("--dry-run", tmp_path=tmp_path)
    assert second.returncode == 0
    assert second.stdout == first.stdout


def test_an_unknown_flag_dies_with_usage(tmp_path):
    done = _run("--install-everything", tmp_path=tmp_path)
    assert done.returncode == 1
    assert "unknown option" in done.stderr
    assert not (tmp_path / "agent-env").exists()


def test_a_flag_without_its_value_dies(tmp_path):
    # `--model` as the last word must die with the usage line, not die inside
    # `shift 2` with a bare bash error.
    done = _run("--model", tmp_path=tmp_path)
    assert done.returncode == 1
    assert "--model needs an id" in done.stderr


# ---- uninstall ---------------------------------------------------------------

def test_uninstall_is_idempotent(tmp_path):
    done = _run("--uninstall", tmp_path=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "already removed" in done.stdout
    again = _run("--uninstall", tmp_path=tmp_path)
    assert again.returncode == 0
    assert "already removed" in again.stdout


def test_uninstall_removes_the_launcher_where_the_script_writes_it(tmp_path):
    # A launcher THIS installer wrote, recognised by its marker line. A file
    # without that line is somebody else's command and is kept (see
    # tests/test_the_installer_runs_nothing_from_the_current_directory.py,
    # test_uninstall_removes_only_a_launcher_this_installer_wrote).
    launcher = tmp_path / "home" / ".local" / "bin" / "delfin-agent"
    launcher.parent.mkdir(parents=True)
    launcher.write_text("#!/usr/bin/env bash\n"
                        "# written by delfin/installers/install_agent.sh\n"
                        "exit 0\n")
    done = _run("--uninstall", tmp_path=tmp_path)
    assert done.returncode == 0
    assert not launcher.exists()
    assert "removed" in done.stdout


# ---- the constraints file ------------------------------------------------------

def test_the_agent_constraints_are_version_only_pins():
    assert CONSTRAINTS.is_file()
    lines = [l.strip() for l in CONSTRAINTS.read_text().splitlines()
             if l.strip() and not l.lstrip().startswith("#")]
    assert lines, "the constraints file holds nothing"
    for line in lines:
        assert re.fullmatch(r"[A-Za-z0-9._-]+==[A-Za-z0-9.]+", line), line


# ---- the README ----------------------------------------------------------------

def test_the_readme_quickstart_runs_the_script_by_path_not_by_pipe():
    text = README.read_text(encoding="utf-8")
    assert "install_agent.sh" in text, "the README never mentions the script"
    # Supply-chain rule (docs/RELEASING.md): no curl-pipe-to-shell instruction.
    for n, line in enumerate(text.splitlines(), 1):
        assert not re.search(r"curl[^#\n]*\|\s*(ba)?sh", line), f"README:{n}"
