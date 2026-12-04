"""The installer's plan is a numbered, named step list, and --ci fails by step.

Input: ``bash install.sh --dry-run`` (and with ``--ci``) in a temporary
HOME with a writable prefix, against this checkout (no installation
happens; the dry run touches nothing).

Output: failures for
- a dry run that does not print the run's steps in order as numbered
  lines, so a person cannot see what a profile will do;
- a step the profile should not run (ORCA, OpenMPI under --no-orca /
  --no-openmpi) appearing in that list anyway;
- --ci not accepted, a failing --ci run that does not name the step it
  died in, and a --ci run that ends without the step/time table;
- the control case failing too: the one-line ``plan: profile core | ...``
  every installer run has always printed must stay.
"""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
INSTALL_SH = ROOT / "install.sh"

STEP_LINE = re.compile(r"^\[delfin-install\] step (\d+): (.+)$", re.M)
TABLE_LINE = re.compile(r"^\[delfin-install\] step (\d+) +(\d+)s +(.+)$", re.M)


def _run(args, home: Path, *, prefix: Path, env_extra=None):
    env = {
        "HOME": str(home),
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "DELFIN_CALC_DIR": str(home / "calc"),
        "DELFIN_ARCHIVE_DIR": str(home / "archive"),
    }
    env.update(env_extra or {})
    proc = subprocess.run(
        ["bash", str(INSTALL_SH), *args, "--prefix", str(prefix)],
        capture_output=True,
        text=True,
        timeout=180,
        env=env,
    )
    return proc


@pytest.fixture()
def bare_home(tmp_path):
    home = tmp_path / "home"
    home.mkdir()
    return home


def test_dry_run_prints_the_numbered_step_plan(bare_home, tmp_path):
    """A dry run lists the profile's steps, numbered, in execution order."""
    proc = _run(["--dry-run", "--profile", "core", "--no-orca", "--no-openmpi", "--yes"],
                bare_home, prefix=tmp_path / "software")
    assert proc.returncode == 0, proc.stderr[-800:]
    steps = [(int(n), name) for n, name in STEP_LINE.findall(proc.stdout)]
    # Order: numbers strictly increasing (they may nest, so not consecutive).
    assert steps, f"no numbered steps in dry-run output:\n{proc.stdout[-800:]}"
    assert [n for n, _ in steps] == sorted(n for n, _ in steps)
    names = [name for _, name in steps]
    assert names[0] == "checking this machine"
    assert "printing the summary" in names
    # --no-orca / --no-openmpi remove those steps from the plan.
    assert not any("ORCA" in n for n in names), names
    assert not any("OpenMPI" in n for n in names), names
    # The plan line that every installer run has always printed (control).
    assert re.search(r"^\[delfin-install\] plan: profile core \| prefix ", proc.stdout, re.M)


def test_standard_profile_plans_more_than_core(bare_home, tmp_path):
    """Each profile's plan is its own: standard plans tools that core omits."""
    common = ["--dry-run", "--no-orca", "--no-openmpi", "--yes"]
    core = _run([*common, "--profile", "core"], bare_home, prefix=tmp_path / "a")
    standard = _run([*common, "--profile", "standard"], bare_home, prefix=tmp_path / "b")
    assert core.returncode == 0 and standard.returncode == 0, (core.stderr, standard.stderr)
    # run_tools prints one 'would install' line per planned tool: standard
    # plans tools, the core profile plans none.
    assert "would install" not in core.stdout
    assert re.search(r"^\[delfin-install\] would install \((qm|analysis|mlp|csp|ai|ketcher)\): \S",
                     standard.stdout, re.M)


def test_ci_is_accepted_and_ends_with_a_step_time_table(bare_home, tmp_path):
    """--ci runs to completion and closes with one row per step and its seconds."""
    proc = _run(["--dry-run", "--ci", "--profile", "core", "--no-orca", "--no-openmpi", "--yes"],
                bare_home, prefix=tmp_path / "software")
    assert proc.returncode == 0, f"--ci refused: {proc.stderr[-400:]}"
    assert "unknown option: --ci" not in proc.stderr
    assert "[delfin-install] ---- steps ----" in proc.stdout
    rows = TABLE_LINE.findall(proc.stdout)
    assert rows, f"no step/time table rows:\n{proc.stdout[-900:]}"
    # Every announced step appears in the table with a seconds field; the
    # first table row carries the seconds of the announced first step.
    assert int(rows[0][1]) >= 0
    assert rows[-1][2] == "printing the summary"


def test_ci_step_table_agrees_with_the_announcements(bare_home, tmp_path):
    """Item 4: the --ci step table carries the announced numbers.

    RED on the base (origin/land/w115, measured): the announcements ran
    1..9 while the table printed 1..10 with its own index -- its row 1
    was "reading the options", a step never announced. GREEN here: the
    table takes its number from STEP_NO, the same source the announcement
    uses, so the two agree one-for-one.
    """
    proc = _run(["--dry-run", "--ci", "--profile", "core", "--no-orca",
                 "--no-openmpi", "--yes"],
                bare_home, prefix=tmp_path / "software")
    assert proc.returncode == 0, proc.stderr[-400:]
    announced = STEP_LINE.findall(proc.stdout)
    assert announced, f"no announced steps:\n{proc.stdout[-600:]}"
    table = TABLE_LINE.findall(proc.stdout)
    assert table, f"no step table rows:\n{proc.stdout[-900:]}"
    # One source: every table row's number and name equal the announcement
    # with the same number, and no row exists that was never announced.
    announced_by_no = {int(n): name for n, name in announced}
    for no, secs, name in table:
        assert int(no) in announced_by_no, (
            f"table row step {no} ({name}) was never announced")
        assert name == announced_by_no[int(no)], (
            f"table row step {no} is {name!r}, announced as "
            f"{announced_by_no[int(no)]!r}")
    assert int(table[-1][0]) == max(announced_by_no), (
        f"table ends at step {table[-1][0]}, announced up to "
        f"{max(announced_by_no)}")


def test_ci_failure_names_the_step_it_died_in(tmp_path):
    """Under --ci, a failure that names only its reason also names its step."""
    home = tmp_path / "home"
    home.mkdir()
    home.chmod(0o500)  # not writable: preflight stops here
    try:
        proc = _run(["--ci", "--profile", "core", "--no-orca", "--no-openmpi", "--yes"],
                    home, prefix=tmp_path / "software")
    finally:
        home.chmod(0o700)
    assert proc.returncode != 0
    assert "is not writable" in proc.stderr  # the reason, as today
    # On the baseline the message stops at the reason; --ci adds the step.
    assert re.search(r'step "[^"]+" failed \(exit \d+\)', proc.stderr), proc.stderr[-600:]
