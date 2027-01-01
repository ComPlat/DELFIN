"""submit_turbomole.sh runs in a node-local copy and an EXIT trap copies the
results back to the submit directory. Its last line was ``exec`` of the
TURBOMOLE program, which replaces the shell and drops the trap, so the
results stayed in $TMPDIR (wiped by the batch system) and the job folder
kept none. The script is run here with a stand-in program."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

SCRIPT = (Path(__file__).resolve().parents[1]
          / "delfin" / "submit_templates" / "submit_turbomole.sh")


def _path_with_rsync(tmp_path: Path) -> str:
    """PATH with a stand-in ``rsync -a SRC/ DST/`` (a cp of the contents)
    first, so the test runs on a machine without rsync and the template's
    copy-back is still exercised."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    shim = bin_dir / "rsync"
    shim.write_text('#!/bin/sh\n[ "$1" = "-a" ] && shift\n'
                    'cp -a "$1". "$2"\n')
    shim.chmod(0o755)
    return f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '/usr/bin:/bin')}"


def test_the_results_reach_the_job_folder_and_the_scratch_is_removed(tmp_path):
    job = tmp_path / "job"
    scratch = tmp_path / "scratch"
    job.mkdir()
    scratch.mkdir()
    (job / "control").write_text("$title\n$end\n")
    prog = tmp_path / "fake_ridft"
    prog.write_text("#!/bin/sh\necho converged > ridft.out\n")
    prog.chmod(0o755)
    env = {"PATH": _path_with_rsync(tmp_path),
           "SLURM_SUBMIT_DIR": str(job), "SLURM_JOB_ID": "42",
           "TMPDIR": str(scratch), "TM_COMMAND": str(prog)}
    proc = subprocess.run(["bash", str(SCRIPT)], cwd=job, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, proc.stderr
    assert (job / "ridft.out").read_text().strip() == "converged"
    assert not (scratch / "turbomole_42").exists()


def test_a_failed_program_still_copies_back_and_keeps_its_exit_code(tmp_path):
    job = tmp_path / "job"
    scratch = tmp_path / "scratch"
    job.mkdir()
    scratch.mkdir()
    prog = tmp_path / "fake_ridft"
    prog.write_text("#!/bin/sh\necho diverged > ridft.out\nexit 3\n")
    prog.chmod(0o755)
    env = {"PATH": _path_with_rsync(tmp_path),
           "SLURM_SUBMIT_DIR": str(job), "SLURM_JOB_ID": "43",
           "TMPDIR": str(scratch), "TM_COMMAND": str(prog)}
    proc = subprocess.run(["bash", str(SCRIPT)], cwd=job, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 3
    assert (job / "ridft.out").read_text().strip() == "diverged"
