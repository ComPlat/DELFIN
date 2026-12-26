"""submit_turbomole.sh runs in a node-local copy and an EXIT trap copies the
results back to the submit directory. Its last line was ``exec`` of the
TURBOMOLE program, which replaces the shell and drops the trap, so the
results stayed in $TMPDIR (wiped by the batch system) and the job folder
kept none. The script is run here with a stand-in program."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[1]
          / "delfin" / "submit_templates" / "submit_turbomole.sh")


@pytest.mark.skipif(not (shutil.which("bash") and shutil.which("rsync")),
                    reason="needs bash and rsync, as the template does")
def test_the_results_reach_the_job_folder_and_the_scratch_is_removed(tmp_path):
    job = tmp_path / "job"
    scratch = tmp_path / "scratch"
    job.mkdir()
    scratch.mkdir()
    (job / "control").write_text("$title\n$end\n")
    prog = tmp_path / "fake_ridft"
    prog.write_text("#!/bin/sh\necho converged > ridft.out\n")
    prog.chmod(0o755)
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
           "SLURM_SUBMIT_DIR": str(job), "SLURM_JOB_ID": "42",
           "TMPDIR": str(scratch), "TM_COMMAND": str(prog)}
    proc = subprocess.run(["bash", str(SCRIPT)], cwd=job, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, proc.stderr
    assert (job / "ridft.out").read_text().strip() == "converged"
    assert not (scratch / "turbomole_42").exists()


@pytest.mark.skipif(not (shutil.which("bash") and shutil.which("rsync")),
                    reason="needs bash and rsync, as the template does")
def test_a_failed_program_still_copies_back_and_keeps_its_exit_code(tmp_path):
    job = tmp_path / "job"
    scratch = tmp_path / "scratch"
    job.mkdir()
    scratch.mkdir()
    prog = tmp_path / "fake_ridft"
    prog.write_text("#!/bin/sh\necho diverged > ridft.out\nexit 3\n")
    prog.chmod(0o755)
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
           "SLURM_SUBMIT_DIR": str(job), "SLURM_JOB_ID": "43",
           "TMPDIR": str(scratch), "TM_COMMAND": str(prog)}
    proc = subprocess.run(["bash", str(SCRIPT)], cwd=job, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 3
    assert (job / "ridft.out").read_text().strip() == "diverged"
