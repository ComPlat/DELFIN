"""A small job asks for more memory than PAL x maxcore; a large one does not.

Seen 2026-12-06 on a compute node: a one-core ORCA optimisation at
``%maxcore 6000``, submitted from the dashboard with exactly 6000 MB, was
killed for memory ("2 oom_kill events") in its eighth cycle. MaxCore bounds
only ORCA's dominant work arrays: "Do not be surprised if the program takes
more than that ... you are well advised to provide a number that is no more
than 75-80% of your physical memory" (ORCA 6.1 manual, 2.1.3 Global Memory
Use).

Input: PAL and maxcore, through each route that writes ``--mem``. Output:
the memory asked for -- for at most eight cores a third above PAL x maxcore
(maxcore is then 75 % of it), at least 1024 MB more and at most 16000 MB
more; above eight cores PAL x maxcore, as before. One rule
(``slurm_submit.job_memory_mb``) for the dashboard, a remote cluster,
``delfin-step --slurm`` and the tools runtime.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pytest
import test_a_job_from_the_command_line_is_placed_like_one_from_the_dashboard as _placed

from delfin.slurm_submit import (
    SMALL_JOB_MAX_CORES,
    SMALL_JOB_MAX_ROOM_MB,
    job_memory_mb,
)

# Its stand-in sbatch, shared: it records the scripts without a real queue.
fake_sbatch = _placed.fake_sbatch


@pytest.mark.parametrize("pal, maxcore, asked", [
    (1, 6000, 8000),        # the job that was killed: 6000 MB is 75 % of 8000
    (4, 1000, 5334),        # a third above 4000, rounded up
    (1, 500, 1524),         # at least 1024 MB above
    (8, 3000, 32000),
    (8, 30000, 256000),     # at most 16000 MB above: within a 256 GB node
    (9, 6000, 54000),       # above eight cores: PAL x maxcore, as before
    (40, 6000, 240000),     # a full node, as before
])
def test_the_memory_a_job_asks_for(pal, maxcore, asked):
    assert job_memory_mb(pal, maxcore) == asked


def test_a_small_job_s_maxcore_is_at_most_three_quarters_of_its_memory():
    for pal in range(1, SMALL_JOB_MAX_CORES + 1):
        for maxcore in (250, 1000, 2000, 3000, 4000, 6000, 9000, 12000, 20000, 30000):
            asked = job_memory_mb(pal, maxcore)
            base = pal * maxcore
            assert asked - base <= SMALL_JOB_MAX_ROOM_MB
            if asked - base < SMALL_JOB_MAX_ROOM_MB:
                assert base <= 0.75 * asked, (pal, maxcore, asked)
            assert asked <= 256000, (pal, maxcore, asked)


def test_the_dashboard_asks_the_rule_for_an_orca_input(tmp_path):
    from delfin.dashboard.backend_slurm import SlurmJobBackend

    backend = SlurmJobBackend(submit_templates_dir=tmp_path)
    (tmp_path / "one.inp").write_text(
        "! PBE0 OPT def2-SVP\n%pal\n  nprocs 1\nend\n%maxcore 6000\n* xyz 0 1\nH 0 0 0\n*\n")
    assert backend._resolve_resources(str(tmp_path), inp_file="one.inp") == (1, 8000, 6000)
    (tmp_path / "one.inp").write_text(
        "! PBE0 OPT def2-SVP\n%pal\n  nprocs 40\nend\n%maxcore 6000\n* xyz 0 1\nH 0 0 0\n*\n")
    assert backend._resolve_resources(str(tmp_path), inp_file="one.inp") == (40, 240000, 6000)


def test_delfin_step_asks_what_the_dashboard_asks(fake_sbatch, tmp_path):
    from delfin import cli_step

    args = argparse.Namespace(step_name="orca_sp", geometry=None, work_dir=str(tmp_path),
                              slurm_time="2h")
    assert cli_step._submit_step_slurm(args, 2, {"maxcore": 3000}) == 0
    script_path = Path(fake_sbatch["calls"][-1][-1])
    assert not script_path.is_relative_to(tmp_path)
    script = script_path.read_text()
    assert f"#SBATCH --mem={job_memory_mb(2, 3000)}M" in script
    assert "#SBATCH --mem=8000M" in script


def test_the_tools_runtime_asks_what_the_dashboard_asks(fake_sbatch, tmp_path):
    from delfin.tools._runtime import RunStore, Runtime

    runtime = Runtime(RunStore(tmp_path / "store"))
    runtime.submit_application("any_app", cores=1, maxcore=6000, backend="slurm",
                               work_dir=tmp_path / "wd", slurm_time="1h")
    script = (tmp_path / "wd" / "submit.sh").read_text()
    assert "#SBATCH --mem=8000M" in script


@pytest.mark.parametrize("mode,pal,maxcore", [("fukui", 4, 3000), ("guppy", 1, 6000),
                                              ("delfin", 12, 3000)])
def test_the_room_is_asked_for_and_not_handed_to_orca(tmp_path, mode, pal, maxcore):
    """SLURM gets the room above PAL x maxcore; the job keeps its maxcore.

    Review 2026-12-06: ``submit_delfin`` divided the enlarged memory back by
    PAL, so DELFIN_MAXCORE became 4000 for maxcore 3000 at PAL 4 (and 8000
    for 6000 at PAL 1) and ORCA filled the room it was meant to leave.
    """
    from unittest.mock import patch
    from types import SimpleNamespace
    from delfin.dashboard.backend_slurm import SlurmJobBackend
    from delfin.slurm_submit import job_memory_mb
    calls = []

    def fake_run(cmd, *args, **kwargs):
        calls.append((cmd, kwargs.get("env") or {}))
        out = "Submitted batch job 9\n" if cmd[0] == "sbatch" else "JobId=9 JobState=RUNNING"
        return SimpleNamespace(returncode=0, stdout=out, stderr="")

    backend = SlurmJobBackend(str(tmp_path), slurm_profile="custom-cluster")
    with patch("delfin.dashboard.backend_slurm.subprocess.run", side_effect=fake_run), \
         patch("delfin.dashboard.backend_slurm.time.sleep"):
        backend.submit_delfin(job_dir=str(tmp_path), job_name="x", mode=mode,
                              time_limit="01:00:00", pal=pal, maxcore=maxcore)
    cmd, env = next(c for c in calls if c[0][0] == "sbatch")
    assert env.get("DELFIN_MAXCORE") == str(maxcore), env.get("DELFIN_MAXCORE")
    assert f"--mem={job_memory_mb(pal, maxcore)}M" in cmd, cmd
