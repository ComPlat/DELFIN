"""An sbatch option with its value attached is checked like the spaced one.

``calc_policy.sbatch_options`` read ``-t 72:00`` and ``--time=72:00`` but not
getopt's attached short form ``-t72:00`` (or ``-N4``), which sbatch accepts.
The word was dropped, the partition's MaxTime / MaxNodes were never compared,
and the job was admitted without a dialog (measured on origin/main 892d55cc1:
``sbatch -t72:00 job.sh`` -> admitted with "default time", while ``sbatch -t
72:00 job.sh`` was refused for exceeding the 1:00:00 limit).
"""
from __future__ import annotations

import pytest

from delfin.agent import calc_policy as C

LIMITS = {"MaxTime": "1:00:00", "MaxNodes": "2", "MaxCPUsPerNode": "32"}


@pytest.fixture
def job(tmp_path):
    (tmp_path / "w.inp").write_text("! HF def2-SVP\n* xyz 0 1\nO 0 0 0\n"
                                    "H 0 0.76 0.59\nH 0 -0.76 0.59\n*\n")
    (tmp_path / "job.sh").write_text("#!/bin/bash\norca w.inp\n")
    return tmp_path


def _verdict(cmd, cwd):
    return C.judge_command([cmd], cwd, lambda seg: False, kind="login_node",
                           limits_of=lambda name: LIMITS,
                           jobs_now=lambda: 0)


@pytest.mark.parametrize("cmd,why", [
    ("sbatch -t72:00 job.sh", "--time 72:00 exceeds the partition limit"),
    ("sbatch -N4 job.sh", "4 nodes exceed the partition limit 2"),
    ("sbatch -n64 job.sh", "64 cores exceed"),
])
def test_an_attached_short_option_is_checked(job, cmd, why):
    v = _verdict(cmd, job)
    assert not v.admit and why in v.reason, (cmd, v.reason)


def test_an_attached_short_option_in_the_script_is_checked(job):
    (job / "job.sh").write_text("#!/bin/bash\n#SBATCH -t72:00\norca w.inp\n")
    v = _verdict("sbatch job.sh", job)
    assert not v.admit and "--time 72:00 exceeds" in v.reason, v.reason


@pytest.mark.parametrize("cmd,why", [
    ("sbatch -t 72:00 job.sh", "--time 72:00 exceeds the partition limit"),
    ("sbatch --time=72:00 job.sh", "--time 72:00 exceeds the partition limit"),
    ("sbatch --nodes=4 job.sh", "4 nodes exceed the partition limit 2"),
])
def test_the_spaced_and_long_forms_are_refused_as_before(job, cmd, why):
    v = _verdict(cmd, job)
    assert not v.admit and why in v.reason, (cmd, v.reason)


def test_an_attached_value_is_read_as_its_long_option():
    assert C.sbatch_options("", ["-t30:00", "-N1", "-plong"]) == {
        "--time": "30:00", "--nodes": "1", "--partition": "long"}


def test_an_attached_value_within_the_limits_is_admitted(job):
    """Control: an attached value is read, not refused for its spelling."""
    v = _verdict("sbatch -t30:00 -N1 job.sh", job)
    assert v.admit, v.reason
