"""The installer's compile jobs follow the cores it may use, not OMP_NUM_THREADS.

GNU ``nproc`` answers ``OMP_NUM_THREADS`` when it is set, and clusters set it to
1 in every login shell. The installer took its default ``MAKE_JOBS`` from a bare
``nproc``, so on such a login node (HAICORE: 152 cores, 8 per user) OpenMPI was
built with ``make -j 1`` although the installer means to use up to eight.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
INSTALLER = REPO / "delfin" / "installers" / "install_delfin.sh"


def _function(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    return name + "() {" + text.split("\n" + name + "() {", 1)[1].split("\n}\n", 1)[0] + "\n}\n"


def _default_make_jobs(env: dict) -> str:
    return subprocess.run(
        ["bash", "-c", _function(INSTALLER, "default_make_jobs") + "default_make_jobs"],
        capture_output=True, text=True, timeout=30, check=True, env=env).stdout.strip()


def _gnu_like_nproc(tmp_path: Path, cores: str) -> str:
    """A stand-in for nproc that, like GNU nproc, prefers OMP_NUM_THREADS."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "nproc"
    fake.write_text('#!/bin/sh\n[ -n "${OMP_NUM_THREADS:-}" ] && { echo "$OMP_NUM_THREADS"; exit 0; }\n'
                    f'echo {cores}\n', encoding="utf-8")
    fake.chmod(0o755)
    return f"{bin_dir}{os.pathsep}{os.environ['PATH']}"


def test_omp_num_threads_one_still_builds_with_eight_jobs(tmp_path):
    path = _gnu_like_nproc(tmp_path, "152")
    assert _default_make_jobs({"PATH": path, "OMP_NUM_THREADS": "1"}) == "8"


def test_a_small_machine_gets_its_own_core_count(tmp_path):
    path = _gnu_like_nproc(tmp_path, "4")
    assert _default_make_jobs({"PATH": path, "OMP_NUM_THREADS": "1"}) == "4"


def test_no_usable_nproc_falls_back_to_four(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "nproc").write_text("#!/bin/sh\nexit 1\n", encoding="utf-8")
    (bin_dir / "nproc").chmod(0o755)
    path = f"{bin_dir}{os.pathsep}{os.environ['PATH']}"
    assert _default_make_jobs({"PATH": path}) == "4"


@pytest.mark.skipif(shutil.which("nproc") is None or not hasattr(os, "sched_getaffinity"),
                    reason="needs GNU nproc and CPU affinity (Linux)")
def test_the_real_nproc_under_omp_one_gives_the_affinity():
    expected = str(min(8, len(os.sched_getaffinity(0))))
    env = {"PATH": os.environ["PATH"], "OMP_NUM_THREADS": "1", "OMP_THREAD_LIMIT": "1"}
    assert _default_make_jobs(env) == expected


def test_an_explicit_make_jobs_is_kept():
    script = INSTALLER.read_text(encoding="utf-8")
    assert 'if [ -z "${MAKE_JOBS:-}" ]; then MAKE_JOBS="$(default_make_jobs)"; fi' in script
