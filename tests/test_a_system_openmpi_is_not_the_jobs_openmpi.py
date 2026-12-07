"""A system OpenMPI is not named the job's OpenMPI.

Seen after the 2026-12 maintenance of bwUniCluster: ``/usr/bin/mpirun``
became a link, through ``alternatives``, to a system OpenMPI 5 under
``/usr/mpi/gcc/``. The dashboard resolved the link, found an installation
that stood on its own and sent it as ``DELFIN_OMPI_HOME``: the job staged
OpenMPI 5 and it displaced DELFIN's own OpenMPI 4.1.8, the one ORCA 6.1 is
built against. ``test_backend_slurm.py::test_a_system_mpirun_is_not_staged``
failed on those nodes and passed everywhere else.

Input: the ``mpirun`` on PATH. Output: the OpenMPI the job is told to use --
an installation of the person's own, never one of the system's.
"""

from __future__ import annotations

from delfin.dashboard import backend_slurm
from delfin.dashboard.backend_slurm import SlurmJobBackend, _own_openmpi_home


def _install(root):
    (root / "bin").mkdir(parents=True)
    (root / "bin" / "mpirun").write_text("#!/bin/sh\n")
    (root / "bin" / "ompi_info").write_text("#!/bin/sh\n")
    return root


def test_an_mpirun_of_the_system_s_bin_is_the_system_s_whatever_it_links_to():
    for mpirun in ("/usr/bin/mpirun", "/bin/mpirun", "/usr/sbin/mpirun"):
        assert _own_openmpi_home(mpirun) == "", mpirun


def test_an_openmpi_under_usr_is_the_system_s():
    assert _own_openmpi_home("/usr/mpi/gcc/openmpi-5.0.10rc2/bin/mpirun") == ""
    assert _own_openmpi_home("/usr/local/openmpi/bin/mpirun") == ""
    assert _own_openmpi_home("/usr/lib64/openmpi/bin/mpirun") == ""


def test_an_openmpi_of_one_s_own_is_the_job_s(tmp_path):
    home = _install(tmp_path / "software" / "openmpi-4.1.8")
    assert _own_openmpi_home(str(home / "bin" / "mpirun")) == str(home)


def test_a_link_to_one_s_own_openmpi_is_followed(tmp_path):
    home = _install(tmp_path / "software" / "openmpi-4.1.8")
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin" / "mpirun").symlink_to(home / "bin" / "mpirun")
    assert _own_openmpi_home(str(tmp_path / "bin" / "mpirun")) == str(home)


def test_a_directory_without_ompi_info_is_no_openmpi(tmp_path):
    (tmp_path / "x" / "bin").mkdir(parents=True)
    (tmp_path / "x" / "bin" / "mpirun").write_text("#!/bin/sh\n")
    assert _own_openmpi_home(str(tmp_path / "x" / "bin" / "mpirun")) == ""


def test_the_job_is_not_told_the_system_s_openmpi(monkeypatch):
    monkeypatch.delenv("DELFIN_OMPI_HOME", raising=False)
    monkeypatch.setattr(backend_slurm.shutil, "which",
                        lambda name: "/usr/bin/mpirun" if name == "mpirun" else None)
    assert "DELFIN_OMPI_HOME" not in SlurmJobBackend._runtime_location_env()


def test_the_job_is_told_one_s_own_openmpi(monkeypatch, tmp_path):
    home = _install(tmp_path / "openmpi-4.1.8")
    monkeypatch.delenv("DELFIN_OMPI_HOME", raising=False)
    monkeypatch.setattr(backend_slurm.shutil, "which",
                        lambda name: str(home / "bin" / "mpirun") if name == "mpirun" else None)
    assert SlurmJobBackend._runtime_location_env()["DELFIN_OMPI_HOME"] == str(home)
