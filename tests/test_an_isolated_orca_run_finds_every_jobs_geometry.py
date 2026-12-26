"""An isolated ORCA run finds the geometry file of every job, not only the first.

``_run_orca_isolated`` copies only the input into iso_dir and runs ORCA
there, so a relative ``* xyzfile`` name must be made absolute.  Only the
first job was rewritten.  The ox_step_1 input with properties_of_interest
reads the neutral ``initial.xyz`` in its IP job (job 2): that name stayed
relative and ORCA 6.1.1 stopped with "There was a problem reading file:
initial.xyz" (measured on a water run).  A later job that reads the geometry
an earlier job of the same input wrote into iso_dir (``<stem>.xyz`` after an
OPT, or ``<%base>.xyz``) must stay relative: that file exists only there.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin import orca

_INPUT = """! HF STO-3G OPT
* xyzfile 1 2 initial.xyz

$new_job
! HF STO-3G
%base "ox_step_1_IP"
* xyzfile 0 1 initial.xyz

$new_job
! HF STO-3G
%base "E_n_cation"
* xyzfile 0 1 ox_step_1.xyz

$new_job
! HF STO-3G
%base "after"
* xyzfile 0 1 ox_step_1_IP.xyz
"""


@pytest.fixture
def iso_input(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("DELFIN_ORCA_PROGRESS", "0")
    monkeypatch.delenv("DELFIN_SCRATCH", raising=False)
    monkeypatch.delenv("ORCA_SCRDIR", raising=False)
    real = orca._cleanup_isolated_dir
    monkeypatch.setattr(orca, "_cleanup_isolated_dir",
                        lambda iso_dir, initial_delay=0.0: real(iso_dir, initial_delay=0.0))
    seen = {}

    def fake_run(orca_path, input_file_path, output_log, timeout=None, **kwargs):
        seen["text"] = Path(input_file_path).read_text(encoding="utf-8")
        seen["cwd"] = kwargs.get("working_dir")
        return True

    monkeypatch.setattr(orca, "_run_orca_subprocess", fake_run)
    (tmp_path / "initial.xyz").write_text("1\n\nH 0 0 0\n", encoding="utf-8")
    inp = tmp_path / "ox_step_1.inp"
    inp.write_text(_INPUT, encoding="utf-8")
    assert orca._run_orca_isolated("orca", inp, tmp_path / "ox_step_1.out")
    return tmp_path, seen


def _xyzfile_names(text: str) -> list[str]:
    return [line.split()[-1] for line in text.splitlines()
            if line.lower().lstrip("* ").startswith("xyzfile")]


def test_every_jobs_parent_geometry_is_absolute(iso_input):
    parent, seen = iso_input
    names = _xyzfile_names(seen["text"])
    assert names[0] == str(parent / "initial.xyz")
    assert names[1] == str(parent / "initial.xyz")


def test_a_geometry_an_earlier_job_writes_stays_relative(iso_input):
    _parent, seen = iso_input
    names = _xyzfile_names(seen["text"])
    assert names[2] == "ox_step_1.xyz"     # written by the OPT of job 1
    assert names[3] == "ox_step_1_IP.xyz"  # written by job 2 (%base)


def test_a_single_job_input_is_rewritten_as_before(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("DELFIN_ORCA_PROGRESS", "0")
    monkeypatch.delenv("DELFIN_SCRATCH", raising=False)
    monkeypatch.delenv("ORCA_SCRDIR", raising=False)
    seen = {}
    monkeypatch.setattr(orca, "_run_orca_subprocess",
                        lambda o, i, out, timeout=None, **k: seen.setdefault(
                            "text", Path(i).read_text(encoding="utf-8")) is not None)
    inp = tmp_path / "S0.inp"
    inp.write_text("! HF\n* xyzfile 0 1 S0.xyz\n", encoding="utf-8")
    orca._run_orca_isolated("orca", inp, tmp_path / "S0.out")
    assert _xyzfile_names(seen["text"]) == [str(tmp_path / "S0.xyz")]
