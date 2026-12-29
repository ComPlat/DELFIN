"""A job appended after a broken-symmetry job does not run broken symmetry by accident.

ORCA 6.1.1 and 7.0.0 keep ``%scf BrokenSym NA,NB`` for every later
``$new_job`` job of the same input file (measured on a Cu(II)Cu(II) dimer:
an appended triplet single point reported the broken-symmetry singlet, an
appended EA job reported the parent dication's energy).  ``BrokenSym 0,0``
switches it off.  So DELFIN writes, into a job it appends:

* the job's own ``BrokenSym NA,NB`` when its own state is broken symmetry;
* ``BrokenSym 0,0`` when an earlier job of the file is broken symmetry;
* nothing otherwise -- every input without broken symmetry stays byte-identical.

After a broken-symmetry job the appended job also names its own start guess
(CONTROL ``initial_guess``, PModel when unset), so it does not start from the
broken-symmetry orbitals ORCA would otherwise hand over (manual 2.1.5).

The manually route hands CONTROL ``BrokenSym_0`` to the initial job, and the
collector warns about a job whose output shows the broken-symmetry banner
although its input asked for none.
"""

from __future__ import annotations

import logging
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.common.orca_input import job_requests_broken_symmetry, split_jobs

_GEOMETRY = "3\nwater\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n"

_CONFIG = {"functional": "PBE0", "disp_corr": "D4", "ri_jkx": "RIJCOSX", "aux_jk": "def2/J",
           "relativity": "none", "implicit_solvation_model": "", "PAL": 4, "maxcore": 1000,
           "maxiter": 125, "main_basisset": "def2-SVP", "metal_basisset": "def2-TZVP"}

_COMMON = dict(config=_CONFIG, solvent="", metals=[], main_basisset="def2-SVP",
               metal_basisset="def2-TZVP")


def _main_job(path: Path, broken_sym: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("! PBE0 def2-SVP FREQ\n%pal nprocs 4 end\n%maxcore 1000\n%scf maxiter 125 end\n"
                    + (broken_sym + "\n" if broken_sym else "")
                    + "* xyz 0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n*\n",
                    encoding="utf-8")
    path.with_suffix(".xyz").write_text(_GEOMETRY, encoding="utf-8")
    return path


def _append_ip_ea(inp: Path) -> None:
    from delfin.esd_input_generator import append_properties_of_interest_jobs
    append_properties_of_interest_jobs(inp_file=str(inp), xyz_file=inp.with_suffix(".xyz").name,
                                       base_charge=0, base_multiplicity=1, properties="IP,EA",
                                       **_COMMON)


def _append_reorganisation(inp: Path, own: str = "") -> None:
    from delfin.esd_input_generator import append_reorganisation_energy_jobs
    append_reorganisation_energy_jobs(inp_file=str(inp), neutral_charge=0, neutral_multiplicity=1,
                                      reorganisation_energy="lambda_p", mode="lambda_p",
                                      neutral_broken_sym=own, **_COMMON)


@pytest.mark.parametrize("text, expected", [
    ("%scf BrokenSym 1,1 end\n", True),
    ("%scf\n  BrokenSym 3,1\nend\n", True),
    ("%SCF brokensym 0,1 END\n", True),
    ("%scf FlipSpin 1\n  FinalMs 0\nend\n", True),
    ("%scf BrokenSym 0,0 end\n", False),
    ("# %scf BrokenSym 1,1 end\n", False),
    ("%scf maxiter 125 end\n", False),
])
def test_what_counts_as_a_broken_symmetry_request(text, expected):
    assert job_requests_broken_symmetry(text) is expected


def test_the_ip_and_ea_jobs_after_a_broken_symmetry_job_switch_it_off(tmp_path):
    inp = _main_job(tmp_path / "initial.inp", "%scf BrokenSym 1,1 end")
    _append_ip_ea(inp)
    jobs = split_jobs(inp.read_text(encoding="utf-8"))
    assert len(jobs) == 3
    assert job_requests_broken_symmetry(jobs[0])
    for job in jobs[1:]:
        assert job.count("%scf BrokenSym 0,0 end\n") == 1, job
        assert not job_requests_broken_symmetry(job)


def test_without_broken_symmetry_the_appended_jobs_stay_as_they_were(tmp_path):
    """The switch-off line is the only difference a broken-symmetry main job makes."""
    plain = _main_job(tmp_path / "plain" / "initial.inp", "")
    bs = _main_job(tmp_path / "bs" / "initial.inp", "%scf BrokenSym 1,1 end")
    for inp in (plain, bs):
        _append_ip_ea(inp)
        _append_reorganisation(inp)
    plain_jobs = split_jobs(plain.read_text(encoding="utf-8"))
    bs_jobs = split_jobs(bs.read_text(encoding="utf-8"))
    assert "BrokenSym" not in "".join(plain_jobs[1:])
    assert [job.replace("%scf BrokenSym 0,0 end\n", "").replace(" PModel\n", "\n")
            for job in bs_jobs[1:]] == plain_jobs[1:]


def _bang(job: str) -> list:
    return next(line for line in job.splitlines() if line.startswith("!")).split()


def test_after_a_broken_symmetry_job_the_appended_jobs_name_their_own_guess(tmp_path):
    inp = _main_job(tmp_path / "default" / "initial.inp", "%scf BrokenSym 1,1 end")
    _append_ip_ea(inp)
    _append_reorganisation(inp)
    for job in split_jobs(inp.read_text(encoding="utf-8"))[1:]:
        assert _bang(job)[-1] == "PModel", job              # CONTROL initial_guess unset

    from delfin.esd_input_generator import append_properties_of_interest_jobs
    inp2 = _main_job(tmp_path / "hcore" / "initial.inp", "%scf BrokenSym 1,1 end")
    append_properties_of_interest_jobs(inp_file=str(inp2), xyz_file="initial.xyz", base_charge=0,
                                       base_multiplicity=1, properties="IP",
                                       **{**_COMMON, "config": {**_CONFIG, "initial_guess": "HCore"}})
    assert _bang(split_jobs(inp2.read_text(encoding="utf-8"))[1])[-1] == "HCore"


def test_an_own_broken_symmetry_without_one_earlier_keeps_orcas_orbital_hand_over(tmp_path):
    # only a broken-symmetry job earlier in the file changes the guess
    inp = _main_job(tmp_path / "ox_step_1.inp", "")
    _append_reorganisation(inp, own="%scf BrokenSym 1,1 end")
    job = split_jobs(inp.read_text(encoding="utf-8"))[1]
    assert "PModel" not in _bang(job)
    inp2 = _main_job(tmp_path / "red_step_1.inp", "%scf BrokenSym 2,1 end")
    _append_reorganisation(inp2, own="%scf BrokenSym 1,1 end")
    assert _bang(split_jobs(inp2.read_text(encoding="utf-8"))[1])[-1] == "PModel"


def test_the_reorganisation_job_writes_its_own_broken_symmetry(tmp_path):
    # the charged job is not broken symmetry, the neutral is
    inp = _main_job(tmp_path / "ox_step_1.inp", "")
    _append_reorganisation(inp, own="%scf BrokenSym 1,1 end")
    job = split_jobs(inp.read_text(encoding="utf-8"))[1]
    assert "%scf BrokenSym 1,1 end\n" in job
    assert "BrokenSym 0,0" not in job

    # both are: still the neutral's own line, never the switch-off
    inp2 = _main_job(tmp_path / "red_step_1.inp", "%scf BrokenSym 2,1 end")
    _append_reorganisation(inp2, own="%scf BrokenSym 1,1 end")
    job2 = split_jobs(inp2.read_text(encoding="utf-8"))[1]
    assert "%scf BrokenSym 1,1 end\n" in job2
    assert "BrokenSym 0,0" not in job2


def test_the_reorganisation_job_after_a_broken_symmetry_job_switches_it_off(tmp_path):
    inp = _main_job(tmp_path / "ox_step_1.inp", "%scf\n  BrokenSym 1,1\nend")
    _append_reorganisation(inp)
    job = split_jobs(inp.read_text(encoding="utf-8"))[1]
    assert job.count("%scf BrokenSym 0,0 end\n") == 1


def test_a_switched_off_or_commented_broken_symmetry_is_not_one(tmp_path):
    for name, line in (("a.inp", "%scf BrokenSym 0,0 end"), ("b.inp", "# %scf BrokenSym 1,1 end")):
        inp = _main_job(tmp_path / name, line)
        _append_ip_ea(inp)
        assert "BrokenSym 0,0" not in "".join(split_jobs(inp.read_text(encoding="utf-8"))[1:])


# ---------------------------------------------------------------- manually route

class _Written(Exception):
    pass


@pytest.mark.parametrize("control_value, handed, expected", [
    ("1,1", "", "%scf BrokenSym 1,1 end"),
    (["3", "1"], "", "%scf BrokenSym 3,1 end"),
    ("", "", ""),
    ("1,1", "%scf BrokenSym 2,2 end", "%scf BrokenSym 2,2 end"),
])
def test_the_manual_initial_job_takes_brokensym_0(monkeypatch, tmp_path, control_value, handed,
                                                  expected):
    from delfin.workflows.engine import classic

    seen = {}

    def _capture_broken_sym(*args):
        seen["broken_sym"] = args[-1]
        raise _Written

    monkeypatch.setattr(classic, "read_and_modify_file_1", _capture_broken_sym)
    config = {"charge": "0", "BrokenSym_0": control_value, "ESD_modul": "no",
              "oxidation_steps": "", "reduction_steps": ""}
    kwargs = {"solvent": "", "metals": [], "metal_basisset": "def2-TZVP", "main_basisset": "def2-SVP",
              "total_electrons_txt": 10, "include_excited_jobs": True, "ground_multiplicity": 1,
              "ground_broken_sym": handed, "input_file_path": str(tmp_path / "input.txt"),
              "output_initial": str(tmp_path / "initial.inp"),
              **{key: "" for key in ("xyz_file", "xyz_file2", "xyz_file3", "xyz_file4", "xyz_file8",
                                     "output_file5", "output_file6", "output_file7", "output_file8",
                                     "output_file9", "output_file10")}}
    jobs = {}
    manager = SimpleNamespace(_jobs=jobs, derive_core_bounds=lambda preferred_opt=None: (1, 1, 1))
    manager.add_job = lambda job: jobs.__setitem__(job.job_id, job)
    classic._populate_manual_jobs(manager, config, kwargs)
    with pytest.raises(_Written):
        jobs["manual_initial"].work(1)
    assert seen["broken_sym"] == expected


# ---------------------------------------------------------------- collector

_MARK = "                 $$$$$$$$$$$$$$$$  JOB NUMBER  {n} $$$$$$$$$$$$$$\n"
_BANNER = "The Broken Symmetry feature is operative\n"


def _output(path: Path, second_job_lines: str, second_banner: bool) -> Path:
    """An ORCA 6.1.1-shaped two-job output: input echo, job markers, banners."""
    echo = ["! PBE0 def2-SVP", "%scf BrokenSym 1,1 end", "* xyz 0 1", "O 0 0 0", "*",
            "$new_job", "! PBE0 def2-SVP", '%base "x_EA"', *second_job_lines.splitlines(),
            "* xyzfile -1 2 initial.xyz"]
    text = ["                                       INPUT FILE\n", "=" * 80 + "\n"]
    text += [f"|{i:3d}> {line}\n" for i, line in enumerate(echo, start=1)]
    text += [f"|{len(echo) + 1:3d}>                          ****END OF INPUT****\n"]
    text += [_MARK.format(n=1), _BANNER, "FINAL SINGLE POINT ENERGY      -76.1\n"]
    text += [_MARK.format(n=2)] + ([_BANNER] if second_banner else [])
    text += ["FINAL SINGLE POINT ENERGY      -76.2\n", "****ORCA TERMINATED NORMALLY****\n"]
    path.write_text("".join(text), encoding="utf-8")
    return path


def test_the_collector_warns_about_a_job_that_ran_broken_symmetry_unasked(tmp_path, caplog):
    from delfin.reporting.delfin_collector import warn_unrequested_broken_symmetry

    out = _output(tmp_path / "initial.out", "", second_banner=True)
    with caplog.at_level(logging.WARNING):
        assert warn_unrequested_broken_symmetry(out) == [2]
    assert "initial.out job 2 ran broken symmetry" in caplog.text


@pytest.mark.parametrize("second_job_lines, banner", [
    ("%scf BrokenSym 0,0 end", False),   # switched off: ORCA prints no banner
    ("%scf BrokenSym 1,1 end", True),    # its own broken symmetry: asked for
])
def test_the_collector_stays_silent_when_the_banner_was_asked_for(tmp_path, caplog,
                                                                  second_job_lines, banner):
    from delfin.reporting.delfin_collector import warn_unrequested_broken_symmetry

    out = _output(tmp_path / "initial.out", second_job_lines, second_banner=banner)
    with caplog.at_level(logging.WARNING):
        assert warn_unrequested_broken_symmetry(out) == []
    assert "ran broken symmetry" not in caplog.text


def test_the_collector_reads_the_input_file_when_the_output_has_no_echo(tmp_path):
    from delfin.reporting.delfin_collector import warn_unrequested_broken_symmetry

    out = tmp_path / "ox_step_1.out"
    out.write_text(_MARK.format(n=1) + _BANNER + _MARK.format(n=2) + _BANNER, encoding="utf-8")
    fixed = _main_job(tmp_path / "fixed" / "ox_step_1.inp", "%scf BrokenSym 1,1 end")
    _append_reorganisation(fixed)
    # job 2 of this input switches broken symmetry off, so a banner there is a leak too
    assert warn_unrequested_broken_symmetry(out, fixed) == [2]
    own = _main_job(tmp_path / "own" / "ox_step_1.inp", "%scf BrokenSym 1,1 end")
    _append_reorganisation(own, own="%scf BrokenSym 1,1 end")
    assert warn_unrequested_broken_symmetry(out, own) == []


# ------------------------------------------- IP/EA ions of a many-spin BS parent

@pytest.mark.parametrize("parent_broken_sym, warned", [
    ("%scf BrokenSym 3,1 end", True),
    ("%scf\n  BrokenSym 5,5\nend", True),
    ("%scf BrokenSym 1,1 end", False),
    ("", False),
])
def test_ip_ea_ions_of_a_parent_with_more_than_two_bs_spins_are_warned_about(
        tmp_path, caplog, parent_broken_sym, warned):
    """The IP/EA ions are plain M=2: right for BS 1,1, maybe not for NA+NB > 2."""
    inp = _main_job(tmp_path / "initial.inp", parent_broken_sym)
    with caplog.at_level(logging.WARNING, logger="delfin"):
        _append_ip_ea(inp)
    records = [r for r in caplog.records
               if r.levelno == logging.WARNING and "IP/EA ions" in r.getMessage()]
    assert len(records) == (1 if warned else 0), caplog.text
    if warned:
        message = records[0].getMessage()
        assert "plain M=2 from a fresh guess" in message
        assert "Planned" in message and "ox/red step 1" in message
    # the warning changes nothing in the input: the ions are what a BS 1,1 parent gets
    reference = _main_job(tmp_path / "reference" / "initial.inp",
                          "%scf BrokenSym 1,1 end" if parent_broken_sym else "")
    _append_ip_ea(reference)
    assert (split_jobs(inp.read_text(encoding="utf-8"))[1:]
            == split_jobs(reference.read_text(encoding="utf-8"))[1:])


@pytest.mark.parametrize("text, sites", [
    ("%scf BrokenSym 3,1 end\n", (3, 1)),
    ("%scf\n  brokensym 5,5\nend\n", (5, 5)),
    ("%scf BrokenSym 0,0 end\n", None),
    ("# %scf BrokenSym 3,1 end\n", None),
    ("%scf FlipSpin 1\n  FinalMs 0\nend\n", None),
])
def test_the_broken_symmetry_sites_of_a_job(text, sites):
    from delfin.common.orca_input import broken_symmetry_sites
    assert broken_symmetry_sites(text) == sites
