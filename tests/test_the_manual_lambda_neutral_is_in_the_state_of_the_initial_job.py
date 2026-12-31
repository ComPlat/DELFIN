"""In the manually route the lambda neutral single point is in the state of initial.out.

The four-point reorganisation energy (Nelsen 1987, doi:10.1021/ja00237a007)
takes the neutral at the ion's geometry: the neutral single point appended to
ox_step_1.inp (E_n_cation) or red_step_1.inp (E_n_anion) must be the same
electronic state as the neutral of initial.out.  The manually route writes
CONTROL BrokenSym_0 into the initial job, so with BrokenSym_0 = 1,1 the
neutral single point needs ``%scf BrokenSym 1,1 end`` too.  Without it,
lambda mixes a broken-symmetry neutral with a plain M=1 one, silently.

Without BrokenSym_0 nothing changes: the input is the one main writes,
byte for byte.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

_CONFIG = {"functional": "PBE0", "disp_corr": "D4", "ri_jkx": "RIJCOSX", "aux_jk": "def2/J",
           "relativity": "none", "implicit_solvation_model": "", "PAL": 4, "maxcore": 1000,
           "maxiter": 125, "main_basisset": "def2-SVP", "metal_basisset": "def2-TZVP",
           "charge": "0", "method": "manually", "multiplicity_0": "1", "ESD_modul": "no",
           "oxidation_steps": "1", "reduction_steps": "1",
           "multiplicity_ox1": "2", "multiplicity_red1": "2",
           "calc_prop_of_interest": "yes", "properties_of_interest": "",
           "reorganisation_energy": "lambda_p,lambda_m"}

_GEOMETRY = "3\nwater\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n"


class _OrcaWouldStart(Exception):
    pass


def _write_main_job(source, output, charge, multiplicity, *rest):
    broken_sym = rest[-1]
    with open(output, "w", encoding="utf-8") as handle:
        handle.write("! PBE0 def2-SVP OPT\n%pal nprocs 4 end\n%maxcore 1000\n%scf maxiter 125 end\n")
        if broken_sym:
            handle.write(f"{broken_sym}\n")
        handle.write(f"* xyzfile {charge} {multiplicity} {source}\n")


def _inputs_of_the_manual_steps(monkeypatch, tmp_path, broken_sym_0) -> dict:
    """ox_step_1.inp and red_step_1.inp as the manually route writes them."""
    from delfin.workflows.engine import classic

    monkeypatch.chdir(tmp_path)
    (tmp_path / "initial.xyz").write_text(_GEOMETRY, encoding="utf-8")
    monkeypatch.setattr(classic, "read_xyz_and_create_input3", _write_main_job)

    def _stop_before_orca(*args, **kwargs):
        raise _OrcaWouldStart

    monkeypatch.setattr(classic, "run_orca_with_intelligent_recovery", _stop_before_orca)
    config = {**_CONFIG, "BrokenSym_0": broken_sym_0}
    kwargs = {"solvent": "", "metals": [], "metal_basisset": "def2-TZVP",
              "main_basisset": "def2-SVP", "total_electrons_txt": 10,
              "include_excited_jobs": False, "ground_multiplicity": 1, "ground_broken_sym": "",
              "xyz_file": "initial.xyz", "output_file5": "ox_step_1.inp",
              "output_file6": "red_step_1.inp",
              **{key: "" for key in ("xyz_file2", "xyz_file3", "xyz_file4", "xyz_file8",
                                     "output_file7", "output_file8", "output_file9",
                                     "output_file10")}}
    jobs = {}
    manager = SimpleNamespace(_jobs=jobs, derive_core_bounds=lambda preferred_opt=None: (4, 4, 4))
    manager.add_job = lambda job: jobs.__setitem__(job.job_id, job)
    classic._populate_manual_jobs(manager, config, kwargs)
    written = {}
    for job_id, name in (("manual_ox1", "ox_step_1.inp"), ("manual_red1", "red_step_1.inp")):
        with pytest.raises(_OrcaWouldStart):
            jobs[job_id].work(4)
        written[name] = (tmp_path / name).read_text(encoding="utf-8")
    return written


def _neutral_job(text: str) -> str:
    return text.split("$new_job\n", 1)[1]


@pytest.mark.parametrize("name, job_base", [("ox_step_1.inp", "E_n_cation"),
                                            ("red_step_1.inp", "E_n_anion")])
def test_with_brokensym_0_the_lambda_neutral_is_broken_symmetry_too(monkeypatch, tmp_path, name,
                                                                    job_base):
    # the counterexample: initial job BS 1,1 at M=1, the ion a plain doublet
    written = _inputs_of_the_manual_steps(monkeypatch, tmp_path, "1,1")
    neutral = _neutral_job(written[name])
    assert f'%base "{job_base}"' in neutral
    assert "%scf BrokenSym 1,1 end\n" in neutral, neutral
    assert "BrokenSym 0,0" not in neutral
    assert neutral.rstrip().endswith(f"* xyzfile 0 1 {name[:-4]}.xyz")


#: What main (1d254bc98) writes for these two steps without BrokenSym_0.
_MAIN_OX_STEP_1 = (
    "! PBE0 def2-SVP OPT\n%pal nprocs 4 end\n%maxcore 1000\n%scf maxiter 125 end\n"
    "* xyzfile 1 2 initial.xyz\n"
    "\n$new_job\n! PBE0 def2-SVP D4 RIJCOSX def2/J\n%base \"E_n_cation\"\n%pal nprocs 4 end\n"
    "%maxcore 1000\n%scf maxiter 125 end\n\n* xyzfile 0 1 ox_step_1.xyz\n"
)
_MAIN_RED_STEP_1 = (
    "! PBE0 def2-SVP OPT\n%pal nprocs 4 end\n%maxcore 1000\n%scf maxiter 125 end\n"
    "* xyzfile -1 2 initial.xyz\n"
    "\n$new_job\n! PBE0 def2-SVP D4 RIJCOSX def2/J\n%base \"E_n_anion\"\n%pal nprocs 4 end\n"
    "%maxcore 1000\n%scf maxiter 125 end\n\n* xyzfile 0 1 red_step_1.xyz\n"
)


def test_without_brokensym_0_the_inputs_are_the_ones_main_writes(monkeypatch, tmp_path):
    written = _inputs_of_the_manual_steps(monkeypatch, tmp_path, "")
    assert written == {"ox_step_1.inp": _MAIN_OX_STEP_1, "red_step_1.inp": _MAIN_RED_STEP_1}
