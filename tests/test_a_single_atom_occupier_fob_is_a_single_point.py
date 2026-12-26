"""OCCUPIER computes the spin states of a single atom as single points.

User decision 2026-12-26.  The reference of a stability constant in a
non-coordinating solvent (toluene, DCM, CHCl3) is the bare metal ion, one
atom.  OCCUPIER wrote geom_opt_OCCUPIER (OPT) into every FoB, and ORCA 6.1.1
stops on "WARNING: Geometry optimization for a single atom requested!" with
no normal termination, so the ion got no spin state.  An atom has no
geometry: for exactly one atom the optimisation keyword is dropped and
XYZFile added, so ORCA still writes ``<base>.xyz``, which the next FoB reads
(measured with ORCA 6.1.1: Cu2+ single point with XYZFile writes input.xyz).
Every input of more than one atom is written as before; the CONTROL check of
geom_opt_OCCUPIER (it must start with OPT) is unchanged.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orca_input_corpus as corpus  # noqa: E402

from delfin.occupier import occupier_geometry_keywords, read_and_modify_file_OCCUPIER  # noqa: E402
from delfin.tools.occupier_opi import _bang_tokens  # noqa: E402


@pytest.mark.parametrize("setting, expected", [
    ("OPT", "XYZFile"),
    ("TIGHTOPT NOTRAH", "NOTRAH XYZFile"),
    ("VeryTightOpt", "XYZFile"),
])
def test_one_atom_drops_the_optimisation_and_keeps_the_rest(setting, expected):
    assert occupier_geometry_keywords({"geom_opt_OCCUPIER": setting}, 1) == expected


@pytest.mark.parametrize("n_atoms", [0, 2, 3, 57])
@pytest.mark.parametrize("config", [
    {"geom_opt_OCCUPIER": "OPT"},
    {"geom_opt_OCCUPIER": "TIGHTOPT NOTRAH"},
    {"geom_opt": "VeryTightOpt"},
    {},
])
def test_more_than_one_atom_keeps_the_setting_exactly(n_atoms, config):
    assert occupier_geometry_keywords(config, n_atoms) == str(
        config.get("geom_opt_OCCUPIER", config.get("geom_opt", "")))


def _fob_bang_line(tmp_path: Path, body: str, metals, **overrides) -> str:
    config = corpus._config(**overrides)
    corpus._xyz(tmp_path / "input.xyz", body)
    read_and_modify_file_OCCUPIER(1, "input2.inp", 2, 2, "water", metals, "def2-TZVP", "def2-SVP",
                                  config, "", work_dir=tmp_path)
    return (tmp_path / "input2.inp").read_text(encoding="utf-8").splitlines()[0]


def test_the_fob_of_a_bare_ion_is_a_single_point_that_writes_its_geometry(tmp_path):
    bang = _fob_bang_line(tmp_path, "Cu 0.000000 0.000000 0.000000\n", ["Cu"])
    words = bang.upper().split()
    assert not {"OPT", "TIGHTOPT", "VERYTIGHTOPT", "OPTTS"} & set(words)
    assert "XYZFILE" in words


def test_a_two_atom_fob_is_still_optimised(tmp_path):
    bang = _fob_bang_line(tmp_path, "Cu 0.0 0.0 0.0\nCl 2.2 0.0 0.0\n", ["Cu"])
    assert "OPT" in bang.split() and "XYZFile" not in bang


def test_the_composite_fob_of_a_bare_ion_is_a_single_point_too(tmp_path):
    bang = _fob_bang_line(tmp_path, "Cu 0.000000 0.000000 0.000000\n", ["Cu"], functional="r2SCAN-3c")
    assert bang.split()[1] == "r2SCAN-3c"
    assert "OPT" not in bang.upper().split() and "XYZFile" in bang


def test_the_opi_writer_takes_the_same_rule():
    config = dict(corpus._config())
    config["_found_metals"] = ["Cu"]
    one = _bang_tokens(config, qmmm_range=None, broken_sym="", pass_wavefunction="no", n_atoms=1)
    many = _bang_tokens(config, qmmm_range=None, broken_sym="", pass_wavefunction="no", n_atoms=6)
    assert "OPT" not in one and "XYZFile" in one
    assert "OPT" in many and "XYZFile" not in many


def test_the_control_check_still_wants_an_optimisation():
    from delfin.common.control_validator import _as_geom_opt
    with pytest.raises(ValueError):
        _as_geom_opt("SP")


# --- the stability constant in a non-coordinating solvent --------------------

_CU_AMMINE = "[Cu+2]([NH3])([NH3])([NH3])[NH3]"


def _stability_plan_in(tmp_path: Path, solvent: str):
    from delfin.config import _load_template_defaults
    from delfin.pipeline import PipelineContext
    from delfin.stability_constant import build_stability_constant_plan

    config = _load_template_defaults()
    config.update({"SMILES": _CU_AMMINE, "solvent": solvent, "PAL": "2",
                   "thdy_smiles_converter": "QUICK", "n_explicit_solvent": "6"})
    ctx = PipelineContext(
        config=config, control_file_path=tmp_path / "CONTROL.txt", input_file="input.txt",
        charge=2, PAL=2, multiplicity=2, solvent=solvent, metals=["Cu"],
        main_basisset="def2-SVP", metal_basisset="def2-TZVP", number_explicit_solv_molecules=0,
        total_electrons_txt=0, start_time=time.time(), name="test",
    )
    return build_stability_constant_plan(ctx)


def test_the_toluene_plan_has_the_bare_ion_and_no_solvent_job(tmp_path):
    pytest.importorskip("rdkit")
    plan = _stability_plan_in(tmp_path, "toluene")
    ids = {job.job_id: job for job in plan.jobs}
    assert "sc_solvent" not in ids
    assert "sc_solvent" not in ids["sc_postprocess"].dependencies
    assert ids["sc_solv_occ"].description == "SC: OCCUPIER for [M]"
    assert plan.analysis.solv_complex_smiles == "[Cu+2]"


def test_a_coordinating_plan_keeps_its_solvent_job(tmp_path):
    pytest.importorskip("rdkit")
    plan = _stability_plan_in(tmp_path, "water")
    ids = {job.job_id: job for job in plan.jobs}
    assert "sc_solvent" in ids and "sc_solvent" in ids["sc_postprocess"].dependencies
    assert ids["sc_solv_occ"].description == "SC: OCCUPIER for [M(Solv)_6]"


def test_the_bare_ion_occupier_starts_from_one_atom_without_converter_or_preopt(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    import threading

    import delfin.occupier as occupier
    import delfin.stability_constant as sc

    analysis = sc.analyze_complex(_CU_AMMINE, "toluene", 6)
    (tmp_path / "CONTROL.txt").write_text("charge=0\ninput_file=input.txt\nPAL=4\nmaxcore=1000\n",
                                          encoding="utf-8")
    solv_dir = tmp_path / "sc" / "solv_complex"

    def _must_not_run(*_args, **_kwargs):
        raise AssertionError("a single atom needs no SMILES build and no pre-optimisation")

    seen = {}
    monkeypatch.setattr(sc, "_convert_smiles_and_write", _must_not_run)
    monkeypatch.setattr(sc, "_run_preopt_sequence", _must_not_run)
    monkeypatch.setattr(occupier, "run_OCCUPIER",
                        lambda work_dir=None: seen.update(xyz=(work_dir / "input.xyz").read_text()))
    sc._run_solv_complex_occupier(solv_dir, analysis, {"maxcore": 1000}, "QUICK", ["XTB"],
                                  "toluene", 2, threading.RLock())
    assert seen["xyz"].splitlines() == ["1", "", "Cu   0.000000   0.000000   0.000000"]
    assert "charge=2" in (solv_dir / "solv_OCCUPIER" / "CONTROL.txt").read_text()


def test_the_bare_ion_postprocessing_reads_no_solvent_and_writes_the_cycle(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    import delfin.stability_constant as sc

    analysis = sc.analyze_complex(_CU_AMMINE, "toluene", 6)
    sc_dir = tmp_path / sc.THERMODYNAMICS_DIRNAME
    sc_dir.mkdir()
    initial = tmp_path / "initial.out"
    initial.write_text("", encoding="utf-8")
    energies = {"initial.out": -1866.0, "solv_complex.out": -1639.5, "calc.out": -56.5}
    read = []

    def fake_energy(path):
        read.append(Path(path).relative_to(tmp_path).as_posix())
        g = energies[Path(path).name]
        return sc.SpeciesEnergy(label="", folder="", charge=0, multiplicity=1,
                                e_el=g, g_rrho=0.0, g_total=g)

    monkeypatch.setattr(sc, "extract_free_energy", fake_energy)
    sc._run_postprocessing(sc_dir, initial, analysis, {}, 298.15, None)
    assert not any("solvent_" in p for p in read)
    text = (sc_dir / "STABILITY.txt").read_text(encoding="utf-8")
    assert "Toluene is non-coordinating" in text and "[M]^2+" in text


def test_a_bare_ion_run_never_reuses_the_reference_of_an_earlier_solvated_run(tmp_path, monkeypatch):
    # Review 2026-12-26: thermodynamics/solv_complex of an earlier water run
    # holds [Cu(H2O)6]; a toluene run must not take its start.txt, OCCUPIER
    # or FREQ job for the bare ion.
    pytest.importorskip("rdkit")
    import threading

    import delfin.occupier as occupier
    import delfin.stability_constant as sc

    analysis = sc.analyze_complex(_CU_AMMINE, "toluene", 6)
    solv_dir = tmp_path / "sc" / "solv_complex"
    solv_dir.mkdir(parents=True)
    (solv_dir / "start.txt").write_text("Cu 0 0 0\nO 2 0 0\nH 2.5 0.8 0\nH 2.5 -0.8 0\n", encoding="utf-8")
    monkeypatch.setattr(occupier, "run_OCCUPIER", lambda work_dir=None: None)
    blocker = sc.stale_reference_folder_blocker(solv_dir, analysis)
    assert "holds another species (H2CuO)" in blocker
    assert "the bare Cu ion (Cu)" in blocker
    with pytest.raises(RuntimeError, match="holds another species"):
        sc._run_solv_complex_occupier(solv_dir, analysis, {}, "QUICK", [], "toluene", 2, threading.RLock())
    # the bare ion's own start.txt is fine
    (solv_dir / "start.txt").write_text("Cu   0.000000   0.000000   0.000000\n", encoding="utf-8")
    assert sc.stale_reference_folder_blocker(solv_dir, analysis) is None


def test_a_solvated_run_never_reuses_the_bare_ion_of_an_earlier_run(tmp_path, monkeypatch):
    # Re-review 2026-12-26: the other direction.  A toluene run left the
    # 1-atom Cu2+ in solv_complex; a water run must not take it for
    # [Cu(H2O)6]2+, nor a reference with another m or another solvent.
    pytest.importorskip("rdkit")
    import threading

    import delfin.occupier as occupier
    import delfin.stability_constant as sc

    water = sc.analyze_complex(_CU_AMMINE, "water", 6)
    solv_dir = tmp_path / "sc" / "solv_complex"
    solv_dir.mkdir(parents=True)
    (solv_dir / "start.txt").write_text("Cu   0.000000   0.000000   0.000000\n", encoding="utf-8")
    monkeypatch.setattr(occupier, "run_OCCUPIER", lambda work_dir=None: None)
    blocker = sc.stale_reference_folder_blocker(solv_dir, water)
    assert "holds another species (Cu)" in blocker and "(H12CuO6)" in blocker
    with pytest.raises(RuntimeError, match="holds another species"):
        sc._run_solv_complex_occupier(solv_dir, water, {}, "QUICK", [], "water", 2, threading.RLock())
    # its own [Cu(H2O)6], every H as the reference SMILES states it, is fine ...
    aqua = "Cu 0 0 0\n" + "".join(f"O {i} 2 0\nH {i} 2.5 0.8\nH {i} 2.5 -0.8\n" for i in range(6))
    (solv_dir / "start.txt").write_text(aqua, encoding="utf-8")
    assert sc.stale_reference_folder_blocker(solv_dir, water) is None
    # ... but not for m = 4 or for methanol
    assert sc.stale_reference_folder_blocker(solv_dir, sc.analyze_complex(_CU_AMMINE, "water", 4))
    assert sc.stale_reference_folder_blocker(solv_dir, sc.analyze_complex(_CU_AMMINE, "methanol", 6))


def test_a_hydroxide_build_is_not_taken_for_the_aqua_reference(tmp_path):
    # Re-review 2026-12-26: main built the aqua reference as [Cu(OH)6]
    # (6 H instead of 12, another electron count).  Its heavy atoms are those
    # of [Cu(H2O)6]2+; the H count tells them apart, and the guard refuses.
    pytest.importorskip("rdkit")
    import delfin.stability_constant as sc

    water = sc.analyze_complex(_CU_AMMINE, "water", 6)
    solv_dir = tmp_path / "thermodynamics" / "solv_complex"
    solv_dir.mkdir(parents=True)
    hydroxide = "Cu 0 0 0\n" + "".join(f"O {i} 2 0\nH {i} 2.5 0.8\n" for i in range(6))
    (solv_dir / "start.txt").write_text(hydroxide, encoding="utf-8")
    blocker = sc.stale_reference_folder_blocker(solv_dir, water)
    assert str(solv_dir / "start.txt") in blocker
    assert "holds another species (H6CuO6)" in blocker
    assert "[M(Solv)_6] = [Cu+2]([OH2])([OH2])([OH2])([OH2])([OH2])([OH2]) (H12CuO6)" in blocker
    assert f"Delete or rename {solv_dir} and run again" in blocker
    with pytest.raises(ValueError, match=r"holds another species \(H6CuO6\)"):
        _stability_plan_in(tmp_path, "water")


def test_the_plan_refuses_a_stale_reference_folder(tmp_path):
    pytest.importorskip("rdkit")
    stale = tmp_path / "thermodynamics" / "solv_complex"
    stale.mkdir(parents=True)
    (stale / "start.txt").write_text("Cu 0 0 0\nO 2 0 0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="holds another species"):
        _stability_plan_in(tmp_path, "toluene")
    (stale / "start.txt").write_text("Cu 0 0 0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="holds another species"):
        _stability_plan_in(tmp_path, "water")
