"""The OPI ORCA adapters hand on what their contracts declare.

Three OPI steps -- ``orca_goat_opi``, ``orca_mlip_opt_opi`` and
``orca_sp_opi`` -- declare capabilities in their ``StepContract``
(``produces_geometry``, ``produces=("geometry", "ensemble")``,
``produces=("gbw", ...)``).  The pipeline only advances ``current_geom``
from ``StepResult.geometry`` (delfin/tools/pipeline.py) and only wires
``moread`` when ``StepResult.artifacts['gbw']`` exists
(delfin/tools/_wiring.py).  This module holds one test per promise the
adapters did not keep.

The ORCA binary and OPI itself are stood in for, the way
``tests/test_opi_is_a_witness_when_it_is_there.py`` does: a stand-in
``opi.output.core.Output`` answers the convergence flags and an
``run_orca`` replacement writes the run's files into the working
directory.  Every ensemble text below is SYNTHETIC (invented numbers in
the comment-line format measured on ORCA 6.0.1/6.1.1 GOAT runs, see
tests/test_mlp_goat_ensemble_reader.py); no real ORCA output is used.
All tests run on a host without OPI installed.
"""

from __future__ import annotations

import sys
import types
from pathlib import Path

import pytest

# Water, the geometry every OPI test in the suite uses.
ELEMENTS = ["O", "H", "H"]
COORDS = [
    [0.0, 0.0, 0.1173],
    [0.0, 0.7572, -0.4692],
    [0.0, -0.7572, -0.4692],
]

SYNTH_ENSEMBLE = (
    "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"
    "3\n"
    "-76.4000000000 converged=true\n"
    "O 0.000000 0.000000 0.000000\n"
    "H 0.757000 0.586000 0.000000\n"
    "H -0.757000 0.586000 0.000000\n"
    "3\n"
    "-76.3990000000 converged=true\n"
    "O 0.000000 0.000000 0.100000\n"
    "H 0.757000 0.586000 0.100000\n"
    "H -0.757000 0.586000 0.100000\n"
)

SYNTH_GLOBAL_MIN = (
    "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"
    "3\n"
    "-76.4000000000\n"
    "O 0.000000 0.000000 0.000000\n"
    "H 0.757000 0.586000 0.000000\n"
    "H -0.757000 0.586000 0.000000\n"
)


def _stub_opi_output(monkeypatch, *, terminated=True, scf=True,
                     energy=-76.0):
    """A stand-in ``opi.output.core.Output`` so the OPI readers answer
    without OPI installed (same shape as the witness test's stub)."""
    class Output:
        def __init__(self, basename, *, working_dir=None, version_check=True):
            self.basename = basename

        def parse(self, *args, **kwargs):
            return None

        def terminated_normally(self):
            return terminated

        def scf_converged(self):
            return scf

        def get_final_energy(self):
            return energy

    core = types.ModuleType("opi.output.core")
    core.Output = Output
    monkeypatch.setitem(sys.modules, "opi", types.ModuleType("opi"))
    monkeypatch.setitem(sys.modules, "opi.output",
                        types.ModuleType("opi.output"))
    monkeypatch.setitem(sys.modules, "opi.output.core", core)


def _goat_run(monkeypatch, work_dir: Path, *, conftemp: float | None):
    """Stand in for the ORCA binary and the OPI input writer of one GOAT run.

    ``conftemp`` None writes a %goat block with no CONFTEMP (ORCA's own
    default 298.15 K, manual Table 4.10).
    """
    import delfin.orca as orca_module
    # Trigger adapter discovery first: it re-executes every adapter module
    # (delfin/tools/_registry.py::_reexec_module), which would overwrite a
    # patch applied before discovery.
    from delfin.tools._registry import get as _get_adapter
    _get_adapter("orca_goat_opi")
    import delfin.tools.adapters.orca_goat_opi as goat

    def fake_build(wd, **kwargs):
        block = ["%goat", "  maxiter 128"]
        if conftemp is not None:
            block.append(f"  conftemp {conftemp}")
        block.append("end")
        lines = [
            "# SYNTHETIC input written by the test, not ORCA output",
            "! XTB GOAT",
            *block,
            "* xyz 0 1",
            "O 0.0 0.0 0.1173",
            "H 0.0 0.7572 -0.4692",
            "H 0.0 -0.7572 -0.4692",
            "*",
        ]
        inp = Path(wd) / f"{kwargs.get('base_name', 'goat')}.inp"
        inp.write_text("\n".join(lines) + "\n")
        return inp

    def fake_run_orca(inp, out, **kwargs):
        d = Path(out).parent
        (d / "goat.finalensemble.xyz").write_text(SYNTH_ENSEMBLE)
        (d / "goat.globalminimum.xyz").write_text(SYNTH_GLOBAL_MIN)
        Path(out).write_text(
            "# SYNTHETIC -- not ORCA output\n"
            "****ORCA TERMINATED NORMALLY****\n")
        return True

    monkeypatch.setattr(goat, "build_goat_input", fake_build)
    monkeypatch.setattr(orca_module, "run_orca", fake_run_orca)


def _sp_run(monkeypatch, *, base_name="w", terminated=True, scf=True):
    """Stand in for the ORCA binary and the OPI input writer of one SP run."""
    import delfin.orca as orca_module
    from delfin.tools._registry import get as _get_adapter
    _get_adapter("orca_sp_opi")
    import delfin.tools.adapters.orca_sp_opi as sp

    def fake_build(wd, **kwargs):
        p = Path(wd) / f"{kwargs.get('base_name', 'calc')}.inp"
        p.write_text("# SYNTHETIC input written by the test, not ORCA output\n"
                     "! B3LYP def2-SVP\n* xyz 0 1\nO 0 0 0\n*\n")
        return p

    def fake_run_orca(inp, out, **kwargs):
        d = Path(out).parent
        Path(out).write_text(
            "# SYNTHETIC -- not ORCA output\n"
            "****ORCA TERMINATED NORMALLY****\n")
        (d / f"{base_name}.gbw").write_bytes(
            b"SYNTHETIC stand-in for the .gbw file; the readers never parse it")
        return True

    monkeypatch.setattr(sp, "_build_opi_input", fake_build)
    monkeypatch.setattr(orca_module, "run_orca", fake_run_orca)
    return sp


# --------------------------------------------------------------------------
# F1: GOAT Boltzmann weights follow the CONFTEMP of the run
# --------------------------------------------------------------------------

def test_goat_boltzmann_weights_use_the_conftemp_of_the_run(monkeypatch,
                                                            tmp_path):
    """F1: the GOAT step's weights are those of the run's CONFTEMP.

    ORCA manual 6.1.1, Table 4.10 (%goat block keywords): CONFTEMP 298.15
    "temperature used to compute the free energy, in Kelvin".  A run whose
    input says ``conftemp 400`` must report 400 K and the weights at 400 K,
    not the hard-coded 298.15 K.
    """
    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp=400.0)
    from delfin.tools._runner import run_step
    from delfin.tools.adapters.orca_goat_opi import _boltzmann_weights

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert res.ok, res.error
    d_e = 0.627509474  # 0.001 Eh in kcal/mol (CODATA 2018)
    expected_400 = _boltzmann_weights([0.0, d_e], 400.0)
    expected_298 = _boltzmann_weights([0.0, d_e], 298.15)
    assert res.data["temperature_k"] == pytest.approx(400.0)
    assert res.data["boltzmann_weights"] == pytest.approx(list(expected_400),
                                                          abs=1e-6)
    assert res.data["boltzmann_weights"] != pytest.approx(list(expected_298),
                                                         abs=1e-3)


def test_goat_without_conftemp_uses_the_manual_default_298_15(monkeypatch,
                                                               tmp_path):
    """Control for F1: no CONFTEMP in the input keeps ORCA's own default.

    Table 4.10 lists 298.15 K as CONFTEMP's default, so a run that did not
    set the option is weighted at 298.15 K -- green before and after F1's fix.
    """
    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp=None)
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert res.ok, res.error
    assert res.data["temperature_k"] == pytest.approx(298.15)


def test_a_non_numeric_conftemp_is_refused_not_guessed(monkeypatch,
                                                        tmp_path):
    """Fail closed: a CONFTEMP that is not a number of Kelvin stops the step.

    A weight is never computed at a guessed temperature -- and before the
    fix the option was not read at all, so 298.15 K was reported silently.
    """
    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp="hot")
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert not res.ok
    assert "conftemp" in (res.error or "").lower()
    assert "hot" in (res.error or "")


@pytest.mark.parametrize("bad", [0.0, -75.0])
def test_a_non_positive_conftemp_is_refused_not_weighted(monkeypatch,
                                                         tmp_path, bad):
    """Fail closed: a CONFTEMP of 0 or a negative number of Kelvin is refused.

    A temperature in Kelvin has no zero and no negative value; the ORCA
    manual Table 4.10 gives CONFTEMP as "temperature used to compute the
    free energy, in Kelvin" (default 298.15).  Refusing here is what keeps
    the reader from weighting an ensemble at 0 K (where the Boltzmann
    factor of every excited conformer underflows) or at a negative T.
    """
    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp=bad)
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert not res.ok
    assert "conftemp" in (res.error or "").lower()
    assert "positive" in (res.error or "").lower()
    assert "298.15" not in (res.error or "")


# --------------------------------------------------------------------------
# F2: GOAT hands its global minimum on as the step's geometry
# --------------------------------------------------------------------------

def test_goat_step_delivers_its_geometry_and_ensemble_to_the_next_step(
        monkeypatch, tmp_path):
    """F2: a GOAT step's StepResult carries the structures its contract says.

    ``OrcaGoatOpiAdapter`` declares ``produces_geometry = True`` and
    ``produces = ("geometry", "ensemble")``; the pipeline advances
    ``current_geom`` only from ``StepResult.geometry``
    (delfin/tools/pipeline.py) and a fan-out fed by ``ensemble`` reads
    ``result.artifacts['ensemble']`` (crest.py is the pattern).  A GOAT run
    that finished therefore has to hand on
    ``<base>.globalminimum.xyz`` as its geometry and the
    ``<base>.finalensemble.xyz`` as the ensemble artifact.
    """
    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp=None)
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert res.ok, res.error
    assert res.geometry is not None
    assert res.geometry == tmp_path / "goat.globalminimum.xyz"
    assert res.geometry.is_file()
    assert res.artifacts.get("ensemble") == tmp_path / "goat.finalensemble.xyz"


def test_a_goat_step_whose_launcher_reported_failure_hands_no_geometry_on(
        monkeypatch, tmp_path):
    """A GOAT run whose ORCA exit was a failure hands nothing on.

    ``run_goat`` (delfin/tools/adapters/orca_goat_opi.py, lines around the
    ``run_orca`` call) turns a parsed, terminated-normally output into
    ``ok=False`` when the launcher reports failure -- the ensemble files
    are then on disk and were read, but the step failed.  A failed step
    must not hand a geometry or an ensemble to the next one: the pipeline
    advances ``current_geom`` from ``StepResult.geometry`` unconditionally.
    """
    import delfin.orca as orca_module
    from delfin.tools._registry import get as _get_adapter
    _get_adapter("orca_goat_opi")
    import delfin.tools.adapters.orca_goat_opi as goat

    _stub_opi_output(monkeypatch)
    _goat_run(monkeypatch, tmp_path, conftemp=None)
    real_run = orca_module.run_orca

    def failing_launcher(*args, **kwargs):
        real_run(*args, **kwargs)      # writes the ensemble + output
        return False                    # ... but the exit was a failure

    monkeypatch.setattr(orca_module, "run_orca", failing_launcher)
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert not res.ok
    assert res.geometry is None
    assert "ensemble" not in res.artifacts


def test_a_failed_goat_step_delivers_no_geometry_and_no_ensemble(
        monkeypatch, tmp_path):
    """Control for F2: nothing is handed on by a GOAT run that failed."""
    _stub_opi_output(monkeypatch, terminated=False)
    _goat_run(monkeypatch, tmp_path, conftemp=None)
    from delfin.tools._runner import run_step

    res = run_step("orca_goat_opi", elements=ELEMENTS, coordinates=COORDS,
                   work_dir=tmp_path)

    assert res.status.value == "failed"
    assert res.geometry is None
    assert "ensemble" not in res.artifacts


# --------------------------------------------------------------------------
# F3: an optimisation that ended normally but did not converge is not a success
# --------------------------------------------------------------------------

def _mlip_run(monkeypatch, work_dir: Path, *, converged: bool,
              base_name="extopt"):
    """Stand in for the MLIP binary and the ORCA launcher of one ExtOpt run.

    The ``.out`` is SYNTHETIC and carries the two phrases the manual names
    for the two outcomes: "THE OPTIMIZATION HAS CONVERGED" (a converged
    job), and the normal-termination marker, which manual 4.1.12 says a
    non-converged optimisation can also carry.
    """
    import delfin.mlp_tools.orca_mlips as om
    import delfin.orca as orca_module
    from delfin.tools._registry import get as _get_adapter

    # Discovery re-executes the adapter modules; ask for the adapter first.
    _get_adapter("orca_mlip_opt_opi")
    import delfin.tools.adapters.orca_mlip_opt_opi as mlip

    monkeypatch.setattr(om, "detect_orca_mlips",
                        lambda *a, **k: {"available": True})

    def fake_build(wd, **kwargs):
        p = Path(wd) / f"{kwargs.get('base_name', base_name)}.inp"
        p.write_text("# SYNTHETIC input written by the test, not ORCA output\n"
                     "! Opt ExtOpt\n"
                     "%method\n"
                     '  ProgExt "orca-mlips-uma"\n'
                     '  Ext_Params "--device cpu"\n'
                     "end\n"
                     f"* xyzfile 0 1 {base_name}.xyz\n")
        return p

    def fake_run_orca(inp, out, **kwargs):
        d = Path(out).parent
        lines = [
            "# SYNTHETIC -- not ORCA output",
            "FINAL SINGLE POINT ENERGY (From external program)   -76.40",
        ]
        if converged:
            lines.append("        THE OPTIMIZATION HAS CONVERGED")
        else:
            # Manual 4.1.12: an optimisation that did not converge (here
            # stopped at the iteration limit) may still end normally.
            lines.append(
                "The optimization did not converge but reached the maximum "
                "number of optimization cycles.")
        lines.append("****ORCA TERMINATED NORMALLY****")
        Path(out).write_text("\n".join(lines) + "\n")
        (d / f"{base_name}.xyz").write_text(
            "3\n# SYNTHETIC geometry\n"
            "O 0.0 0.0 0.0\nH 0.757 0.586 0.0\nH -0.757 0.586 0.0\n")
        return True

    monkeypatch.setattr(mlip, "build_mlip_opt_input", fake_build)
    monkeypatch.setattr(orca_module, "run_orca", fake_run_orca)
    return mlip


def test_a_normal_termination_without_geometry_convergence_is_not_success(
        monkeypatch, tmp_path):
    """F3: an ExtOpt run that ended normally but did not converge has FAILED.

    ORCA manual 6.1.1, 4.1.12 ("Some General Notes on Geometry
    Optimization"): "Even if the optimization does not converge, the ORCA
    output may still end with ****ORCA TERMINATED NORMALLY****. Therefore do
    not rely on the presence of this line as an indicator of whether the
    geometry optimization is converged!"  The step therefore fails with
    ErrorKind.CONVERGENCE, the kind the pipeline already has for this
    (delfin/tools/orca_opt_opi.py), not SUCCESS with meaningful=True.
    """
    _mlip_run(monkeypatch, tmp_path, converged=False)
    from delfin.tools._runner import run_step
    from delfin.tools._types import ErrorKind, StepStatus

    res = run_step("orca_mlip_opt_opi", elements=ELEMENTS, coordinates=COORDS,
                   backend="uma", device="cpu", work_dir=tmp_path)

    assert res.status is StepStatus.FAILED
    assert res.error_kind is ErrorKind.CONVERGENCE
    assert res.data["meaningful"] is False
    assert res.data["geometry_converged"] is False
    assert res.geometry is None


def test_a_converged_extopt_run_is_a_success(monkeypatch, tmp_path):
    """Control for F3: a converged optimisation is SUCCESS, meaningful."""
    _mlip_run(monkeypatch, tmp_path, converged=True)
    from delfin.tools._runner import run_step
    from delfin.tools._types import ErrorKind, StepStatus

    res = run_step("orca_mlip_opt_opi", elements=ELEMENTS, coordinates=COORDS,
                   backend="uma", device="cpu", work_dir=tmp_path)

    assert res.status is StepStatus.SUCCESS, res.error
    assert res.error_kind is ErrorKind.NONE
    assert res.data["meaningful"] is True
    assert res.data["geometry_converged"] is True


# --------------------------------------------------------------------------
# F4: the optimised ExtOpt geometry is the step's geometry
# --------------------------------------------------------------------------

def test_the_optimised_extopt_geometry_is_the_steps_geometry(monkeypatch,
                                                              tmp_path):
    """F4: a converged ExtOpt step hands its optimised geometry on.

    ``OrcaMlipOptOpiAdapter`` declares ``produces_geometry = True`` and
    ``produces = ("qc_output", "geometry")``, but the geometry reached only
    ``data['geometry']`` as a string -- never ``StepResult.geometry``, which
    is the only place the pipeline takes ``current_geom`` from
    (delfin/tools/pipeline.py).  The next step therefore re-used the
    previous input geometry.  Compare orca_opt_opi.py, which passes
    ``geometry=geometry_out`` (a Path).
    """
    _mlip_run(monkeypatch, tmp_path, converged=True)
    from delfin.tools._runner import run_step

    res = run_step("orca_mlip_opt_opi", elements=ELEMENTS, coordinates=COORDS,
                   backend="uma", device="cpu", work_dir=tmp_path)

    assert res.ok, res.error
    assert isinstance(res.geometry, Path)
    assert res.geometry == tmp_path / "extopt.xyz"
    assert res.geometry.is_file()


def test_a_non_converged_extopt_step_hands_no_geometry_on(monkeypatch,
                                                           tmp_path):
    """Control for F4: no optimised geometry before convergence."""
    _mlip_run(monkeypatch, tmp_path, converged=False)
    from delfin.tools._runner import run_step

    res = run_step("orca_mlip_opt_opi", elements=ELEMENTS, coordinates=COORDS,
                   backend="uma", device="cpu", work_dir=tmp_path)

    assert not res.ok
    assert res.geometry is None


# --------------------------------------------------------------------------
# F5: the SP step hands its .gbw on, so the gbw -> moread wiring fires
# --------------------------------------------------------------------------

def test_the_sp_step_hands_on_the_gbw_the_moread_wiring_reads(
        monkeypatch, tmp_path):
    """F5: a finished orca_sp_opi run puts its .gbw into StepResult.artifacts.

    ``OrcaSpOpiAdapter`` declares ``produces = ("gbw", "qc_output",
    "property_json")``.  The pipeline's gbw -> moread rule
    (delfin/tools/_wiring.py, DEFAULT_RULES) injects only when
    ``current_artifacts['gbw']`` exists, and the classic orca adapter and
    opi_chain.collect_artifacts both put the .gbw there.  The SP adapter
    passed no artifacts at all, so a following ORCA step never got the
    orbitals.
    """
    _stub_opi_output(monkeypatch)
    _sp_run(monkeypatch, base_name="w")
    from delfin.tools._runner import run_step
    from delfin.tools._wiring import autowire_kwargs

    res = run_step("orca_sp_opi", elements=ELEMENTS, coordinates=COORDS,
                   functional="B3LYP", basis="def2-SVP", base_name="w",
                   work_dir=tmp_path)

    assert res.ok, res.error
    gbw = res.artifacts.get("gbw")
    assert gbw == tmp_path / "w.gbw"
    assert Path(gbw).is_file()
    # The real wiring rule, fed what the pipeline feeds it.
    kwargs = autowire_kwargs("orca_opt_opi", {}, {"gbw": gbw})
    assert kwargs.get("moread") == str(gbw)


def test_a_failed_sp_step_hands_on_no_gbw(monkeypatch, tmp_path):
    """Control for F5: an unconverged SCF hands no orbitals on."""
    _stub_opi_output(monkeypatch, terminated=True, scf=False)
    _sp_run(monkeypatch, base_name="w")
    from delfin.tools._runner import run_step

    res = run_step("orca_sp_opi", elements=ELEMENTS, coordinates=COORDS,
                   functional="B3LYP", basis="def2-SVP", base_name="w",
                   work_dir=tmp_path)

    assert not res.ok
    assert "gbw" not in res.artifacts


def test_the_sp_step_hands_on_the_property_json_only_when_orca_wrote_one(
        monkeypatch, tmp_path):
    """F5 sibling: the declared ``property_json`` port carries the real file.

    ``orca_sp_opi`` declares ``produces = ("gbw", "qc_output",
    "property_json")``; ORCA 6's structured output is ``<base>.property.json``
    (delfin/orca_read.py:948-958, produced by ``orca_2json <base> -property``,
    delfin/opi_witness.py:5).  The artifact is the file itself when it is
    there, and absent from the dict when it is not -- never a path to a
    file that does not exist.
    """
    _stub_opi_output(monkeypatch)
    _sp_run(monkeypatch, base_name="w")
    from delfin.tools._runner import run_step

    # Without a .property.json in the work dir the port stays empty.
    res = run_step("orca_sp_opi", elements=ELEMENTS, coordinates=COORDS,
                   functional="B3LYP", basis="def2-SVP", base_name="w",
                   work_dir=tmp_path)
    assert res.ok, res.error
    assert "property_json" not in res.artifacts

    # With the file there, the artifact is that very file.
    prop = tmp_path / "w.property.json"
    prop.write_text('{"SYNTHETIC": "not an ORCA property.json"}\n')
    res = run_step("orca_sp_opi", elements=ELEMENTS, coordinates=COORDS,
                   functional="B3LYP", basis="def2-SVP", base_name="w",
                   work_dir=tmp_path)
    assert res.ok, res.error
    assert res.artifacts.get("property_json") == prop
    assert res.artifacts["property_json"].is_file()
