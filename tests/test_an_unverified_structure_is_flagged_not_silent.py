"""A structure without a verified minimum is flagged everywhere; a skipped frequency is made up.

Package c1-imag-result-acted-on.  Every case drives the REAL classic engine
(``execute_classic_workflows`` -> ``_populate_classic_jobs`` -> the job work
closures -> ``run_IMAG`` -> the new ``_flag_step_minimum``), with ORCA replaced
by a fake that writes recorded outputs -- no ORCA runs.  Red on origin/main:
that tree has no ``delfin/workflows/engine/verified_minimum.py`` (the import
below fails) and none of its six ``run_IMAG`` sites looks at the result, so no
``minimum_flags.json`` and no DELFIN.txt flag line can exist there.  The
control at the end passes on both trees.

Wording pinned here is the 2026-12-26 maintainer decision: flag, keep the
values; never skip, never withhold what was computed.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin import imag
from delfin.imag import ImagResult, eliminate_imaginary_modes

# NOTE: delfin.workflows.engine.verified_minimum is imported inside the cases
# that need it -- the control at the end must stay importable (and green) on
# origin/main, where that module does not exist yet.

# ---------------------------------------------------------------- fixtures

# input.txt is DELFIN's plain block (element x y z lines, no xyz header --
# read_and_modify_file_1 takes every line as an atom); .xyz files carry the header.
_GEOM_BLOCK = ("N  0.000000  0.000000  0.000000\nH  0.000000  0.940000  0.000000\n"
               "H  0.814064 -0.470000  0.000000\nH -0.814064 -0.470000  0.000000\n")
_GEOM_XYZ = "4\n\n" + _GEOM_BLOCK

_ATOMS_BOHR = ("$atoms\n4\nN 14.007 0 0 0\nH 1.008 0 1.78 0\n"
               "H 1.008 1.54 -0.89 0\nH 1.008 -1.54 -0.89 0\n")

_MIN_FREQS = [0.0] * 6 + [1000.0, 1100.0, 1600.0, 3400.0]

_STEP_OUT = ("FINAL SINGLE POINT ENERGY     -56.432100000000\n"
             "\n\n-------------------------------------------------------------\n"
             "                         THERMOCONTRIBUTOR                         \n"
             "-------------------------------------------------------------\n"
             "\n"
             " Final Gibbs free energy is      -56.440000000 Eh\n"
             "\n****ORCA TERMINATED NORMALLY****\n")

_REF_SP_OUT = "FINAL SINGLE POINT ENERGY     -56.432000000000\n"
_UP_SP_OUT = "FINAL SINGLE POINT ENERGY     -56.400000000000\n"  # above the saddle


def _hess_text(freqs) -> str:
    rows = "\n".join(f"{i:5d} {f:24.10f}" for i, f in enumerate(freqs))
    return (f"\n$vibrational_frequencies\n{len(freqs)}\n{rows}\n\n$normal_modes\n\n{_ATOMS_BOHR}")


def _write_hess(path: Path, freqs) -> None:
    path.write_text(_hess_text(freqs), encoding="utf-8")


def _control_text(**overrides: str) -> str:
    from delfin.define import TEMPLATE

    text = TEMPLATE
    base = {"input_file": "input.txt", "charge": "0", "solvent": "water",
            "method": "classic", "smiles_converter": "NORMAL", "global_optimizer": "none",
            "XTB_preOPT": "no", "XTB_GOAT": "no", "CREST": "no", "XTB_SOLVATOR": "no",
            "IMAG": "no", "calc_initial": "yes", "oxidation_steps": "", "reduction_steps": "",
            "ESD_modul": "no", "hyperpol_xTB": "no", "tadf_xTB": "no",
            "co2_coordination": "off", "thermodynamics": "no", "ESD_modus": "tddft"}
    for key, value in {**base, **overrides}.items():
        pattern = rf"(?m)^{re.escape(key)}\s*=.*$"
        if not re.search(pattern, text):
            continue
        text = re.sub(pattern, f"{key}={value}", text)
    return text


class _FakeOrca:
    """Writes recorded outputs; per-step behaviour from a plan dict.

    plan[step] keys: ``freqs`` (hess content; None -> no .hess), ``out``
    (bytes written to the step .out), ``skip_freq`` (also leaves a
    frequency-free ``<step>.retry4.inp``), ``forced`` ('fail' | 'minimum').
    IMAG displacement single points always come back ABOVE the saddle, so an
    IMAG round ends 'no displacement ... lowered the energy'.
    """

    def __init__(self, plan):
        self.plan = plan
        self.calls = []  # (inp_name, input_text) in call order

    def __call__(self, inp, out, **kwargs):
        inp, out = Path(inp), Path(out)
        self.calls.append((inp.name, inp.read_text(encoding="utf-8", errors="replace")))
        stem = inp.name
        if "forcedfreq" in stem:
            step = stem.split(".")[0]
            mode = self.plan.get(step, {}).get("forced", "fail")
            if mode == "minimum":
                out.write_text(_STEP_OUT, encoding="utf-8")
                _write_hess(inp.parent / f"{step}.hess", self.plan[step].get("min_freqs", _MIN_FREQS))
                return True
            out.write_text("ERROR\n", encoding="utf-8")
            return False
        if "_imag" in stem or "_ref" in stem:
            out.write_text(_UP_SP_OUT, encoding="utf-8")
            return True
        step = inp.stem
        spec = self.plan.get(step, {})
        payload = spec.get("out", _STEP_OUT)
        if isinstance(payload, str):
            payload = payload.encode()
        out.write_bytes(payload)
        (inp.parent / f"{step}.xyz").write_text(_GEOM_XYZ, encoding="utf-8")
        if spec.get("skip_freq"):
            retry = inp.read_text(encoding="utf-8", errors="replace")
            retry = re.sub(r"(?m)^(! .*)\b(?:NUM)?FREQ\b(.*)$", r"\1\2", retry)
            (inp.parent / f"{step}.retry4.inp").write_text(retry, encoding="utf-8")
        freqs = spec.get("freqs", _MIN_FREQS)
        if freqs is None and "hess_text" in spec:
            # a corrupt/truncated .hess written verbatim (never-parse shapes)
            (inp.parent / f"{step}.hess").write_text(spec["hess_text"], encoding="utf-8")
        if freqs is not None:
            _write_hess(inp.parent / f"{step}.hess", freqs)
        return True


def _drive(tmp_path, monkeypatch, plan, *, control_overrides=None, config_extra=None):
    """Run the real classic engine in *tmp_path* with the fake ORCA; returns
    (result, fake, record_dict)."""
    import delfin.workflows.engine.classic as classic
    from delfin.global_manager import get_global_manager
    from delfin.workflows.engine.classic import execute_classic_workflows
    from delfin.workflows.engine import verified_minimum as vm

    monkeypatch.chdir(tmp_path)
    overrides = {"IMAG": "no", "oxidation_steps": "1", "reduction_steps": ""}
    overrides.update(control_overrides or {})
    (tmp_path / "CONTROL.txt").write_text(_control_text(**overrides), encoding="utf-8")
    (tmp_path / "input.txt").write_text(_GEOM_BLOCK, encoding="utf-8")
    for name in ("initial.xyz", "red1.xyz", "red2.xyz", "ox1.xyz", "ox2.xyz"):
        (tmp_path / name).write_text(_GEOM_XYZ, encoding="utf-8")

    fake = _FakeOrca(plan)
    monkeypatch.setattr(classic, "run_orca_with_intelligent_recovery", fake)
    import delfin.orca as orca_module
    monkeypatch.setattr(orca_module, "run_orca_with_intelligent_recovery", fake)

    config = {"charge": "0", "solvent": "water", "method": "classic",
              "oxidation_steps": overrides["oxidation_steps"],
              "reduction_steps": overrides["reduction_steps"],
              "IMAG": overrides["IMAG"], "main_basisset": "def2-SVP",
              "metal_basisset": "def2-SVP", "functional": "PBE0", "maxcore": "500",
              "PAL": "2", "parallel_workflows": "disable", "ri_jkx": "", "aux_jk": "",
              "calc_initial": "yes", "ESD_modul": "no"}
    config.update(config_extra or {})

    kwargs = {
        "total_electrons_txt": 10, "xyz_file": "initial.xyz", "xyz_file2": "red1.xyz",
        "xyz_file3": "red2.xyz", "xyz_file4": "ox1.xyz", "xyz_file8": "ox2.xyz",
        "output_file5": "ox_step_1.inp", "output_file9": "ox_step_2.inp",
        "output_file10": "ox_step_3.inp", "output_file6": "red_step_1.inp",
        "output_file7": "red_step_2.inp", "output_file8": "red_step_3.inp",
        "solvent": "water", "metals": [], "metal_basisset": "def2-SVP",
        "main_basisset": "def2-SVP", "broken_sym": "", "input_file_path": "input.txt",
        "output_initial": "initial.inp", "ground_multiplicity": 1,
        "include_excited_jobs": True,
    }
    fake.config = config  # the reader test feeds the summary writer the run's own config
    gm = get_global_manager()
    gm.initialize({"PAL": "2", "maxcore": "500", "parallel_workflows": "disable"})
    try:
        result = execute_classic_workflows(config, allow_parallel=False, **kwargs)
    finally:
        gm.shutdown()
    return result, fake, vm.read_record(tmp_path)


@pytest.fixture
def displace_patched(monkeypatch):
    """IMAG displacements like tests/test_imag_takes_a_saddle_to_a_minimum: the
    real $normal_modes of a synthetic hess are not worth writing -- the fake
    single points come back uphill whatever the displacement is."""

    def displace(hess_path, mode, max_shift):
        return {side: [("N", 0.0, 0.0, -sign * max_shift / 4), ("H", 0.0, 0.94, sign * max_shift),
                       ("H", 0.814064, -0.47, sign * max_shift), ("H", -0.814064, -0.47, sign * max_shift)]
                for side, sign in (("pos", 1.0), ("neg", -1.0))}

    monkeypatch.setattr(imag, "displaced_geometries", displace)


# ------------------------------------------------------------------- J1

def test_j1_an_unresolved_imag_reports_same_numbers_and_flags_itself_and_downstream(
        tmp_path, monkeypatch, displace_patched):
    """IMAG runs and ends unresolved (no displacement lowered the energy); the
    step's thermochemistry bytes stay what the run wrote, the record carries
    the saddle sentence, and ox_step_1/2 are flagged via the one cascade --
    every job still COMPLETED, none skipped."""
    saddle = [0.0] * 6 + [-300.0, 1000.0, 1600.0, 3400.0]
    result, fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": saddle}},
        control_overrides={"IMAG": "yes", "oxidation_steps": "1,2"})

    assert not result.failed and not result.skipped, "flagging must never skip a job"
    # values byte-identical: the step .out still holds exactly what the fake wrote
    assert (tmp_path / "initial.out").read_bytes() == _STEP_OUT.encode()
    assert "Final Gibbs free energy" in (tmp_path / "initial.out").read_text()

    entry = record["initial"]
    assert entry["verified"] is False and entry["hess_read"] is True
    assert "saddle, not a verified minimum" in entry["note"]
    assert "1 imaginary mode" in entry["note"] and "-300 cm-1" in entry["note"]
    assert "after 1 IMAG round(s)" in entry["note"]
    assert "reason: no displacement along the imaginary mode lowered the energy" in entry["note"]

    for stage in ("ox_step_1", "ox_step_2"):
        assert record[stage]["inherited_note"] == entry["note"], \
            "downstream stage carries the upstream sentence via _downstream_stages"

    # The (c) reader on the product path: the run-summary writer reads the
    # record from its output_dir (cli_report.py / cli.py call this function).
    from delfin.reporting.delfin_reports import generate_summary_report_DELFIN

    generate_summary_report_DELFIN(charge=0, multiplicity=1, solvent="water",
                                   E_ox=None, E_ox_2=None, E_ox_3=None,
                                   E_red=None, E_red_2=None, E_red_3=None,
                                   E_00_t1=None, E_00_s1=None, metals=[],
                                   metal_basisset="", NAME="t", main_basisset="def2-SVP",
                                   config=fake.config, duration=0.0, E_ref=None,
                                   output_dir=tmp_path)
    report_text = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
    assert "STRUCTURES WITHOUT A VERIFIED MINIMUM" in report_text
    assert "saddle, not a verified minimum" in report_text
    assert "stands downstream of a flagged structure" in report_text


# ------------------------------------------------------------------- J2

def test_j2_skip_freq_is_not_resolved_forces_an_escalated_frequency(tmp_path, monkeypatch):
    """No .hess (skip_freq) must NOT count resolved (red on main: resolved=True
    there); the forced NumFreq job runs with the recovery's escalation; when it
    fails the record says 'frequencies not computed' and the step's output
    offers no Gibbs value."""
    result, fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": None, "skip_freq": True,
                                            "out": _STEP_OUT.replace(
                                                " Final Gibbs free energy is      -56.440000000 Eh\n",
                                                "")}},
        control_overrides={"IMAG": "yes", "oxidation_steps": ""})
    assert not result.failed and not result.skipped

    forced = [c for c in fake.calls if "forcedfreq" in c[0]]
    assert forced, "the forced frequency job was scheduled"
    text = forced[0][1]
    assert re.search(r"(?m)^! .*NumFreq", text), "forced input runs NumFreq"
    assert re.search(r"(?m)^\s*Convergence VeryTight", text), "recovery's tighter SCF"

    entry = record["initial"]
    assert entry["verified"] is False and entry["hess_read"] is False
    assert "frequencies not computed" in entry["note"]
    assert "skip_freq" in entry["note"]

    from delfin.energies import find_gibbs_energy
    assert find_gibbs_energy(str(tmp_path / "initial.out")) is None, \
        "no Gibbs value is reported for the frequency-less step"
    assert "Final Gibbs free energy" not in (tmp_path / "initial.out").read_text()


def test_j2b_a_forced_frequency_that_succeeds_keeps_the_old_bytes_and_verifies(
        tmp_path, monkeypatch):
    """The forced job succeeding appends to the step's output (the previously
    computed bytes stay a byte-for-byte prefix) and the structure is verified."""
    result, fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": None, "skip_freq": True,
                                            "out": _STEP_OUT.encode(),
                                            "forced": "minimum"}},
        control_overrides={"IMAG": "yes", "oxidation_steps": ""})
    assert not result.failed
    entry = record["initial"]
    assert entry["verified"] is True and entry["hess_read"] is True
    appended = (tmp_path / "initial.out").read_bytes()
    assert appended.startswith(_STEP_OUT.encode())
    # the forced job's own output block joins the step's bytes (the survivor
    # mutant removed this append; asserting the block kills it)
    assert appended.count("Final Gibbs free energy".encode()) >= 2, \
        "the forced job's frequency/Gibbs block is appended to initial.out"


# ------------------------------------------------------------------- J3

def test_j3_imag_no_with_a_saddle_hess_says_saddle(tmp_path, monkeypatch):
    """IMAG=no: the six sites still read the step's .hess (ESD's saddle guard is
    the precedent) and the record says saddle.  Red on main: no record at all."""
    saddle = [0.0] * 6 + [-300.0, 1000.0, 1600.0, 3400.0]
    result, _fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": saddle}},
        control_overrides={"IMAG": "no", "oxidation_steps": "", "reduction_steps": "1"})
    assert not result.failed and not result.skipped

    entry = record["initial"]
    assert entry["verified"] is False and entry["hess_read"] is True
    assert entry["note"].startswith("initial: saddle, not a verified minimum")
    assert "-300 cm-1" in entry["note"] and "after 0 IMAG round(s)" in entry["note"]
    assert record["red_step_1"]["inherited_note"] == entry["note"]


# ------------------------------------------------------------------- J4

def test_j4_a_verified_run_writes_no_flag_and_keeps_every_byte(tmp_path, monkeypatch):
    """All Hessians clean: every step verified, no flag line in DELFIN.txt, and
    the run's own inputs/outputs hold exactly the bytes the fake wrote (the
    only new artifact is the record itself -- allowed by (c))."""
    result, fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": _MIN_FREQS},
                                "ox_step_1": {"freqs": _MIN_FREQS}},
        control_overrides={"IMAG": "no", "oxidation_steps": "1"})
    assert not result.failed and not result.skipped
    # the ORCA-call list on main is exactly the step jobs; a verified run must
    # add none (no IMAG jobs -- IMAG=no -- and no forced frequency: .hess is there)
    assert [name for name, _ in fake.calls] == ["initial.inp", "ox_step_1.inp"], \
        "a verified run schedules no extra ORCA job over origin/main"
    assert record["initial"]["verified"] is True
    assert record["ox_step_1"]["verified"] is True
    assert "inherited_note" not in record["ox_step_1"]
    assert (tmp_path / "initial.out").read_bytes() == _STEP_OUT.encode()
    assert (tmp_path / "ox_step_1.out").read_bytes() == _STEP_OUT.encode()
    delfin_txt = tmp_path / "DELFIN.txt"
    if delfin_txt.exists():
        assert "VERIFIED MINIMUM" not in delfin_txt.read_text(encoding="utf-8")


# ------------------------------------------------------------------- J5

def test_j5_a_shallow_mode_is_a_verified_minimum_with_the_noise_listed(tmp_path, monkeypatch):
    """One mode at -12 cm-1 with allow_imaginary_freq=-50: verified minimum, and
    the acceptance is visible in the record, not silent."""
    freqs = [0.0] * 6 + [-12.0, 1000.0, 1600.0, 3400.0]
    _result, _fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": freqs}},
        control_overrides={"IMAG": "no", "oxidation_steps": ""},
        config_extra={"allow_imaginary_freq": "-50"})
    entry = record["initial"]
    assert entry["verified"] is True
    assert "accepted as numerical noise (|f| < |allow_imaginary_freq|): -12 cm-1" in entry["note"]


def test_j5_imagresult_level_noise_and_missing_hess(tmp_path):
    """Unit face of J5/J2 on ImagResult itself (the corrected property of (a)):
    a missing Hessian is NOT resolved (red on main, where resolved==not
    remaining answered True there), while a read clean Hessian is."""
    missing = ImagResult(label="x")
    assert missing.resolved is False
    assert "frequencies not computed" in missing.minimum_note()

    home = tmp_path / "u"
    home.mkdir()
    (home / "s.inp").write_text("! PBE0 def2-SVP OPT FREQ\n%maxcore 1000\n"
                                "* xyz 0 1\nN 0 0 0\nH 0 0.94 0\nH 0.814 -0.47 0\nH -0.814 -0.47 0\n*\n")
    (home / "s.out").write_text(_STEP_OUT)
    _write_hess(home / "s.hess", [0.0] * 6 + [-12.0, 1000.0, 1600.0, 3400.0])
    result = eliminate_imaginary_modes(label="s", input_path=home / "s.inp",
                                       output_path=home / "s.out",
                                       config={"allow_imaginary_freq": "-50"},
                                       run_orca=lambda *a, **k: True)
    assert result.resolved and result.hess_read
    assert result.accepted_noise == [(6, -12.0)]
    assert "accepted as numerical noise" in result.minimum_note()


# ------------------------------------------------------------------ J6

def test_j6_a_corrupt_hess_count_line_is_flagged_not_raised(tmp_path, monkeypatch,
                                                            displace_patched):
    """The "Never raises" contract (verified_minimum.py flag_step docstring):
    a `.hess` truncated mid-write carries `$vibrational_frequencies` and a
    count line that is not an integer; the text parser's `int()` raises
    ValueError out of `imag_step_result`.  The flag layer must answer
    `hess_read=False` ("frequencies not computed") instead -- the step's
    numbers stay, the record exists, no job fails.  Red on the base for this
    reason: on the base no flag reads the `.hess`, so `flag_step` did not
    exist; on the unfixed bundle the ValueError escapes `_drive`'s engine."""
    corrupt = "$vibrational_frequencies\nnot-a-number\n"
    result, fake, record = _drive(
        tmp_path, monkeypatch, {"initial": {"freqs": None, "hess_text": corrupt}},
        control_overrides={"IMAG": "no", "oxidation_steps": "1"})

    assert not result.failed, "the flag is the product, not an exception"
    assert not result.skipped
    entry = record["initial"]
    assert entry["verified"] is False and entry["hess_read"] is False
    assert "frequencies not computed" in entry["note"]


# ---------------------------------------------------------------- control

def test_control_a_clean_imag_run_is_resolved_on_both_trees(tmp_path, monkeypatch):
    """PASSES on origin/main too (uses only unchanged API): a clean Hessian
    resolves and the pre-existing cascade lists the right stages -- so the
    J-cases above fail on main for their named reason, not a broken harness."""
    home = tmp_path / "c"
    home.mkdir()
    (home / "s.inp").write_text("! PBE0 def2-SVP OPT FREQ\n%maxcore 1000\n"
                                "* xyz 0 1\nN 0 0 0\nH 0 0.94 0\nH 0.814 -0.47 0\nH -0.814 -0.47 0\n*\n")
    (home / "s.out").write_text(_STEP_OUT)
    _write_hess(home / "s.hess", _MIN_FREQS)
    result = eliminate_imaginary_modes(label="s", input_path=home / "s.inp",
                                       output_path=home / "s.out", config={},
                                       run_orca=lambda *a, **k: True)
    assert result.resolved and not result.remaining

    from delfin.cli import _downstream_stages
    assert _downstream_stages("initial", {"oxidation_steps": "1,2", "reduction_steps": ""}) \
        == ["ox_step_1", "ox_step_2"]
    assert _downstream_stages("ox_step_1", {"oxidation_steps": "1,2"}) == ["ox_step_2"]
