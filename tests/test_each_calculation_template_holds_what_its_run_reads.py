"""Each Submit-tab calculation shows what a person decides and sends what its run reads.

The global optimisation, Fukui and the two xTB runs each have a small
template (delfin/define.py: GOAT_ONLY_TEMPLATE, FUKUI_TEMPLATE,
HYPERPOL_XTB_TEMPLATE, TADF_XTB_TEMPLATE) holding every key their run reads,
and a short field (GOAT_ONLY_FIELD, FUKUI_FIELD, HYPERPOL_XTB_FIELD,
TADF_XTB_FIELD) the CONTROL field shows; at submit the field is completed
from the template (submit_form.completed_for_the_run).  What is pinned here:

* the field completed is the template, byte for byte, with the person's
  answers -- a line the person adds wins, a full CONTROL is sent as it is
  (for Fukui, which reads no template defaults, with the keys it lacks);
* a job sent from the field writes the same ORCA / xTB inputs and
  asks SLURM for the same job as one sent from the CONTROL the entry
  started from before -- the big template for GOAT and Fukui, the shipped
  small text (tests/fixtures/calc_templates_before) for the xTB entries --
  with every binary stubbed;
* the old CONTROL files still run: the "before" side of every comparison
  is a full CONTROL, and it has to run to be compared;
* the validator takes the small templates once their placeholders are
  answered, and names only those placeholders before;
* every key the tab's settings line reads for an entry
  (submit_form.SETTINGS_FROM_CONTROL) is a line of that entry's template.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path
from unittest import mock

import pytest

from delfin import define
from delfin.config import read_control_file, validate_control_text
from delfin.dashboard import submit_form

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "calc_templates_before"

#: A three-atom structure, not a real project's input.
GEOMETRY = ("O  0.000000  0.000000  0.117300\n"
            "H  0.000000  0.757200 -0.469200\n"
            "H  0.000000 -0.757200 -0.469200\n")

SMALL = {"goat": "GOAT_ONLY_TEMPLATE", "fukui": "FUKUI_TEMPLATE",
         "hyperpol_xtb": "HYPERPOL_XTB_TEMPLATE", "tadf_xtb": "TADF_XTB_TEMPLATE"}


def _small(calc: str) -> str:
    return getattr(define, SMALL[calc])


def _short_field(calc: str) -> str:
    return getattr(define, SMALL[calc].replace("_TEMPLATE", "_FIELD"))


#: What each field shows: what a person decides there, nothing else.
FIELD_KEYS = {
    "goat": {"global_optimizer", "global_opt_method"},
    "fukui": {"functional", "main_basisset", "disp_corr"},
    "hyperpol_xtb": {"hyperpol_xTB_engine", "hyperpol_xTB_wavelengths"},
    "tadf_xtb": {"tadf_xTB_excited_method"},
}
_EVERY_FIELD = {"charge", "multiplicity_global_opt", "smiles_converter", "PRESET",
                "implicit_solvation_model", "solvent"}


def _old_head():
    """The big template shipped before NEW_TEMPLATE, while it is still there."""
    old = getattr(define, "OLD_TEMPLATE", None)
    if old is None and not define.NEW_TEMPLATE_READY:
        old = define.TEMPLATE
    return old


def _before(calc: str) -> dict:
    """The CONTROL texts the entry started from before its small template."""
    if calc in ("goat", "fukui"):
        bases = {"new head": define.NEW_TEMPLATE}
        if _old_head() is not None:
            bases["old head"] = _old_head()
        return bases
    return {"shipped": (FIXTURES / f"{calc}.txt").read_text(encoding="utf-8")}


def _sent(calc: str, text: str, pal: int, maxcore: int) -> str:
    """The CONTROL.txt a job of *calc* gets from *text* in the field.

    The field drops the lines the tab fills (control_for_the_field), the
    person answers the placeholders (charge, solvent, the builder -- step 2's
    AUTO, the field's own line -- and the big template's method list, which a
    Fukui run has to have answered), the tab completes a short field from
    the entry's template (completed_for_the_run), a GOAT-only job is
    rewritten by only_global_optimisation, and the resource form goes in
    (with_resources) -- the order tab_submit and submit_fukui use.
    """
    text = submit_form.control_for_the_field(text)
    text = text.replace("charge=[CHARGE]", "charge=0").replace("solvent=[SOLVENT]", "solvent=water")
    text = re.sub(r"(?m)^method=\[.*\]$", "method=classic", text)
    text = re.sub(r"(?m)^smiles_converter=\[.*\]$", "smiles_converter=AUTO", text)
    text = submit_form.completed_for_the_run(calc, text)
    if calc == "goat":
        text = submit_form.only_global_optimisation(text, None)
    return submit_form.with_resources(text, pal, maxcore)


def _template_keys(text: str) -> set:
    return set(re.findall(r"(?m)^([A-Za-z_][A-Za-z0-9_]*)\s*=", text))


def _merged(tmp_path: Path, name: str, text: str) -> dict:
    ws = tmp_path / name
    ws.mkdir()
    (ws / "input.txt").write_text(GEOMETRY, encoding="utf-8")
    (ws / "CONTROL.txt").write_text(text, encoding="utf-8")
    return read_control_file(str(ws / "CONTROL.txt"))


# ---------------------------------------------------------------------------
# The templates themselves
# ---------------------------------------------------------------------------

def test_every_calculation_but_the_workflow_has_its_own_template():
    templates = submit_form.calculation_templates()
    kinds = [kind for _label, kind in submit_form.CALCULATIONS]
    assert sorted(templates) == sorted(k for k in kinds if k != "delfin")
    for calc, name in SMALL.items():
        assert templates[calc] == _short_field(calc)
        assert submit_form.job_templates()[calc] == getattr(define, name)


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_field_shows_only_what_a_person_decides(calc):
    """charge and spin, the builder and PRESET for whoever skips step 2, the
    solvation, and the entry's own choices -- no WEDDELL, GUPPY, module or
    resource line (user, 24.12.2026: "das war doch davor 3 Schalter")."""
    field = _short_field(calc)
    assert _template_keys(field) == _EVERY_FIELD | FIELD_KEYS[calc]
    assert [line.split("=")[0] for line in field.splitlines()[:4]] == \
        ["charge", "multiplicity_global_opt", "smiles_converter", "PRESET"]
    assert "smiles_converter=AUTO\nPRESET=STANDARD\n" in field
    assert submit_form.control_for_the_field(field) == field
    assert _template_keys(field) <= _template_keys(_small(calc))


@pytest.mark.parametrize("calc", sorted(submit_form.SETTINGS_FROM_CONTROL))
def test_the_template_holds_every_key_the_settings_line_reads(calc):
    """What the check line names for an entry is a line of its field."""
    wanted = {key for key, _word, _needed in submit_form.SETTINGS_FROM_CONTROL[calc]}
    missing = wanted - _template_keys(submit_form.calculation_templates()[calc])
    assert not missing, f"{calc}: the field lacks {sorted(missing)}"


def test_every_short_field_has_its_check_line():
    assert set(SMALL) <= set(submit_form.SETTINGS_FROM_CONTROL)


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_field_completed_is_the_template_byte_for_byte(calc):
    """Untouched, the field completes to the entry's template; its builder
    line is the field's AUTO -- the value step 2 wrote into the template's
    choice list before."""
    template = re.sub(r"(?m)^smiles_converter=.*$", "smiles_converter=AUTO",
                      submit_form.control_for_the_field(_small(calc)))
    assert submit_form.completed_for_the_run(calc, _short_field(calc)) == template
    for pal, maxcore in ((4, 2000), tuple(submit_form.RESOURCE_DEFAULTS[calc][:2])):
        assert _sent(calc, _short_field(calc), pal, maxcore) == \
            _sent(calc, _small(calc), pal, maxcore)


def test_a_line_the_person_writes_wins():
    fukui = submit_form.completed_for_the_run(
        "fukui", define.FUKUI_FIELD.replace("functional=PBE0", "functional=TPSSh")
        + "maxiter=200\n")
    assert "\nfunctional=TPSSh\n" in fukui and "PBE0" not in fukui
    assert fukui.count("maxiter=") == 1 and "\nmaxiter=200\n" in fukui
    assert "\nri_jkx=RIJCOSX\n" in fukui                     # the rest is completed
    goat = submit_form.completed_for_the_run(
        "goat", define.GOAT_ONLY_FIELD + "XTB_SOLVATOR=yes\nnumber_explicit_solv_molecules=4\n")
    assert "\nXTB_SOLVATOR=yes\n" in goat and "\nnumber_explicit_solv_molecules=4\n" in goat
    # A key the template does not hold is added, not dropped.
    extra = submit_form.completed_for_the_run("goat", define.GOAT_ONLY_FIELD + "maxiter=200\n")
    assert extra.rstrip().endswith("maxiter=200")


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_completion_never_chooses_the_builder(calc):
    """The builder line is the field's (submit_plan.builder_into fills only an
    open one with step 2's): without it the completed CONTROL holds the
    template's choice list -- open, for step 2 -- never a builder of its own."""
    from delfin.common.control_validator import _unset_control_value
    field = re.sub(r"(?m)^smiles_converter=.*\n", "", _short_field(calc))
    completed = submit_form.completed_for_the_run(calc, field)
    assert _unset_control_value(submit_form._value_of(completed, "smiles_converter"))
    typed = submit_form.completed_for_the_run(
        calc, field.replace("PRESET=", "smiles_converter=QUICK\nPRESET="))
    assert submit_form._value_of(typed, "smiles_converter") == "QUICK"


def test_the_persons_line_reaches_the_run(tmp_path):
    text = _sent("fukui", define.FUKUI_FIELD + "maxiter=200\n", 4, 3000)
    assert str(_merged(tmp_path, "ws", text)["maxiter"]) == "200"


def _full_controls(calc):
    yield "small template", _small(calc)
    yield "new head", define.NEW_TEMPLATE
    yield "template", define.TEMPLATE
    if _old_head() is not None:
        yield "old head", _old_head()
    for path in sorted(FIXTURES.glob("*.txt")):
        yield path.name, path.read_text(encoding="utf-8")


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_a_full_control_in_the_field_is_sent_as_it_stands(calc):
    """A CONTROL of its own (the big templates, the entry's whole template,
    the shipped small texts) is sent as before (is_a_control_of_its_own); for
    Fukui, whose run reads no template defaults, no line of it changes and the
    keys it lacks are added at the end."""
    for label, text in _full_controls(calc):
        shown = submit_form.control_for_the_field(text)
        sent = submit_form.completed_for_the_run(calc, shown)
        if calc in submit_form.RUNS_THAT_READ_NO_TEMPLATE_DEFAULTS:
            assert sent.startswith(shown.rstrip("\n")), label
        else:
            assert sent == shown, label


def test_the_workflow_and_co2_fields_are_sent_as_they_stand():
    for calc in ("delfin", "co2"):
        for text in ("charge=0\n", define.GOAT_ONLY_FIELD):
            assert submit_form.completed_for_the_run(calc, text) == text


def _preset_key(key):
    """GUPPY_* name the MANTA_* keys PRESET fills (control_validator.GUPPY_ALIAS_KEYS)."""
    from delfin.common.control_validator import GUPPY_ALIAS_KEYS
    return GUPPY_ALIAS_KEYS.get(key, key)


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_silent_keys_say_what_preset_standard_fills(calc):
    """With PRESET=STANDARD, a key the field does not show is either left to
    the preset (unset) or holds the preset's own value -- the completion never
    sets the funnel another way than the preset does."""
    from delfin.common.control_validator import FUNNEL_PRESETS, _unset_control_value
    standard = FUNNEL_PRESETS["STANDARD"]
    completed = dict(re.findall(r"(?m)^([A-Za-z_]\w*)=(.*)$",
                                submit_form.completed_for_the_run(calc, _short_field(calc))))
    silent = set(completed) - _template_keys(_short_field(calc))
    funnel = sorted(k for k in silent if _preset_key(k) in standard)
    assert funnel, calc
    for key in funnel:
        value = completed[key]
        assert _unset_control_value(value) or value == standard[_preset_key(key)], \
            f"{calc}: {key}={value!r}, PRESET=STANDARD {standard[_preset_key(key)]!r}"


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_run_reads_preset_standards_funnel(calc, tmp_path):
    """The funnel the run builds with (the CONTROL read, PRESET's fills put
    back as pipeline._apply_preset_fills does) is PRESET=STANDARD's."""
    from delfin.common.control_validator import FUNNEL_PRESETS
    merged = _merged(tmp_path, "ws", _sent(calc, _short_field(calc), 4, 1000))
    merged.update(merged.get("_preset_fills") or {})
    shown = _template_keys(_short_field(calc))
    for key, value in FUNNEL_PRESETS["STANDARD"].items():
        if key in shown or key == "global_optimizer":
            continue
        got = merged.get(key)
        same = (str(got) == value if not isinstance(got, float)
                else got == float(value))                  # MANTA_ENERGY_WINDOW reads 15.0
        assert same, f"{calc}: {key}={got!r}, PRESET=STANDARD {value!r}"


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_a_small_template_is_far_smaller_than_the_big_one(calc):
    big = _template_keys(define.NEW_TEMPLATE)
    small = _template_keys(_small(calc))
    assert len(small) < len(big) / 2, f"{calc}: {len(small)} keys of {len(big)}"


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_a_small_template_writes_the_big_templates_values(calc):
    """A key both templates write has the big template's value, so the small
    template is the big one cut down, not a second set of defaults. The
    exceptions are the lines the entry itself decides: its resource form,
    its method, and the GOAT-only optimiser list."""
    own = {"PAL", "maxcore", "method", "global_optimizer"}
    big = dict(re.findall(r"(?m)^([A-Za-z_][A-Za-z0-9_]*)=(.*)$", define.NEW_TEMPLATE))
    for key, value in re.findall(r"(?m)^([A-Za-z_][A-Za-z0-9_]*)=(.*)$", _small(calc)):
        if key in big and key not in own:
            assert value == big[key], f"{calc}: {key}={value!r}, big template {big[key]!r}"


def test_the_goat_template_is_what_a_goat_only_job_is_sent():
    """only_global_optimisation changes nothing in it but naming the optimiser."""
    text = define.GOAT_ONLY_TEMPLATE
    expected = re.sub(r"(?m)^global_optimizer=.*$", "global_optimizer=GOAT", text)
    assert submit_form.only_global_optimisation(text, None) == expected


def test_the_xtb_templates_carry_no_global_optimisation_they_never_run():
    """XTB_GOAT is called from the method phases only; method=none runs none."""
    for calc in ("hyperpol_xtb", "tadf_xtb"):
        keys = _template_keys(_small(calc))
        assert not keys & {"global_optimizer", "global_opt_method"}, calc
        assert "method=none" in _small(calc)


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_validator_takes_a_small_template_once_its_placeholders_are_answered(calc):
    for shown in (_small(calc), _short_field(calc)):
        text = _sent(calc, shown, 4, 2000)
        assert validate_control_text(text, converts_smiles=False) == []
        assert validate_control_text(text, converts_smiles=True) == []
        with_smiles = re.sub(r"(?m)^smiles_converter=.*$", "smiles_converter=QUICK", text)
        assert validate_control_text(with_smiles, converts_smiles=True) == []


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_validator_names_only_the_placeholders_of_a_small_template(calc):
    """An untouched field is not 'incomplete': the validator -- on what the
    tab checks and sends, the field completed -- asks for the charge and the
    solvent, which only the person can answer, never for a silent key."""
    completed = submit_form.completed_for_the_run(calc, _short_field(calc))
    for text, smiles in ((_small(calc), (False,)), (completed, (False, True))):
        for converts_smiles in smiles:
            errors = validate_control_text(text, converts_smiles=converts_smiles)
            assert len(errors) == 2, f"{calc}: {errors}"
            for error in errors:
                assert "charge" in error.lower() or "solvent" in error.lower(), \
                    f"{calc}: {error}"


# ---------------------------------------------------------------------------
# The run reads the same configuration
# ---------------------------------------------------------------------------

#: Keys whose merged value may differ between a small template and the CONTROL
#: before it, with the reason the run does not see the difference.
_NOT_READ_BY = {
    # The big head's step 4 list ([XTB2|...]) becomes XTB2; without the line
    # it stays empty.  Only XTB_GOAT reads it (delfin/xtb_crest.py), which no
    # Fukui and no method=none run calls; the GPU split and the submit script
    # react to mlip:* only (workflows/gpu_stage.py, submit_delfin.sh).
    # cli_fukui never reads method; the validator needs it set.
    "fukui": {"global_opt_method", "method"},
    "hyperpol_xtb": {"global_opt_method"},
    "tadf_xtb": {"global_opt_method"},
    "goat": set(),
}

#: What NEW_TEMPLATE's head adds to the old one: the structure steps a SMILES
#: is built by.  Against the old head these differ by design; the run on a
#: given structure (XYZ input) does not read them -- see the input
#: comparisons below.
_NEW_HEAD = {"PRESET", "SELECTION", "SELECTION_SCOPE", "SELECTION_TOP_K",
             "SELECTION_CONFORMERS_PER_ISOMER", "GUPPY_METHOD", "GUPPY_OPT",
             "_preset_fills", "smiles_converter", "global_opt_method"}


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_run_reads_the_same_configuration_from_the_small_template(calc, tmp_path):
    small = _merged(tmp_path, "small", _sent(calc, _short_field(calc), 4, 1000))
    for label, base_text in _before(calc).items():
        base = _merged(tmp_path, label.replace(" ", "_"), _sent(calc, base_text, 4, 1000))
        allowed = _NOT_READ_BY[calc] | (_NEW_HEAD if label == "old head" else set())
        differ = sorted(k for k in set(small) | set(base)
                        if small.get(k, "<absent>") != base.get(k, "<absent>"))
        assert set(differ) <= allowed, (
            f"{calc} vs {label}: " + ", ".join(
                f"{k}: {small.get(k, '<absent>')!r} != {base.get(k, '<absent>')!r}"
                for k in differ if k not in allowed))


# ---------------------------------------------------------------------------
# The runs, binaries stubbed: same inputs
# ---------------------------------------------------------------------------

def _run_delfin_job(ws: Path) -> int:
    """delfin on *ws* the way the job script starts it, DELFIN_* env restored."""
    import delfin.cli as cli

    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    cwd = os.getcwd()
    try:
        return cli.main([str(ws), "--no-cleanup"])
    except SystemExit as exc:
        return int(exc.code or 0)
    finally:
        os.chdir(cwd)
        for key in [k for k in os.environ if k.startswith("DELFIN_")]:
            if key not in env_before:
                del os.environ[key]
        os.environ.update(env_before)


def _workspace(tmp_path: Path, name: str, control: str) -> Path:
    ws = tmp_path / name
    ws.mkdir()
    (ws / "CONTROL.txt").write_text(control, encoding="utf-8")
    (ws / "input.txt").write_text(GEOMETRY, encoding="utf-8")
    return ws


def _goat_inputs(tmp_path, monkeypatch, name, control):
    """The ORCA calls a GOAT-only job makes and what each was given."""
    import delfin.cli as cli
    from delfin import xtb_crest

    cli._load_full_cli_dependencies()
    calls = []

    def fake_run_orca(inp, out, **kw):
        work = Path(kw.get("working_dir") or Path(inp).parent)
        calls.append((Path(inp).name, Path(out).name, work.name, Path(inp).read_text()))
        (work / "XTB_GOAT.globalminimum.xyz").write_text("3\nE -76.4\n" + GEOMETRY)
        return True

    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)
    ws = _workspace(tmp_path, name, control)
    rc = _run_delfin_job(ws)
    return rc, calls, (ws / "start.txt").read_text()


def test_a_goat_only_job_writes_the_same_inputs_from_the_small_template(tmp_path, monkeypatch):
    rc, calls, start = _goat_inputs(tmp_path, monkeypatch, "small",
                                    _sent("goat", define.GOAT_ONLY_FIELD, 12, 600))
    assert rc == 0 and calls, "the GOAT-only job did not run GOAT"
    assert calls[0][0] == "XTB_GOAT.inp"
    for label, base_text in _before("goat").items():
        base_rc, base_calls, base_start = _goat_inputs(
            tmp_path, monkeypatch, label.replace(" ", "_"), _sent("goat", base_text, 12, 600))
        assert base_rc == 0, f"the {label} CONTROL no longer runs"
        assert calls == base_calls, f"GOAT inputs differ from the {label} CONTROL"
        assert start == base_start


def _xtb_call(tmp_path, monkeypatch, calc, name, control):
    """The arguments the hyperpol / TADF run hands its xTB workflow."""
    import delfin.cli as cli
    import delfin.hyperpol as hyperpol
    import delfin.tadf_xtb as tadf

    cli._load_full_cli_dependencies()
    seen = []

    def _record_xtb_call(entry, **kwargs):
        kwargs["workdir"] = Path(kwargs["workdir"]).name
        seen.append((entry.label, entry.xyz_text, kwargs))
        raise RuntimeError("stub: the arguments are what is compared")

    target = (hyperpol, "run_single_hyperpol_workflow") if calc == "hyperpol_xtb" \
        else (tadf, "run_single_tadf_xtb")
    monkeypatch.setattr(*target, _record_xtb_call)
    ws = _workspace(tmp_path, name, control)
    _run_delfin_job(ws)
    return seen


@pytest.mark.parametrize("calc", ["hyperpol_xtb", "tadf_xtb"])
def test_an_xtb_job_hands_its_workflow_the_same_arguments(calc, tmp_path, monkeypatch):
    small = _xtb_call(tmp_path, monkeypatch, calc, "small", _sent(calc, _short_field(calc), 4, 2000))
    assert len(small) == 1, f"{calc}: the xTB workflow was not reached"
    base = _xtb_call(tmp_path, monkeypatch, calc, "shipped",
                     _sent(calc, _before(calc)["shipped"], 4, 2000))
    assert small == base


def test_the_shipped_wavelengths_reach_the_hyperpolarizability_run(tmp_path, monkeypatch):
    """hyperpol_xTB_wavelengths=1064,532 (the template's own value) used to
    die in float("['1064'"): the validator stringified the parsed list."""
    seen = _xtb_call(tmp_path, monkeypatch, "hyperpol_xtb", "ws",
                     _sent("hyperpol_xtb", define.HYPERPOL_XTB_FIELD, 4, 2000))
    assert seen and seen[0][2]["wavelengths_nm"] == [1064.0, 532.0]


_FAKE_CHARGES = ("-----------------------\nMULLIKEN ATOMIC CHARGES\n-----------------------\n"
                 "   0 O    :   -0.600000\n   1 H    :    0.300000\n   2 H    :    0.300000\n"
                 "Sum of atomic charges:    0.0000000\n")


def _fukui_inputs(tmp_path, name, control):
    """The four ORCA inputs a Fukui job writes (pre-optimisation + 3 SPs)."""
    from delfin import cli_fukui

    ws = _workspace(tmp_path, name, control)

    def fake_run_orca(inp, out, *args, **kwargs):
        if Path(out).name == "initial.out":
            (Path(out).parent / "initial.xyz").write_text("3\nopt\n" + GEOMETRY)
        Path(out).write_text(_FAKE_CHARGES)
        return True

    with mock.patch("delfin.orca.run_orca", side_effect=fake_run_orca):
        rc = cli_fukui.main(["--workdir", str(ws), "--pal", "4", "--maxcore", "3000",
                             "--pre-opt", "--skip-cubes"])
    names = ("initial.inp", "neutral/neutral.inp", "anion/anion.inp", "cation/cation.inp")
    return rc, {n: (ws / n).read_text() for n in names}


def test_a_fukui_job_writes_the_same_orca_inputs_from_the_small_template(tmp_path):
    rc, inputs = _fukui_inputs(tmp_path, "small", _sent("fukui", define.FUKUI_FIELD, 4, 3000))
    assert rc == 0
    assert "PBE0" in inputs["neutral/neutral.inp"]
    for label, base_text in _before("fukui").items():
        base_rc, base_inputs = _fukui_inputs(tmp_path, label.replace(" ", "_"),
                                             _sent("fukui", base_text, 4, 3000))
        assert base_rc == 0, f"the {label} CONTROL no longer runs"
        assert inputs == base_inputs, f"Fukui inputs differ from the {label} CONTROL"


# ---------------------------------------------------------------------------
# The job SLURM gets: same script parameters and resources
# ---------------------------------------------------------------------------

def _sbatch_of(tmp_path, monkeypatch, name, control, *, mode, pal, maxcore, time_limit,
               extra_env=None):
    from delfin.dashboard.backend_slurm import SlurmJobBackend

    for var in ("DELFIN_SLURM_PARTITIONS", "DELFIN_SLURM_GPU_PARTITIONS",
                "DELFIN_MLP_CLUSTER_GPU_PARTITIONS"):
        monkeypatch.delenv(var, raising=False)
    sent = []

    def fake_sbatch(self, job_dir, env_vars, time_limit, pal, mem_mb, job_name,
                    submit_script, **kw):
        sent.append((env_vars, time_limit, pal, mem_mb, job_name,
                     Path(submit_script).name, sorted(kw.items())))
        return subprocess.CompletedProcess([], 0, "Submitted batch job 7\n", "")

    monkeypatch.setattr(SlurmJobBackend, "_sbatch", fake_sbatch)
    ws = _workspace(tmp_path, name, control)
    backend = SlurmJobBackend(Path(define.__file__).parent / "submit_templates",
                              tool_binaries={}, slurm_profile="custom-cluster")
    backend.submit_delfin(job_dir=ws, job_name="job", mode=mode, time_limit=time_limit,
                          pal=pal, maxcore=maxcore, extra_env=extra_env)
    return sent


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_slurm_gets_the_same_job_from_the_small_template(calc, tmp_path, monkeypatch):
    pal, maxcore, time_limit = submit_form.RESOURCE_DEFAULTS[calc]
    mode = "fukui" if calc == "fukui" else "delfin"
    extra = {"DELFIN_FUKUI_PRE_OPT": "0", "DELFIN_FUKUI_SKIP_CUBES": "0"} if calc == "fukui" else None
    small = _sbatch_of(tmp_path, monkeypatch, "small", _sent(calc, _short_field(calc), pal, maxcore),
                       mode=mode, pal=pal, maxcore=maxcore, time_limit=time_limit, extra_env=extra)
    assert len(small) == 1
    for label, base_text in _before(calc).items():
        base = _sbatch_of(tmp_path, monkeypatch, label.replace(" ", "_"),
                          _sent(calc, base_text, pal, maxcore), mode=mode, pal=pal,
                          maxcore=maxcore, time_limit=time_limit, extra_env=extra)
        assert small == base, f"{calc}: the sbatch call differs from the {label} CONTROL"


def test_a_fukui_submit_writes_the_same_job_settings(tmp_path):
    """submit_fukui_job: the same fukui_settings.json and backend call."""
    from delfin.dashboard.submit_fukui import submit_fukui_job

    def submit(name, field_text):
        calls = []

        class Backend:
            def submit_delfin(self, **kwargs):
                calls.append({k: (Path(v).name if k == "job_dir" else v)
                              for k, v in kwargs.items()})
                return subprocess.CompletedProcess([], 0, "Submitted batch job 9\n", "")

        class Ctx:
            calc_dir = tmp_path / name
            backend = Backend()

        Ctx.calc_dir.mkdir()
        text = _sent("fukui", field_text, 4, 3000)
        assert submit_fukui_job(Ctx, job_name="water", raw_input_value=GEOMETRY,
                                control_text=text, time_limit_value="04:00:00",
                                pal_value=4, maxcore_value=3000, skip_cubes_value=False,
                                converts_smiles=False)
        settings = json.loads((Ctx.calc_dir / "water" / "fukui_settings.json").read_text())
        return calls, settings

    small = submit("small", define.FUKUI_FIELD)
    for label, base_text in _before("fukui").items():
        assert submit(label.replace(" ", "_"), base_text) == small, label


# ---------------------------------------------------------------------------
# The tab: the field it shows, the job it sends
# ---------------------------------------------------------------------------

class _QueueThatTakesEverything:
    def __init__(self):
        self.calls = []

    def submit_delfin(self, **kwargs):
        self.calls.append({k: (Path(v).name if k == "job_dir" else v)
                           for k, v in kwargs.items()})
        return subprocess.CompletedProcess([], 0, "Submitted batch job 4242", "")


@pytest.fixture()
def tab(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.backend = _QueueThatTakesEverything()
    _widget, refs = tab_submit.create_tab(ctx)
    return refs, ctx


def _submitted_from_the_tab(refs, ctx, calc, job, field):
    """What the tab writes and sends for *field* on the water geometry."""
    refs["calculation_widget"].value = calc
    for key, value in (("charge", "0"), ("solvent", "water")):
        field = re.sub(rf"(?m)^{key}=\[.*\]$", f"{key}={value}", field)
    field = re.sub(r"(?m)^smiles_converter=\[.*\]$", "smiles_converter=AUTO", field)
    refs["control_widget"].value = field
    refs["coords_widget"].value = "3\nwater\n" + GEOMETRY
    refs["job_name_widget"].value = job
    before = len(ctx.backend.calls)
    refs["handle_submit"](object())
    assert len(ctx.backend.calls) == before + 1, f"{calc}: the job was not sent"
    call = {k: v for k, v in ctx.backend.calls[-1].items() if k not in ("job_dir", "job_name")}
    return (ctx.calc_dir / job / "CONTROL.txt").read_text(encoding="utf-8"), call


@pytest.mark.parametrize("calc", sorted(SMALL))
def test_the_tab_shows_the_short_field_and_sends_the_whole_template(tab, calc):
    """The short field and the entry's whole template write the same
    CONTROL.txt and make the same backend call. The CONTROL the entry
    started from before (the big template, the shipped small text) is a
    CONTROL of its own and goes out as it stands, so its CONTROL.txt is that
    text; the backend call is the same, and what the run writes from it is
    compared above (ORCA / xTB inputs, sbatch, the merged configuration)."""
    refs, ctx = tab
    refs["calculation_widget"].value = calc
    assert refs["control_widget"].value == _short_field(calc)
    sent, call = _submitted_from_the_tab(refs, ctx, calc, "short", _short_field(calc))
    before, before_call = _submitted_from_the_tab(
        refs, ctx, calc, "whole", submit_form.control_for_the_field(_small(calc)))
    assert sent == before.replace("NAME=whole", "NAME=short")
    assert call == before_call
    for label, old in _before(calc).items():
        old_field = re.sub(r"(?m)^method=\[.*\]$", "method=classic",
                           submit_form.control_for_the_field(old))
        _old_sent, old_call = _submitted_from_the_tab(
            refs, ctx, calc, label.replace(" ", "_"), old_field)
        assert old_call == call, label
    for key in _template_keys(_small(calc)) - {"input_file", "NAME", "SMILES"}:
        assert re.search(rf"(?m)^{key}=", sent), f"{calc}: {key} is not in the job's CONTROL"


def test_a_reset_shows_the_entrys_own_field_again(tab):
    refs, _ctx = tab
    refs["calculation_widget"].value = "fukui"
    refs["control_widget"].value = "charge=1\n"
    refs["new_button"].click()
    assert refs["control_widget"].value == define.FUKUI_FIELD
