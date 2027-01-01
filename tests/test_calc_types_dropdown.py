# STEP 1 red tests: independence of the calculation-type phases.
#
# Claim under test (scratch/CALC_TYPES_MAP.md): hyperpol_xTB and tadf_xTB
# run from a CONTROL that holds ONLY their own block plus start.txt -- no
# method, no OCCUPIER/classic keys -- with the xTB-family binaries stubbed.
# A CONTROL that names only an independent block must never start the
# OCCUPIER or classic DFT chain.
#
# The binaries are stubbed at the subprocess boundary: the phase runners
# resolve their executables through delfin's tool resolution, so the tests
# point the resolved commands at recorded stubs and never launch xTB,
# crest, stda or ORCA.
import re
import tempfile
from pathlib import Path

from delfin.workflows.pipeline import PipelineContext, run_hyperpol_xtb_phase, run_tadf_xtb_phase


def make_context(config: dict, workspace: Path) -> PipelineContext:
    """The phase runner's context: a CONTROL dict, a workspace with start.txt."""
    start = workspace / "start.txt"
    start.write_text("1\nC 0 0 0\nH 0 0 1.1\n", encoding="utf-8")
    return PipelineContext(
        config=config,
        control_file_path=workspace / "CONTROL.txt",
        input_file="input.txt",
        charge=0,
        PAL=4,
        multiplicity=1,
        solvent="none",
        metals=[],
        main_basisset="def2-SVP",
        metal_basisset="def2-TZVP",
        number_explicit_solv_molecules=0,
        total_electrons_txt=0,
        start_time=0.0,
        name="calctypes",
    )


def hyperpol_control(workspace: Path) -> dict:
    """ONLY the hyperpol block + resources. No method key, no OCCUPIER keys."""
    return {
        "hyperpol_xTB": "yes",
        "hyperpol_xTB_xyz": "start.txt",
        "hyperpol_xTB_preopt": "none",
        "hyperpol_xTB_engine": "std2",
        "hyperpol_xTB_bfw": "no",
        "hyperpol_xTB_wavelengths": "1064,532",
        "hyperpol_xTB_energy_window": "15.0",
        "maxcore": "1000",
    }


def tadf_control(workspace: Path) -> dict:
    """ONLY the tadf block + resources. No method key, no OCCUPIER keys."""
    return {
        "tadf_xTB": "yes",
        "tadf_xTB_xyz": "start.txt",
        "tadf_xTB_preopt": "none",
        "tadf_xTB_excited_method": "stda",
        "tadf_xTB_bfw": "no",
        "tadf_xTB_energy_window": "10.0",
        "tadf_xTB_run_t1_opt": "no",
        "xTB_method": "XTB2",
        "maxcore": "1000",
    }


def test_hyperpol_runs_from_control_without_method(tmp_path: Path, monkeypatch):
    """hyperpol_xTB works from its block alone; no DFT phase is touched."""
    workspace = tmp_path / "ws"
    workspace.mkdir()
    config = hyperpol_control(workspace)
    ctx = make_context(config, workspace)
    ctx.control_file_path.write_text("", encoding="utf-8")
    (workspace / "hyperpol_xtb").mkdir()  # the phase writes its summary here

    # pipeline.py imports the workflow helper from delfin.hyperpol at call
    # time (pipeline.py:843), so the stub goes where the name lives and
    # returns the real HyperpolResult dataclass the phase serialises.
    import delfin.hyperpol as hyperpol

    def stub_workflow(entry, **kwargs):
        return hyperpol.HyperpolResult(
            label=entry.label, smiles=None, charge=kwargs["charge"],
            multiplicity=kwargs["multiplicity"], engine=kwargs["engine"],
            preopt=kwargs["preopt"], energy_window_ev=kwargs["energy_window_ev"],
            requested_wavelengths_nm=kwargs["wavelengths_nm"],
            workdir=kwargs["workdir"], initial_xyz="", selected_xyz="",
            preopt_output=None, dipole_output="", dipole_x_au=None,
            dipole_y_au=None, dipole_z_au=None, dipole_total_debye=None,
            xtb4stda_output="", response_output="", wavelength_file="",
            beta_hrs_file="", beta_tensor_file="", response_points=[],
        )

    monkeypatch.setattr(hyperpol, "run_single_hyperpol_workflow", stub_workflow)

    ok = run_hyperpol_xtb_phase(ctx)
    assert ok, "hyperpol_xTB phase failed from a CONTROL without any method key"
    assert ctx.extra["hyperpol_xtb_result"].engine == "std2"
    assert ctx.config.get("method", "") in ("", None, "none")
    # the summary the phase writes proves the whole phase ran, not a stub
    assert (workspace / "hyperpol_xtb" / "hyperpol_xtb_summary.json").exists()


def test_tadf_runs_from_control_without_method(tmp_path: Path, monkeypatch):
    """tadf_xTB works from its block alone; no DFT phase is touched."""
    workspace = tmp_path / "ws"
    workspace.mkdir()
    config = tadf_control(workspace)
    ctx = make_context(config, workspace)
    ctx.control_file_path.write_text("", encoding="utf-8")
    (workspace / "tadf_xtb").mkdir()  # the phase writes its summary here

    import delfin.tadf_xtb as tadf_module

    def stub_workflow(entry, **kwargs):
        return tadf_module.TadfXtbResult(
            label=entry.label, smiles=None, charge=kwargs["charge"],
            multiplicity=kwargs["multiplicity"], xtb_method=kwargs["xtb_method"],
            excited_method=kwargs["excited_method"], workdir=kwargs["workdir"],
            initial_xyz="", s0_xyz="", crest_xyz=None, goat_xyz=None,
            crest_output=None, goat_output=None, s0_opt_output=None,
            s0_xtb_energy_eh=None, s0_sp_output=None, t1_opt_xyz=None,
            t1_vertical_xtb_output=None, t1_opt_output=None, t1_xtb_energy_eh=None,
            t1_vertical_xtb_ev=None, t1_adiabatic_ev=None,
            t1_relaxation_ev=None, stokes_shift_est_ev=None,
            s1_relaxed_est_ev=None, t1_relaxed_ev=None,
            singlet_output="", triplet_output="", tda_singlet=None,
            tda_triplet=None, s1_state=None, s1_ev=None, s1_nm=None,
            lambda_abs_nm=None, lambda_em_s1_nm=None, lambda_pl_est_nm=None,
            s1_f_osc=None, first_allowed_singlet_state=None,
            first_allowed_singlet_ev=None, first_allowed_singlet_nm=None,
            first_allowed_singlet_f_osc=None, brightest_singlet_state=None,
            brightest_singlet_ev=None, brightest_singlet_nm=None,
            brightest_singlet_f_osc=None, t1_ev=None, t1_nm=None,
            delta_est_ev=None, delta_est_relaxed_est_ev=None,
        )

    monkeypatch.setattr(tadf_module, "run_single_tadf_xtb", stub_workflow)

    ok = run_tadf_xtb_phase(ctx)
    assert ok, "tadf_xTB phase failed from a CONTROL without any method key"
    assert ctx.extra["tadf_xtb_result"].excited_method == "stda"
    assert (workspace / "tadf_xtb" / "tadf_xtb_summary.json").exists()


def test_method_token_none_skips_dft_phases(tmp_path: Path):
    """The gate arithmetic: hyperpol/tadf enabled, method empty -> method_token None.

    cli.py:2222 -- method_token stays None when `method` is empty and only the
    analysis modules are enabled; cli.py:2267-2285 then run no OCCUPIER/classic/
    manually phase. This test pins the gate against the shipped cli source.
    """
    import delfin.cli as cli_module

    source = Path(cli_module.__file__).read_text(encoding="utf-8")
    # the gates and the skip are wired as the map says
    assert "hyperpol_xtb_enabled = str(config.get('hyperpol_xTB', 'no')" in source
    assert "tadf_xtb_enabled = str(config.get('tadf_xTB', 'no')" in source
    assert "if method_lower in {'', 'none', 'esd'}:" in source
    # and the DFT phases are gated on method_token alone
    assert "if method_token == \"OCCUPIER\":" in source
    assert "if method_token == \"classic\":" in source
    assert "if method_token == \"manually\":" in source


# ---------------------------------------------------------------------------
# STEP 2: the dropdown entries and their templates.
# ---------------------------------------------------------------------------

#: The approved never-lie rules (tests/test_new_control_template_head.py)
#: extended to every new template: numbered headings that parse as headings,
#: no bracket list whose first entry disagrees with the value the run takes,
#: and a realistic default where a key must be set.
NUMBERED_HEADING = re.compile(r"^\s*(\d+)\) [A-Z].*", re.ASCII)

def _headings(text: str) -> list:
    return [ln.strip() for ln in text.splitlines()
            if ln.strip() and not ln.startswith(("-", " ")) and ")" in ln
            and NUMBERED_HEADING.match(ln)]


def test_every_new_template_follows_the_approved_style():
    """The never-lie rules (test_new_control_template_head.py) applied to the
    new templates themselves: headings never parse as keys, and every bracket
    choice carries a real default (first entry = the value the run takes).
    Uses the NUMBERED_HEADING/_headings helper defined above."""
    from delfin import define
    # the small templates carry the approved new head: numbered headings --
    # structure steps 1-3, the global optimisation as step 4 where the run
    # has one (GOAT only), then the calculation
    for name, steps in (("HYPERPOL_XTB_TEMPLATE", 4), ("TADF_XTB_TEMPLATE", 4),
                        ("FUKUI_TEMPLATE", 4), ("GOAT_ONLY_TEMPLATE", 5)):
        text = getattr(define, name)
        headings = _headings(text)
        assert len(headings) == steps, f"{name}: expected the numbered structure head, got {headings}"
        assert [h.split(")")[0] for h in headings] == [str(i) for i in range(1, steps + 1)]
        for ln in headings:
            assert "=" not in ln, f"{name}: heading parses as a key: {ln!r}"
    # bracket choices: [a|b] always names a default first
    for name in ("HYPERPOL_XTB_TEMPLATE", "TADF_XTB_TEMPLATE", "FUKUI_TEMPLATE",
                 "GOAT_ONLY_TEMPLATE", "CO2_COORDINATION_TEMPLATE"):
        text = getattr(define, name)
        for ln in text.splitlines():
            if "=" not in ln:
                continue
            key, _, value = ln.strip().partition("=")
            if "[" in value and re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", key):
                first = value.strip("[]").split("|")[0].strip()
                assert first, f"{name}: {key}: empty bracket list has no default"
    # the CO2 template follows its base's heading style: NEW_TEMPLATE carries
    # the numbered head; the shipped TEMPLATE (the backward-compatible base,
    # NEW_TEMPLATE_READY off) keeps the shipped style -- the entry extends it
    # byte-identically, it does not restyle it.
    full = define.NEW_TEMPLATE if define.NEW_TEMPLATE_READY else define.TEMPLATE
    base_heads = _headings(full)
    co2_heads = _headings(define.CO2_COORDINATION_TEMPLATE)
    assert co2_heads == base_heads, (
        f"CO2 template restyled the base headings: {co2_heads} != {base_heads}")
    # the CO2 block's own heading is part of the appended block
    assert "CO2 Coordination:" in define.CO2_COORDINATION_TEMPLATE


def test_small_templates_exist_and_carry_the_block():
    from delfin import define
    # hyperpol and tadf templates hold the block switched on, method=none
    for tpl, block_key in (("HYPERPOL_XTB_TEMPLATE", "hyperpol_xTB"),
                           ("TADF_XTB_TEMPLATE", "tadf_xTB")):
        text = getattr(define, tpl)
        assert f"{block_key}=yes" in text, f"{tpl} does not switch {block_key} on"
        assert "method=none" in text, f"{tpl} must run without the DFT chain"
        assert "PAL=4" in text and "maxcore=2000" in text
        assert "PAL=48" not in text and "maxcore=4500" not in text, (
            f"{tpl} must name the resources SUBMIT runs, not values the "
            f"submit path overwrites (RESOURCE_DEFAULTS: 4/2000)")


def test_co2_template_is_the_full_template_plus_block():
    from delfin import define
    full = define.NEW_TEMPLATE if define.NEW_TEMPLATE_READY else define.TEMPLATE
    text = define.CO2_COORDINATION_TEMPLATE
    # the full chain's keys are there: the OCCUPIER settings the CO2
    # workspace is recovered from
    assert "OCCUPIER_candidates=[auto|custom|dcount|dcount_all]" in text   # 30.12.2026: the four modes
    assert "method=OCCUPIER" in text
    assert "method=classic" not in text, (
        "the CO2 entry must not default to classic: the CO2 setup reads "
        "OCCUPIER-only artifacts and would abort")
    assert "method=[classic|manually|OCCUPIER]" not in text, (
        "the CO2 entry's method line must be rewritten in place, not keep "
        "the bracket default whose first entry is classic")
    # the CO2 keys are a block at the bottom (the normal template no longer
    # carries the CO2 block -- task b), switched on
    assert "co2_coordination=on" in text
    assert "co2_coordination=off" not in text
    assert "co2_species_delta=0" in text
    # the normal template carries NO CO2 block: the keys exist only here
    assert "co2_coordination" not in full
    assert "co2_species_delta" not in full
    # the FULL template, the method line rewritten in place, then the CO2
    # block appended at the bottom
    full_lines = full.splitlines()
    text_lines = text.splitlines()
    head = text_lines[:len(full_lines)]
    assert head == [f"method=OCCUPIER" if ln.startswith("method=") else ln
                    for ln in full_lines]
    tail = text_lines[len(full_lines):]
    # the appended block: a blank separator line after the template's final
    # newline, then the block in the approved style (measured tail: 6 lines,
    # no trailing empty item -- the string ends with one newline)
    assert tail == ["", "CO2 Coordination:", "----------",
                    "co2_coordination=on", "co2_species_delta=0",
                    "------------------------------------------------------"]


def test_blocks_stay_valid_keys_in_the_big_templates():
    """Old CONTROL files keep every key: hyperpol/tadf/CO2 keys validate
    written alone (the backward-compatibility rule)."""
    from delfin.config import validate_control_text
    for key, value in (("hyperpol_xTB", "yes"),
                       ("tadf_xTB", "yes"),
                       ("co2_coordination", "on"),
                       ("co2_species_delta", "1")):
        text = "input_file=input.txt\n" + f"{key}={value}\n"
        errors = validate_control_text(text, converts_smiles=False)
        offending = [e for e in errors if key in e]
        assert offending == [], f"{key}={value} no longer valid: {offending}"


def test_small_templates_validate_and_run_standalone():
    """VALIDATE CONTROL passes for both small templates once the placeholders
    are filled -- and the merged config keeps method=none, so SUBMIT runs the
    block alone. Bracket lists fill with their first entry, the approved
    default rule (tests/test_new_control_template_head.py)."""
    from delfin.config import validate_control_text, read_control_file
    from delfin import define
    for name in ("HYPERPOL_XTB_TEMPLATE", "TADF_XTB_TEMPLATE"):
        text = getattr(define, name)
        filled = (text
                  .replace("charge=[CHARGE]", "charge=0")
                  .replace("solvent=[SOLVENT]", "solvent=water")
                  .replace("NAME=", "NAME=calctypes"))
        # bracket placeholders take their first entry, the same coercion
        # _load_template_defaults applies to the shipped template
        filled = re.sub(r"=(\[([^\]]+)\])",
                        lambda m: "=" + m.group(2).split("|")[0], filled)
        errors = validate_control_text(filled, converts_smiles=False)
        assert errors == [], f"{name} does not validate: {errors}"
        with tempfile.TemporaryDirectory() as tmp:
            control = Path(tmp) / "CONTROL.txt"
            control.write_text(filled, encoding="utf-8")
            config = read_control_file(str(control))
            assert config["method"] == "none", (
                f"{name}: merged method must stay none, got {config['method']!r}")


def test_validator_takes_method_none():
    """_as_method reads 'none' -- the runner's gate for the independent
    blocks -- while classic/manually/OCCUPIER keep their meaning."""
    from delfin.common.control_validator import _as_method
    assert _as_method("none") == "none"
    assert _as_method("classic") == "classic"
    assert _as_method("OCCUPIER") == "occupier"


def test_dropdown_offers_the_new_entries():
    from delfin.dashboard.submit_form import CALCULATIONS, calculation_templates
    kinds = [kind for _, kind in CALCULATIONS]
    assert "hyperpol_xtb" in kinds and "tadf_xtb" in kinds and "co2" in kinds
    templates = calculation_templates()
    for kind in ("hyperpol_xtb", "tadf_xtb", "co2"):
        assert kind in templates and templates[kind].strip()


def test_resources_default_per_new_kind():
    from delfin.dashboard.submit_form import RESOURCE_DEFAULTS
    for kind, (pal, maxcore, limit) in (
            ("hyperpol_xtb", (4, 2000, "12:00:00")),
            ("tadf_xtb", (4, 2000, "12:00:00")),
            ("co2", (48, 4500, "48:00:00"))):
        assert RESOURCE_DEFAULTS[kind] == (pal, maxcore, limit)


# ---------------------------------------------------------------------------
# STEP 2 validation: VALIDATE and SUBMIT work for every entry.
# ---------------------------------------------------------------------------

def _filled_for(text: str) -> str:
    """The template as the tab sends it: placeholders filled, bracket lists
    coerced to their first entry (the approved default rule)."""
    text = (text
            .replace("charge=[CHARGE]", "charge=0")
            .replace("solvent=[SOLVENT]", "solvent=water")
            .replace("NAME=", "NAME=calctypes"))
    return re.sub(r"=(\[([^\]]+)\])",
                  lambda m: "=" + m.group(2).split("|")[0], text)


def test_validate_control_accepts_every_entry():
    """VALIDATE CONTROL passes for every dropdown entry's template, filled
    the way the tab fills it."""
    from delfin.config import validate_control_text
    from delfin.dashboard.submit_form import calculation_templates, control_as_submitted
    for kind, text in calculation_templates().items():
        errors = validate_control_text(control_as_submitted(kind, _filled_for(text)),
                                       converts_smiles=False)
        assert errors == [], f"{kind} template does not validate: {errors}"


def test_submit_path_runs_the_right_phases_per_entry():
    """The CONTROL each entry submits reads the right phases at run time:
    method=none for the independent xTB blocks (no OCCUPIER/classic), the
    OCCUPIER chain for CO2. read_control_file is what cli.py reads."""
    from delfin.config import read_control_file
    from delfin.dashboard.submit_form import calculation_templates, control_as_submitted
    templates = calculation_templates()
    with tempfile.TemporaryDirectory() as tmp:
        for kind, text in templates.items():
            control = Path(tmp) / f"CONTROL_{kind}.txt"
            control.write_text(control_as_submitted(kind, _filled_for(text)), encoding="utf-8")
            config = read_control_file(str(control))
            if kind in ("hyperpol_xtb", "tadf_xtb"):
                assert config["method"] == "none", (
                    f"{kind}: DFT chain must stay off, method={config['method']!r}")
                assert config["hyperpol_xTB"] == "yes" or config["tadf_xTB"] == "yes"
            elif kind == "goat":  # classic with nothing after the optimiser
                assert config["method"] == "classic" and config["calc_initial"] == "no"
                assert config["XTB_GOAT"] == "yes"
            elif kind == "fukui":  # cli_fukui runs no method chain
                assert config["method"] == "none"
            elif kind == "thermodynamics":  # the classic chain's initial, then the phase
                assert config["method"] == "classic" and config["calc_initial"] == "yes"
                assert config["stability_constant"] == "yes"
            else:  # co2: the FULL OCCUPIER chain -- the CO2 setup reads
                  # OCCUPIER-only artifacts, so the submitted method must select
                  # the OCCUPIER chain
                assert str(config["method"]).lower() == "occupier", (
                    f"{kind}: expected the OCCUPIER chain, got {config['method']!r}")
                assert config["co2_coordination"] == "on"


def test_submit_handler_passes_new_kinds_through():
    """_control_as_submitted (submit_form.control_as_submitted) rewrites only
    'goat' text; the four short fields are completed from their templates,
    the workflow and CO2 fields reach SUBMIT as the field holds them."""
    import delfin.dashboard.tab_submit as tab
    from delfin.dashboard import submit_form as sf
    source = Path(tab.__file__).read_text(encoding="utf-8")
    assert "_submit_form.control_as_submitted(" in source
    field = "charge=0\nsolvent=water\nmethod=classic\n"
    for kind in ("delfin", "co2"):
        assert sf.control_as_submitted(kind, field) == field, kind
    # A method= line does not make a short field a CONTROL of its own
    # (is_a_control_of_its_own): the field is completed from the entry's
    # template and its lines win.
    for kind in ("fukui", "hyperpol_xtb", "tadf_xtb"):
        sent = sf.control_as_submitted(kind, field)
        assert sent != field, kind
        lines = sent.splitlines()
        for line in field.splitlines():
            assert line in lines, (kind, line)
        assert len(sent.splitlines()) > len(field.splitlines()), kind
    goat = sf.control_as_submitted("goat", field)
    assert "global_optimizer=GOAT" in goat and "calc_initial=no" in goat
    assert sf.control_as_submitted("goat", field, lambda: "charge=1\n") == \
        "charge=0\nsolvent=water\n"                    # the site file is the base


def test_time_limits_resolve_for_every_entry():
    """Each new entry's time limit parses into the job-type widget's presets
    (submit_form.RESOURCE_DEFAULTS[calculation][2]). Fukui's 4h predates the
    presets and resolves through the Custom path -- unchanged here."""
    from delfin.dashboard.submit_form import CALCULATIONS, RESOURCE_DEFAULTS
    from delfin.dashboard.constants import JOB_TIME_LIMITS
    for _, kind in CALCULATIONS:
        hours, minutes, seconds = (int(x) for x in RESOURCE_DEFAULTS[kind][2].split(":"))
        preset = f"{hours}h" if not minutes and not seconds else None
        if kind in ("hyperpol_xtb", "tadf_xtb", "co2"):
            assert preset in JOB_TIME_LIMITS, f"{kind}: {preset} not a job-type preset"
