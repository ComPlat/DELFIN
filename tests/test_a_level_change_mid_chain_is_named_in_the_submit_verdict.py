"""A level or grid change in the middle of a calculation chain is named in
the submit verdict.

The chain-consistency rules (``delfin/tools/_science_rules/chain.py``)
already find a level-of-theory change within one chain of steps, but two
gaps kept that finding from ever reaching the person who submits:

* the CONTROL adapter (``science_gate.control_config_to_spec``) gave every
  pseudo-step ONE shared level, and CONTROL's own mechanism for changing
  the level of a single job — ``keyword:<job>=`` overrides
  (``delfin/common/orca_overrides.py``) — was never read, so a CONTROL like

      functional=PBE0, main_basisset=def2-SVP
      keyword:input2=["def2-TZVP"]

  (SP at a larger basis after the optimisation — energies no longer
  comparable) produced no finding at all;
* the integration grid was not a compared parameter, so
  ``keyword:input2=["DefGrid3"]`` (grid changed mid-chain) was invisible
  too, even though ORCA energies at different DefGrid schemes differ
  (DefGrid2 is the default since ORCA 5.0, manual §2.10).
* even a finding the lint DID make died as a ``logger.warning`` in
  ``delfin/config.py``; the submit verdict the agent and the Submit tab
  read (``calc_policy.judge_delfin_job``) never mentioned it.

Now the verdict names each chain finding explicitly (rule, step, both
values); promotion to a refusal is a switch the person sets
(``DELFIN_CHAIN_STRICT`` or the ``agent.chain_strict`` user setting),
default warn.

Driven through the submit-verdict product entry point
``calc_policy.judge_delfin_job`` (dashboard ``/submit`` via
``tab_agent._submit_tab_verdict``, ops ``submit_calculation`` via
``judge_delfin_submission``); the spec route is driven through
``scientific_lint`` itself. The verdict text is all the judge reads.
"""
from __future__ import annotations

import pytest

from delfin.agent import calc_policy as C
from delfin.tools._science import scientific_lint
from delfin.tools.science_gate import control_config_to_spec
from delfin.config import parse_control_text

try:
    from delfin.tools.science_gate import _override_level_kwargs
except ImportError:  # absent on the base: the bundle adds it
    def _override_level_kwargs(*args, **kwargs):
        raise AssertionError(
            "delfin.tools.science_gate._override_level_kwargs does not exist "
            "on origin/main -- the bundle's new adapter step; this test is "
            "red on the base for the reason it names")

# A fully valid, single-level CONTROL (same fixture shape as
# tests/test_science_rules_reach_every_path.py, validated clean on main).
BASE = """\
NAME=demo
SMILES=CCO
charge=0
implicit_solvation_model=CPCM
solvent=water
smiles_converter=QUICK
method=manually
multiplicity_0=1
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


@pytest.fixture(autouse=True)
def _person_switch_off_by_default(monkeypatch):
    """The default is warn on EVERY machine: pin env and user settings so a
    host that happens to set the switch cannot flip these tests."""
    monkeypatch.delenv("DELFIN_CHAIN_STRICT", raising=False)
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda: {})


def _verdict(tmp_path, monkeypatch, control_text):
    """The submit verdict, host pinned like tests/test_a_checked_delfin_...
    (login node + scripted partition limits and queue: no scontrol, no
    scheduler, no host state)."""
    monkeypatch.setattr(C, "host_kind", lambda env=None: "login_node")
    return C.judge_delfin_job(
        control_text, 4, 2000, "12:00:00", base_dir=tmp_path,
        name="CONTROL.txt", pal_is_the_request=True, kind="login_node",
        limits_of=lambda _n: {"MaxTime": "48:00:00", "MaxCPUsPerNode": 128},
        jobs_now=lambda: 0)


# ------------------------------------------------------------------ basis

def test_a_basis_change_mid_chain_is_named_in_the_submit_verdict(
        tmp_path, monkeypatch):
    """RED on main: the adapter gave every step one shared level, so no
    finding existed to name, and the verdict never carried findings anyway.
    The single-level control below passes on both sides."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["def2-TZVP"]\n')
    assert "level-consistency" in v.summary, v.summary
    # names BOTH values (normalised lower-case, the comparator's canonical
    # form — _norm lower-cases so PBE0/pbe0 compare equal) and the step it
    # changes against
    assert "def2-svp" in v.summary and "def2-tzvp" in v.summary, v.summary
    # default is WARN: the job is still admitted
    assert v.admit, v.reason


def test_a_grid_change_mid_chain_is_named_in_the_submit_verdict(
        tmp_path, monkeypatch):
    """RED on main: grid was not one of the compared parameters, so
    changing the integration grid mid-chain produced no finding."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["DefGrid3"]\n')
    assert "level-consistency" in v.summary, v.summary
    assert "grid" in v.summary, v.summary
    # both grid schemes named, values normalised
    assert "defgrid2" in v.summary and "defgrid3" in v.summary, v.summary
    assert v.admit, v.reason


# ------------------------------------------------------------------ control

def test_a_single_level_chain_names_nothing_in_the_submit_verdict(
        tmp_path, monkeypatch):
    """CONTROL case, green on main and on the branch: one level through
    the whole chain must produce NO chain finding (no false positive), and
    the verdict stays as plain as it was."""
    v = _verdict(tmp_path, monkeypatch, BASE)
    assert v.admit, v.reason
    assert "science[" not in v.summary, v.summary
    assert "level-consistency" not in v.summary, v.summary


# ------------------------------------------------------------ strict switch

def test_the_person_switch_promotes_chain_findings_to_a_refusal(
        tmp_path, monkeypatch):
    """RED on main: no such switch exists and chain findings never reach
    the verdict, so nothing can be promoted."""
    monkeypatch.setenv("DELFIN_CHAIN_STRICT", "1")
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["def2-TZVP"]\n')
    assert not v.admit, "strict switch must refuse"
    assert "level-consistency" in v.reason, v.reason
    # only the switch-named chain finding refuses; the control chain is
    # untouched by the switch:
    monkeypatch.setenv("DELFIN_CHAIN_STRICT", "1")
    ok = _verdict(tmp_path, monkeypatch, BASE)
    assert ok.admit, ok.reason


def test_the_switch_reading_zero_keeps_the_default_warn(
        tmp_path, monkeypatch):
    """RED on main (no switch to read). An explicit off must not refuse: a
    switch that fires on its own PRESENCE would silence itself out of
    existence the moment a person looks at it."""
    monkeypatch.setenv("DELFIN_CHAIN_STRICT", "0")
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["def2-TZVP"]\n')
    assert v.admit, v.reason
    assert "level-consistency" in v.summary, v.summary


# ------------------------------------------------------- grid in the lint

def _rules(spec):
    return {(f.rule, f.step, f.level) for f in scientific_lint(spec)}


def test_a_grid_change_across_steps_is_a_chain_finding():
    """RED on main: _level compared method/basis/dispersion/solvent/
    solvent_model only; a pure grid change compared as one level."""
    spec = {"steps": [
        {"step": "orca_sp", "label": "a",
         "kwargs": {"method": "PBE0", "basis": "def2-SVP",
                    "grid": "defgrid2"}},
        {"step": "orca_sp", "label": "b",
         "kwargs": {"method": "PBE0", "basis": "def2-SVP",
                    "grid": "defgrid3"}},
    ]}
    rules = _rules(spec)
    assert ("level-consistency", "b", "warning") in rules, sorted(rules)
    # and the message carries the two grid values
    msg = next(f.message for f in scientific_lint(spec)
               if f.rule == "level-consistency")
    assert "defgrid2" in msg and "defgrid3" in msg, msg


def test_the_same_grid_across_steps_is_no_finding():
    """CONTROL case, green on main and branch: an unchanged grid (or any
    unchanged compared parameter) must not fire."""
    spec = {"steps": [
        {"step": "orca_sp", "label": "a",
         "kwargs": {"method": "PBE0", "basis": "def2-SVP",
                    "grid": "defgrid2"}},
        {"step": "orca_sp", "label": "b",
         "kwargs": {"method": "PBE0", "basis": "def2-SVP",
                    "grid": "defgrid2"}},
    ]}
    assert "level-consistency" not in {r for r, _, _ in _rules(spec)}


# ----------------------------------------------------- mutation-proof kills
# Each test asserts the exact branch or value one land-check mutant flips.
# A mutant that survives these tests did not change any observed behaviour.

def test_a_bare_string_override_still_produces_the_finding(
        tmp_path, monkeypatch):
    """Kills science_gate.py:209 negate_condition (elif value is not None).
    The negated mutant takes the token branch only when the value IS None,
    so a bare string override (the CONTROL parser yields str, verified via
    parse_control_text) produces no delta and no finding. Asserting the
    finding for a bare (unbracketed) entry is exactly the flipped branch."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=def2-TZVP\n')
    assert "level-consistency" in v.summary, v.summary
    assert "def2-svp" in v.summary and "def2-tzvp" in v.summary, v.summary


def test_a_non_level_override_adds_no_step_and_no_finding(
        tmp_path, monkeypatch):
    """Kills science_gate.py:222 swap_operator (len(delta) > 1 -> >=).
    RIJCOSX maps to no level family in fam_to_kw, so its delta carries
    only _target and must be filtered by len(delta) > 1; with >=, the
    adapter emits an extra orca_sp step at the unchanged level. Assert
    the exact step set and delta set — the flipped branch."""
    cfg = parse_control_text(BASE + '\nkeyword:input4=RIJCOSX\n')
    spec = control_config_to_spec(cfg)
    orca_sp = [s for s in spec["steps"] if s["step"] == "orca_sp"]
    assert orca_sp == [], [s["label"] for s in spec["steps"]]
    deltas = _override_level_kwargs(cfg)
    assert deltas == [], deltas
    assert "level-consistency" not in {r for r, _, _ in _rules(spec)}


def test_chain_rules_survives_the_module_export_contract():
    """Kills chain.py:201 drop_constant_element (drops CHAIN_RULES from
    __all__). The verdict's rule filter imports CHAIN_RULES through the
    module's declared exports (science_gate.py:564); asserting the name in
    __all__ and the import through it is the flipped branch."""
    from delfin.tools._science_rules import chain as chain_mod
    assert "CHAIN_RULES" in chain_mod.__all__, chain_mod.__all__
    assert "lint_chain" in chain_mod.__all__, chain_mod.__all__
    rules = chain_mod.CHAIN_RULES
    assert "level-consistency" in rules, sorted(rules)


def test_chain_lines_join_notes_without_dropping_the_resource_notes(
        tmp_path, monkeypatch):
    """RED on the pre-fix bundle: the chain rebuild built a fresh
    ``Verdict(True, True, summary, "", chain_lines)``, which dropped the
    resource verdict's notes and its ``information`` flag. The fix
    (dataclasses.replace) must keep BOTH: the chain lines join the notes
    that already existed instead of replacing them.
    (``_person_switch_off_by_default`` is autouse: no explicit call.)"""
    monkeypatch.setattr(C, "host_kind", lambda env=None: "login_node")
    resource = C.Verdict(True, True, "CONTROL.txt: 4 core(s), "
                                    "12:00:00 via Slurm", "",
                                    notes=["queue sees 3 jobs"],
                         information=False)
    monkeypatch.setattr(C, "_judge_job_resources",
                        lambda *a, **kw: resource)
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["DefGrid3"]\n')
    assert "level-consistency" in v.summary, v.summary
    # the chain lines joined the notes (appended after the resource's own)
    chain_notes = [n for n in v.notes if "level-consistency" in n]
    assert chain_notes, v.notes
    # ... AND the note the resource verdict already carried survived
    assert "queue sees 3 jobs" in v.notes, v.notes


def test_keyword_all_pattern_adds_no_override_step_and_no_finding(
        tmp_path, monkeypatch):
    """Kills the survived mutant 'is_pattern filter removed' (science_gate):
    keyword:all=["DefGrid3"] moves EVERY matching job at once, which the
    adapter models as one base level — a pattern must produce no override
    step (so no second level exists to compare) and no level-consistency
    line. With the filter dropped, the pattern delta survives and the
    chain finding fires on a false positive."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:all=["DefGrid3"]\n')
    assert "level-consistency" not in v.summary, v.summary
    cfg = parse_control_text(BASE + '\nkeyword:all=["DefGrid3"]\n')
    spec = control_config_to_spec(cfg)
    orca_sp = [s for s in spec["steps"] if s["step"] == "orca_sp"]
    assert orca_sp == [], [s["label"] for s in spec["steps"]]


def test_composite_basis_override_names_no_composite_warning(
        tmp_path, monkeypatch):
    """Kills the survived mutant 'CHAIN_RULES filter removed' (chain.py:201
    area): r2SCAN-3c is a composite method, not a basis change, so the
    verdict must name the override without a 'composite-with-' line — the
    composite rule's wording must not fire for a level-naming keyword
    override."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["r2SCAN-3c"]\n')
    assert "composite-with-" not in v.summary, v.summary
    assert v.admit, v.reason


def test_smd_water_override_names_the_solvent_change(
        tmp_path, monkeypatch):
    """Kills the survived mutant 'CPCM solvent extraction made a no-op'
    (science_gate, the mapped == "solvent" branch): with solvent=DMF in the
    CONTROL, keyword:input2=["SMD(water)"] changes the solvent mid-chain,
    and the verdict must name both values — dmf -> water."""
    dmf_control = BASE.replace("solvent=water", "solvent=DMF")
    v = _verdict(tmp_path, monkeypatch,
                 dmf_control + '\nkeyword:input2=["SMD(water)"]\n')
    assert "dmf -> water" in v.summary, v.summary
# ------------------------------------------------- phantom grid change

def test_a_grid_declared_in_the_input_file_is_no_phantom_change(
        tmp_path, monkeypatch):
    """RED on the bundle: `_declared_grid` read only the geom_opt line and
    defaulted to defgrid2, so when the run's input.txt itself declares
    DEFGRID3 the adapter invented a base of defgrid2 and the verdict named
    a grid change that does not exist (defgrid2 -> defgrid3) — and with
    chain_strict on it REFUSES a consistent job. The base grid reaches the
    run through the input file too: once the input text is scanned with the
    same regex, the declared base matches the override step and no finding
    fires. Assert the absence and presence of the finding through the
    product entry, not on the helper."""
    (tmp_path / "input.txt").write_text(
        "! PBE0 DEFGRID3 OPT FREQ\n", encoding="utf-8")
    control = BASE + "\ninput_file=input.txt\n" \
        + '\nkeyword:input2=["DefGrid3"]\n'
    v = _verdict(tmp_path, monkeypatch, control)
    # no phantom: the base grid the run really applies is defgrid3
    assert "defgrid2 -> defgrid3" not in v.summary, repr(v.summary)
    assert v.admit, v.reason
    # and the rule still fires for a REAL mid-chain grid change
    (tmp_path / "input.txt").write_text(
        "! PBE0 DEFGRID2 OPT FREQ\n", encoding="utf-8")
    v2 = _verdict(tmp_path, monkeypatch, control)
    assert "grid defgrid2 -> defgrid3" in v2.summary, repr(v2.summary)


# ------------------------------------------------- shipped demo fixtures

def test_the_shipped_demo_folders_reach_the_verdict_through_the_ops_route(
        tmp_path, monkeypatch):
    """RED on the bundle: the example CONTROLs carried no SMILES and no
    input.txt, so the ops submit route refused them with "input_file
    input.txt does not exist" BEFORE the chain verdict was ever built —
    the real-run probes the PR asks for could not show the feature at
    all. These are the shipped example folders, not a copy: the same
    route the ops gate drives, monkeypatched only for the host and
    settings, so the verdict is the product's own."""
    from delfin.agent.calc_policy import judge_delfin_submission
    import delfin.user_settings as us
    monkeypatch.delenv("DELFIN_CHAIN_STRICT", raising=False)
    monkeypatch.setattr(us, "load_settings", lambda: {})
    # The host is pinned as in test_a_checked_delfin_pipeline_runs_without_
    # a_dialog: a workstation with 8 cores and 32 GB, so the demo's PAL 4 is
    # inside the local limit on every machine (a 4-core runner halves to 2,
    # and the CPU limit, not the chain verdict, would answer).
    monkeypatch.setattr(C, "host_kind", lambda env=None: "workstation")
    monkeypatch.setattr(C, "_available_cpus", lambda: 8)
    monkeypatch.setattr(C, "_memory_mb", lambda: 32000)
    for folder, needle in (
            ("examples/c1_chain_verdict_demo/basis_change",
             "basis def2-svp -> def2-tzvp"),
            ("examples/c1_chain_verdict_demo/grid_change",
             "grid defgrid2 -> defgrid3")):
        v = judge_delfin_submission(folder, 4, 2000, "12:00:00")
        assert v.admit, f"{folder}: {v.reason}"
        assert needle in v.summary, repr(v.summary)


# ------------------------------------------------- control characters

def test_a_control_character_in_an_override_token_never_reaches_the_verdict(
        tmp_path, monkeypatch):
    """RED on the bundle: a keyword token carrying an ESC/OSC sequence rode
    unstripped into the finding message and from here into the verdict
    summary (`_norm` in chain.py only stripped whitespace and case). Two
    cases, both through the product entry:

    1. A REAL change (base solvent water, token CPCM(dmso+ESC)): the
       finding still fires — the strip must not silence a legitimate
       finding — and the message carries no control byte.
    2. NO real change (token CPCM(water+ESC), same solvent as the base):
       after the strip the token is plain `water`, so NO finding fires —
       the ESC had been making the adapter see a change that does not
       exist. The verdict stays plain."""
    v = _verdict(tmp_path, monkeypatch,
                 BASE + '\nkeyword:input2=["CPCM(dmso\\x1b[2J)"]\n')
    assert "solvent-inconsistent" in v.summary or \
        "level-consistency" in v.summary, v.summary
    assert "dmso" in v.summary, v.summary
    for byte in ("\x1b", "\x07"):
        assert byte not in v.summary, repr(v.summary)
        assert byte not in v.reason, repr(v.reason)
    plain = _verdict(tmp_path, monkeypatch,
                     BASE + '\nkeyword:input2=["CPCM(water\\x1b[2J)"]\n')
    assert plain.admit, plain.reason
    assert "science[" not in plain.summary, repr(plain.summary)
    assert "\x1b" not in plain.summary and "\x07" not in plain.summary, \
        repr(plain.summary)


# ------------------------------------------- an override reaches one job

def test_a_named_override_is_not_carried_into_the_other_jobs():
    """A ``keyword:<job>=`` entry reaches the job of that name only
    (``orca_overrides.override_groups``). The ESD jobs keep the base level
    and solvent, and a second override is compared at its own delta over
    the base, not at the first override's level as well."""
    cfg = parse_control_text(
        BASE + "ESD_modul=yes\n"
        + 'keyword:input2=["CPCM(dmso)"]\n'
        + 'keyword:input3=["DefGrid3"]\n')
    steps = {s["label"]: s["kwargs"] for s in control_config_to_spec(cfg)["steps"]}
    assert steps["CONTROL/ESD"]["solvent"] == "water", steps
    assert steps["CONTROL/ESD"]["grid"] == "defgrid2", steps
    assert steps["CONTROL/keyword:input2"]["solvent"] == "dmso", steps
    assert steps["CONTROL/keyword:input3"]["solvent"] == "water", steps
    assert steps["CONTROL/keyword:input3"]["grid"] == "defgrid3", steps
