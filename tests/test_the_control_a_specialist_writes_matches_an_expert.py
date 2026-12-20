"""The CONTROL a specialist writes for a chemist's request, against an expert's.

Two halves:

1. The expert corpus (``scratch/expert-corpus.md``, twelve requests with the
   CONTROL an expert writes and the docs line behind every key). Each one is
   checked here with DELFIN's own ``validate_control_text`` — this half passes
   on the base commit too, which is what makes it a control: it proves the
   expert text is legal DELFIN input, not that the product produces it.

2. The measurement: ``build_workflow`` — the entry the calculation specialist
   calls — must return the CONTROL text for the request (``control_text``),
   that text must validate with no error, and every key the request states
   must appear with the value the expert would write.

Red on the base commit: ``build_workflow`` returned only a pipeline spec whose
kwargs are the literal placeholders ``{charge}``/``{method}``/``{basis}``, and
no CONTROL text at all — ``result["control_text"]`` raised KeyError. That is a
red for the reason this file names: the specialist had nothing validating to
write for a request.
"""

from __future__ import annotations

import pytest

from delfin.agent import workflow_builder as wb
from delfin.config import parse_control_text, validate_control_text


@pytest.fixture(autouse=True)
def _no_dns_lookup(monkeypatch):
    """Stop build_workflow's site-profile lookup from resolving a hostname.

    ``cluster_efficiency.advise`` -> ``slurm_submit.detect_site_profile`` calls
    the uncached ``socket.getfqdn()`` once per step; under a no-network run
    that lookup blocks. The tests here assert the drafted CONTROL, not the
    host's name, so the lookup is answered from the environment instead.
    """
    import socket

    monkeypatch.setattr(socket, "getfqdn", lambda *a, **k: "")


# ---------------------------------------------------------------------------
# 1. The expert corpus.
# ---------------------------------------------------------------------------

EXPERT = {
    "opt_freq": """input_file=creatinine.xyz
NAME=creatinine_opt_freq
charge=0
method=classic
functional=B3LYP
disp_corr=D4
ri_jkx=RIJCOSX
aux_jk=def2/J
main_basisset=def2-TZVP
solvent=water
implicit_solvation_model=CPCM
geom_opt=OPT
freq_type=FREQ
temperature=298.15
""",
    "redox_occupier": """input_file=complex.xyz
NAME=ru_redox_series
charge=2
method=OCCUPIER
calc_initial=yes
oxidation_steps=1
reduction_steps=1
calc_potential_method=2
OCCUPIER_method=auto
OCCUPIER_compare=FSPE
functional=PBE0
main_basisset=def2-SVP
metal_basisset=def2-TZVP
solvent=acetonitrile
implicit_solvation_model=CPCM
""",
    "redox_classic": """input_file=ferrocene.xyz
charge=0
method=classic
calc_initial=yes
oxidation_steps=1
reduction_steps=1
main_basisset=def2-TZVP
solvent=acetonitrile
implicit_solvation_model=SMD
""",
    "esd_abs_emission": """input_file=anthracene.xyz
charge=0
method=classic
functional=wB97X-D4
main_basisset=def2-TZVP
solvent=cyclohexane
implicit_solvation_model=CPCM
ESD_modul=yes
ESD_modus=TDDFT
states=S1,S2,T1,T2
TDDFT_nroots=6
TDDFT_TDA=TRUE
ISCs=S1>T1,T1>S1
ICs=S1>S0
emission_rates=f,p
""",
    "imag": """input_file=opt.xyz
charge=0
method=classic
main_basisset=def2-TZVP
solvent=water
implicit_solvation_model=CPCM
IMAG=yes
IMAG_scope=initial
allow_imaginary_freq=-50
""",
    "tadf": """input_file=emitter.xyz
charge=0
method=classic
solvent=toluene
implicit_solvation_model=CPCM
tadf_xTB=yes
tadf_xTB_excited_method=stda
tadf_xTB_energy_window=10.0
tadf_xTB_run_t1_opt=yes
""",
    "solvent_change": """input_file=creatinine.xyz
charge=0
method=classic
functional=B3LYP
main_basisset=def2-TZVP
solvent=acetonitrile
implicit_solvation_model=CPCM
""",
    "charged_open_shell": """input_file=radical_cation.xyz
charge=1
method=classic
multiplicity_global_opt=2
main_basisset=def2-TZVP
solvent=acetonitrile
implicit_solvation_model=CPCM
""",
    "spin_is_the_question": """input_file=fe3_complex.xyz
charge=1
method=OCCUPIER
OCCUPIER_method=auto
metal_basisset=def2-TZVP
first_coordination_sphere_metal_basisset=yes
solvent=acetonitrile
implicit_solvation_model=CPCM
""",
    "ligand_smiles": """SMILES=[Cl-][Pd+2]([Cl-])([N]1=CC=CC=C1)[N]2=CC=CC=C2
charge=0
method=classic
smiles_converter=MANTA
main_basisset=def2-SVP
metal_basisset=def2-TZVP
solvent=acetonitrile
implicit_solvation_model=CPCM
""",
    "anion_diffuse": """input_file=acetate.xyz
charge=-1
method=classic
functional=B3LYP
main_basisset=ma-def2-TZVP
solvent=water
implicit_solvation_model=CPCM
""",
    "opt_freq_sp": """input_file=molecule.xyz
charge=0
method=classic
functional=wB97X-D4
main_basisset=def2-TZVP
solvent=water
implicit_solvation_model=CPCM
temperature=298.15
""",
}


@pytest.mark.parametrize("name", sorted(EXPERT))
def test_the_expert_text_is_legal_delfin_input(name):
    """Control half: passes on the base commit and after the change.

    It binds to DELFIN's validator, not to what this host has installed: no
    skip, no ``which``, no environment probe.
    """
    text = EXPERT[name]
    assert validate_control_text(text) == [], name

    cfg = parse_control_text(text)
    # Every expert CONTROL states the workflow and the charge: the run is not
    # defined without them (control_validator, both keys required=True).
    assert str(cfg.get("method")).strip(), f"{name}: method is the engine"
    assert cfg.get("charge") is not None, f"{name}: charge defines the species"


# ---------------------------------------------------------------------------
# 2. The product path: what the specialist's entry produces for the request.
# ---------------------------------------------------------------------------

REQUESTS = {
    # (request a chemist types, the expert CONTROL it should lead to, keys of
    #  that expert CONTROL the request STATES and the draft must reproduce)
    "opt_freq": (
        "Optimise creatinine and run frequencies at B3LYP/def2-TZVP with D4, "
        "in water",
        "opt_freq",
        {"charge": 0, "method": "classic", "functional": "B3LYP",
         "main_basisset": "def2-TZVP", "solvent": "water",
         "implicit_solvation_model": "CPCM"},
    ),
    "solvent_change": (
        "Same calculation as before but in acetonitrile instead of water",
        "solvent_change",
        {"solvent": "acetonitrile", "implicit_solvation_model": "CPCM"},
    ),
    "charged_open_shell": (
        "Optimise the doublet ground state of my radical cation, overall "
        "charge +1, in acetonitrile",
        "charged_open_shell",
        {"charge": 1, "multiplicity_global_opt": 2, "solvent": "acetonitrile"},
    ),
    "spin_is_the_question": (
        "Which spin state is the ground state of this Fe(III) complex? "
        "Charge +1, in acetonitrile",
        "spin_is_the_question",
        {"charge": 1, "method": "OCCUPIER", "solvent": "acetonitrile"},
    ),
    "esd_abs_emission": (
        "Absorption and emission spectrum of anthracene by TD-DFT, states S1, "
        "S2, T1 and T2, in cyclohexane",
        "esd_abs_emission",
        {"ESD_modul": "yes", "states": "S1,S2,T1,T2", "solvent": "cyclohexane",
         "emission_rates": "f,p"},
    ),
    "tadf": (
        "Screen this emitter for TADF: I need the S1-T1 gap, in toluene",
        "tadf",
        {"tadf_xTB": "yes", "solvent": "toluene"},
    ),
    "imag": (
        "My optimised structure still has one imaginary frequency at "
        "-32 cm-1 - take it to a true minimum, in water",
        "imag",
        {"IMAG": "yes", "solvent": "water"},
    ),
    "redox": (
        "Oxidation and reduction potential of ferrocene, classic method, "
        "one step each, in acetonitrile",
        "redox_classic",
        {"oxidation_steps": "1", "reduction_steps": "1",
         "solvent": "acetonitrile"},
    ),
    "anion": (
        "Optimise the acetate anion, charge -1, and give me its frequencies, "
        "in water",
        "anion_diffuse",
        {"charge": -1, "solvent": "water"},
    ),
    "ligand_smiles": (
        "Build the complex from SMILES [Cl-][Pd+2]([Cl-])([N]1=CC=CC=C1)"
        "[N]2=CC=CC=C2 then optimise, in acetonitrile",
        "ligand_smiles",
        {"smiles_converter": "MANTA", "solvent": "acetonitrile"},
    ),
}


@pytest.mark.parametrize("name", sorted(REQUESTS))
def test_the_draft_control_validates_and_says_what_the_request_states(name):
    """Red on the base commit: there was no control_text to validate."""
    request, _expert_name, expected = REQUESTS[name]
    result = wb.build_workflow(request)

    assert "control_text" in result, (
        "the specialist's entry must return the CONTROL it would write; "
        f"it returned only {sorted(result)}")
    text = result["control_text"]
    assert text.strip(), "an empty CONTROL is not a CONTROL"

    errors = validate_control_text(text)
    assert errors == [], f"the draft CONTROL does not validate: {errors}\n{text}"

    cfg = parse_control_text(text)
    for key, want in expected.items():
        got = cfg.get(key)
        # `states` is a list in the parsed config (config.py esd_list_items);
        # every other key is a scalar. Compare like with like.
        if isinstance(got, (list, tuple)):
            got = ",".join(str(x) for x in got)
        assert str(got).strip() == str(want), (
            f"{name}: {key}={got!r}, the expert writes {want!r}\n{text}")
    # The result says whether the text it hands over is legal, like every
    # other check in the chain: no silent pass.
    assert result["checks"]["control_ok"] is True


def test_a_request_with_no_level_of_theory_still_validates():
    """The common case: the chemist names the task and nothing else.

    The draft may then be DELFIN's documented default, but it must be a
    CONTROL that validates — not the shipped template, whose placeholders
    `[CHARGE]`, `[METHOD]`, `[SOLVENT]` stop the run.
    """
    result = wb.build_workflow("Give me frequencies for this molecule")
    assert validate_control_text(result["control_text"]) == []
    assert result["checks"]["control_ok"] is True
    cfg = parse_control_text(result["control_text"])
    # Documented defaults, from the template DELFIN ships (define.py:183-196).
    assert cfg.get("functional") == "PBE0"
    assert cfg.get("main_basisset") == "def2-SVP"
    assert cfg.get("geom_opt") == "OPT"
    assert cfg.get("freq_type") == "FREQ"


@pytest.mark.parametrize("request_text", [
    "redox potentials of nitrobenzene [O-][N+](=O)c1ccccc1 in acetonitrile",
    "oxidation potential of an organic dye, reported in 1.2 V vs Fc",
])
def test_a_charged_main_group_atom_or_a_volt_is_not_a_metal(request_text):
    """A redox series without a metal runs classic, not OCCUPIER."""
    cfg = parse_control_text(wb.build_workflow(request_text)["control_text"])
    assert cfg.get("method") == "classic"


def test_a_metal_bracket_atom_still_selects_occupier_for_redox():
    result = wb.build_workflow("redox potentials of [Fe+2] complex in water")
    assert parse_control_text(result["control_text"]).get("method") == "OCCUPIER"


def test_an_invalid_draft_is_reported_not_raised(monkeypatch):
    """A draft the validator refuses comes back as a finding in the checks."""
    monkeypatch.setitem(wb._CONTROL_DEFAULTS, "charge", "not-a-number")
    result = wb.build_workflow("Give me frequencies for this molecule")
    assert result["checks"]["control_ok"] is False
    assert result["checks"]["control_errors"]
    assert result["checks"]["ok"] is False
