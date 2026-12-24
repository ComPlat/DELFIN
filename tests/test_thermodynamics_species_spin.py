"""Reaction-mode thermodynamics: the user chooses the spin of each species.

A species in ``thermodynamics_reaction`` may carry options after the SMILES,
inside its braces: ``{[O][O]|m=3}``, ``{SMILES|occ=yes}``,
``{SMILES|m=1|bs=1,1}``.  Without options nothing changes: a species with a
metal gets an OCCUPIER run, one without is computed as a singlet.  Nothing is
guessed -- a radical without an option is an error before the run starts.

No test here starts ORCA, xTB or OCCUPIER.
"""

import threading
import time

import pytest

pytest.importorskip("rdkit")

from delfin import stability_constant as sc
from delfin.config import _load_template_defaults, validate_control_text
from delfin.pipeline import PipelineContext


def _parse_rxn_spin(reaction, input_smiles=""):
    return sc.parse_stability_reaction(reaction, input_smiles=input_smiles)


def _spin_specs_by_smiles(analysis):
    return {spec.smiles: spec for spec in analysis.unique_species}


# --------------------------------------------------------------------------
# Parser: the options
# --------------------------------------------------------------------------

def test_m_sets_the_multiplicity_by_hand():
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[O][O]|m=3}>>>{[O][O]|m=3}"))["[O][O]"]
    assert spec.multiplicity == 3
    assert spec.use_occupier is False
    assert spec.broken_sym == ""
    assert "by hand" in spec.spin_source and "m=3" in spec.spin_source


def test_occ_yes_asks_occupier_for_a_species_without_metal():
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[O][O]|occ=yes}>>>{[O][O]|occ=yes}"))["[O][O]"]
    assert spec.has_metal is False
    assert spec.use_occupier is True
    assert spec.multiplicity is None
    assert "OCCUPIER" in spec.spin_source


def test_m_with_occ_no_takes_a_metal_species_away_from_occupier():
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[Fe+2]|m=5|occ=no}>>>{[Fe+2]|m=5|occ=no}"))["[Fe+2]"]
    assert spec.has_metal is True
    assert spec.use_occupier is False
    assert spec.multiplicity == 5
    # m alone means the same: a multiplicity given by hand is not searched for.
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[Fe+2]|m=5}>>>{[Fe+2]|m=5}"))["[Fe+2]"]
    assert spec.use_occupier is False
    assert spec.multiplicity == 5


def test_bs_is_kept_and_must_fit_the_multiplicity():
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[O][O]|m=1|bs=1,1}>>>{[O][O]|m=1|bs=1,1}"))["[O][O]"]
    assert spec.multiplicity == 1
    assert spec.broken_sym == "1,1"
    assert "bs=1,1" in spec.spin_source
    # bs alone fixes the multiplicity (|NA-NB|+1), as in the OCCUPIER sequences.
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[O][O]|bs=1,1}>>>{[O][O]|bs=1,1}"))["[O][O]"]
    assert spec.multiplicity == 1
    assert spec.broken_sym == "1,1"


def test_options_are_read_without_regard_to_case_and_spaces():
    analysis = _parse_rxn_spin("{ [O][O] | M = 3 | OCC = No }>>>{[O][O]|m=3}")
    assert len(analysis.unique_species) == 1
    assert analysis.unique_species[0].multiplicity == 3


def test_the_same_smiles_in_two_spin_states_is_two_species():
    analysis = _parse_rxn_spin("{[O][O]|m=3}>>>{[O][O]|m=1}")
    assert [spec.multiplicity for spec in analysis.unique_species] == [3, 1]
    assert len({spec.folder_name for spec in analysis.unique_species}) == 2
    assert analysis.reactants[0].species_key != analysis.products[0].species_key


def test_the_expanded_reaction_shows_the_options():
    analysis = _parse_rxn_spin("2*{[CH3]|m=2}>>>{CC}")
    assert analysis.expanded_reaction == "2*{[CH3]|m=2} >>> 1*{CC}"


def test_the_charge_still_comes_from_the_smiles():
    spec = _spin_specs_by_smiles(_parse_rxn_spin("{[O-][O]|m=2}>>>{[O-][O]|m=2}"))["[O-][O]"]
    assert spec.charge == -1
    assert spec.multiplicity == 2


# --------------------------------------------------------------------------
# Parser: what is refused, and how it is said
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "reaction, needle",
    [
        # a radical without an option: singlet is impossible, nothing is guessed
        ("2*{[CH3]}>>>{CC}", "radical"),
        # wrong parity
        ("{[O][O]|m=2}>>>{[O][O]|m=2}", "even number of electrons"),
        ("2*{[CH3]|m=3}>>>{CC}", "odd number of electrons"),
        # m and occ=yes contradict each other
        ("{[O][O]|m=3|occ=yes}>>>{[O][O]|m=3|occ=yes}", "occ=yes"),
        ("{[O][O]|bs=1,1|occ=yes}>>>{[O][O]|bs=1,1|occ=yes}", "occ=yes"),
        # unknown option
        ("{[O][O]|spin=3}>>>{[O][O]|spin=3}", "unknown option"),
        ("{[O][O]|triplet}>>>{[O][O]|triplet}", "unknown option"),
        # the charge is not an option
        ("{[O][O]|charge=1}>>>{[O][O]|charge=1}", "formal charges"),
        # values that are not values
        ("{[O][O]|m=abc}>>>{[O][O]|m=abc}", "whole number"),
        ("{[O][O]|m=0}>>>{[O][O]|m=0}", "whole number"),
        ("{[O][O]|occ=maybe}>>>{[O][O]|occ=maybe}", "yes or no"),
        ("{[O][O]|m=3|m=1}>>>{[O][O]|m=3|m=1}", "twice"),
        # more unpaired electrons than electrons
        ("{[H]|m=4}>>>{[H]|m=4}", "only 1 electron"),
        # broken symmetry that is not one
        ("{[O][O]|m=3|bs=1,1}>>>{[O][O]|m=3|bs=1,1}", "multiplicity-1 state"),
        ("{[O][O]|bs=1}>>>{[O][O]|bs=1}", "two numbers"),
        ("{[O][O]|bs=1,2}>>>{[O][O]|bs=1,2}", "larger number"),
        ("{[O][O]|bs=2,1}>>>{[O][O]|bs=2,1}", "unpaired electrons"),
        # a metal species needs either OCCUPIER or a multiplicity
        ("{[Fe+2]|occ=no}>>>{[Fe+2]|occ=no}", "occ=no"),
        # with and without options: say it every time
        ("{[O][O]|m=3}>>>{[O][O]}", "with and without"),
    ],
)
def test_impossible_or_unclear_species_are_refused(reaction, needle):
    with pytest.raises(ValueError) as excinfo:
        _parse_rxn_spin(reaction)
    assert needle in str(excinfo.value)


def test_every_spin_error_explains_the_syntax_with_an_example():
    with pytest.raises(ValueError) as excinfo:
        _parse_rxn_spin("2*{[CH3]}>>>{CC}")
    text = str(excinfo.value)
    assert "m=2" in text and "m=4" in text and "occ=yes" in text
    assert "{[O][O]|m=3}" in text  # the example every such message carries


def test_input_takes_no_options():
    with pytest.raises(ValueError, match="main calculation"):
        _parse_rxn_spin("{input|m=3}>>>{O}", input_smiles="O")
    # the plain reference is what it always was
    analysis = _parse_rxn_spin("{input}>>>{O}", input_smiles="O")
    assert analysis.unique_species[0].use_input_reference is True
    assert "main calculation" in analysis.unique_species[0].spin_source


def test_the_input_smiles_written_out_with_options_is_its_own_species():
    analysis = _parse_rxn_spin("{input}>>>{[O][O]|m=1}", input_smiles="[O][O]")
    first, second = analysis.unique_species
    assert first.use_input_reference is True
    assert second.use_input_reference is False
    assert second.multiplicity == 1


def test_the_validator_reports_a_radical_before_the_run():
    lines = [
        "SMILES=O",
        "charge=0",
        "solvent=water",
        "method=classic",
        "smiles_converter=NORMAL",
        "thermodynamics=yes",
        "thermodynamics_mode=reaction",
        "thermodynamics_reaction=2*{[CH3]}>>>{CC}",
        "thdy_smiles_converter=NORMAL",
        "thdy_preopt=xtb",
    ]
    before = " | ".join(validate_control_text("\n".join(lines)))
    assert "stability_reaction" in before
    assert "radical" in before and "{[O][O]|m=3}" in before

    # the same file with the doublet said: the reaction line has nothing left to report
    lines[7] = "thermodynamics_reaction=2*{[CH3]|m=2}>>>{CC}"
    after = " | ".join(validate_control_text("\n".join(lines)))
    assert "stability_reaction" not in after
    assert before.replace(after, "").count("radical") == 1


def test_the_main_system_written_out_plainly_is_still_the_main_calculation():
    # also when it is a radical: its spin is the main calculation's business
    analysis = _parse_rxn_spin("2*{[CH3]}>>>{CC}", input_smiles="[CH3]")
    assert analysis.unique_species[0].use_input_reference is True
    assert analysis.expanded_reaction == "2*{input} >>> 1*{CC}"


# --------------------------------------------------------------------------
# Without options nothing changes
# --------------------------------------------------------------------------

def test_a_reaction_without_options_parses_as_before():
    analysis = _parse_rxn_spin("1*{[Fe+2]}+6*{O}>>>1*{input}", input_smiles="[Fe+2](O)(O)(O)(O)(O)O")
    got = [
        (s.key, s.smiles, s.label, s.charge, s.has_metal, s.folder_name, s.use_input_reference, s.source_token)
        for s in analysis.unique_species
    ]
    assert got == [
        ("[Fe+2]", "[Fe+2]", "Fe_2", 2, True, "spec_01_Fe_2", False, "[Fe+2]"),
        ("O", "O", "O", 0, False, "spec_02_O", False, "O"),
        ("[OH][Fe+2]([OH])([OH])([OH])([OH])[OH]", "[Fe+2](O)(O)(O)(O)(O)O", "input", 2, True, "spec_03_input", True, "input"),
    ]
    assert analysis.expanded_reaction == "1*{[Fe+2]} + 6*{O} >>> 1*{input}"
    metal, water, _ = analysis.unique_species
    assert (metal.use_occupier, metal.multiplicity, metal.broken_sym) == (True, None, "")
    assert (water.use_occupier, water.multiplicity, water.broken_sym) == (False, 1, "")
    assert "OCCUPIER" in metal.spin_source
    assert "default" in water.spin_source and "m=1" in water.spin_source


def _spin_species_plan(tmp_path, reaction, monkeypatch):
    closed, metal = [], []
    monkeypatch.setattr(sc, "_run_closed_shell_species", lambda **kw: closed.append(kw))
    monkeypatch.setattr(sc, "_run_metal_reaction_species", lambda **kw: metal.append(kw))
    config = _load_template_defaults()
    config["SMILES"] = "O"
    config["solvent"] = "water"
    config["stability_constant"] = "yes"
    config["stability_constant_mode"] = "reaction"
    config["stability_reaction"] = reaction
    config["thdy_smiles_converter"] = "NORMAL"
    config["thdy_preopt"] = "xtb"
    config["PAL"] = "4"
    ctx = PipelineContext(
        config=config,
        control_file_path=tmp_path / "CONTROL.txt",
        input_file="input.txt",
        charge=0,
        PAL=4,
        multiplicity=1,
        solvent="water",
        metals=[],
        main_basisset="def2-SVP",
        metal_basisset="def2-SVP",
        number_explicit_solv_molecules=0,
        total_electrons_txt=10,
        start_time=time.time(),
        name="test",
    )
    plan = sc.build_stability_reaction_plan(ctx)
    for job in plan.jobs:
        if job.job_id != "sc_postprocess":
            job.work(2)
    return plan, closed, metal


def test_plan_without_options_is_the_plan_of_before(tmp_path, monkeypatch):
    plan, closed, metal = _spin_species_plan(tmp_path, "1*{[Fe+2]}+1*{N}>>>1*{[Fe+2]}+1*{N}", monkeypatch)
    assert [job.job_id for job in plan.jobs] == [
        "sc_rxn_spec_01_Fe_2", "sc_rxn_spec_02_N", "sc_postprocess",
    ]
    assert [job.description for job in plan.jobs] == [
        "SC reaction: metal species Fe_2",
        "SC reaction: species N",
        "Thermodynamics reaction: Compute DeltaG and log K",
    ]
    assert len(metal) == 1 and metal[0]["smiles"] == "[Fe+2]" and metal[0]["charge"] == 2
    assert len(closed) == 1 and closed[0]["smiles"] == "N"
    # the singlet of before: either not said at all or said as 1 / no BS
    assert closed[0].get("multiplicity", 1) == 1
    assert closed[0].get("broken_sym", "") == ""


def test_plan_gives_each_species_the_job_its_options_ask_for(tmp_path, monkeypatch):
    plan, closed, metal = _spin_species_plan(
        tmp_path,
        "{[Fe+2]|m=5}+{[O][O]|m=3}+{N|occ=yes}+{[O][O]|m=1|bs=1,1}"
        ">>>{[Fe+2]|m=5}+{[O][O]|m=3}+{N|occ=yes}+{[O][O]|m=1|bs=1,1}",
        monkeypatch,
    )
    by_species = {(c["smiles"], c["multiplicity"]): c for c in closed}
    assert set(by_species) == {("[Fe+2]", 5), ("[O][O]", 3), ("[O][O]", 1)}
    assert by_species[("[O][O]", 1)]["broken_sym"] == "1,1"
    assert by_species[("[O][O]", 3)]["broken_sym"] == ""
    # occ=yes without a metal: the OCCUPIER worker, the one that writes species_OCCUPIER
    assert [c["smiles"] for c in metal] == ["N"]
    occ_jobs = [job for job in plan.jobs if "OCCUPIER" in job.description]
    assert len(occ_jobs) == 1 and occ_jobs[0].job_id.startswith("sc_rxn_spec_03_")


# --------------------------------------------------------------------------
# The ORCA input
# --------------------------------------------------------------------------

_O2_XYZ = "O 0.0 0.0 0.0\nO 0.0 0.0 1.21\n"


def _spin_test_orca_config():
    config = _load_template_defaults()
    config["functional"] = "PBE"
    config["main_basisset"] = "def2-SVP"
    config["solvent"] = "water"
    return config


def _stub_orca_writes_normal_termination(inp, out, *args, **kwargs):
    with open(out, "w", encoding="utf-8") as handle:
        handle.write("ORCA TERMINATED NORMALLY\n")
    return True


def _run_o2_species_with_stub_orca(tmp_path, monkeypatch, name, **extra):
    import delfin.orca

    monkeypatch.setattr(delfin.orca, "run_orca", _stub_orca_writes_normal_termination)
    workdir = tmp_path / name
    workdir.mkdir()
    (workdir / "start.txt").write_text(_O2_XYZ, encoding="utf-8")
    sc._run_closed_shell_species(
        workdir=workdir, smiles="[O][O]", charge=0, label="O2", config=_spin_test_orca_config(),
        sc_converter="NORMAL", sc_preopt="", solvent="water", cores=2,
        cwd_lock=threading.RLock(), **extra,
    )
    return (workdir / "calc.inp").read_text(encoding="utf-8")


def test_orca_input_carries_the_multiplicity_given_by_hand(tmp_path, monkeypatch):
    text = _run_o2_species_with_stub_orca(tmp_path, monkeypatch, "triplet", multiplicity=3)
    assert "* xyz 0 3\n" in text
    assert "BrokenSym" not in text


def test_orca_input_carries_broken_symmetry_as_delfin_writes_it(tmp_path, monkeypatch):
    text = _run_o2_species_with_stub_orca(tmp_path, monkeypatch, "bs", multiplicity=1, broken_sym="1,1")
    assert "* xyz 0 1\n" in text
    assert "%scf BrokenSym 1,1 end\n" in text


def test_orca_input_without_options_is_byte_identical(tmp_path, monkeypatch):
    plain = _run_o2_species_with_stub_orca(tmp_path, monkeypatch, "plain")
    said = _run_o2_species_with_stub_orca(tmp_path, monkeypatch, "said", multiplicity=1, broken_sym="")
    reference = tmp_path / "reference.inp"
    config = _spin_test_orca_config()
    config["PAL"] = 2
    sc.build_orca_input(
        config=config, coord_file=tmp_path / "plain" / "start.txt", output_file=reference,
        charge=0, multiplicity=1, found_metals=[], solvent="water", broken_sym="", include_freq=True,
    )
    assert plain == reference.read_text(encoding="utf-8")
    assert said == plain
    assert "* xyz 0 1\n" in plain


def test_occ_yes_without_metal_runs_occupier_and_uses_its_spin(tmp_path, monkeypatch):
    import delfin.copy_helpers
    import delfin.occupier
    import delfin.orca

    monkeypatch.setattr(delfin.orca, "run_orca", _stub_orca_writes_normal_termination)
    ran = []
    monkeypatch.setattr(delfin.occupier, "run_OCCUPIER", lambda **kw: ran.append(kw["work_dir"]))
    monkeypatch.setattr(delfin.copy_helpers, "read_occupier_file", lambda *a, **kw: (3, "", 1, None))
    (tmp_path / "CONTROL.txt").write_text("charge=0\ninput_file=input.txt\nPAL=4\n", encoding="utf-8")
    workdir = tmp_path / sc.THERMODYNAMICS_DIRNAME / "spec_01_O_O"
    workdir.mkdir(parents=True)
    (workdir / "start.txt").write_text(_O2_XYZ, encoding="utf-8")

    sc._run_metal_reaction_species(
        workdir=workdir, smiles="[O][O]", charge=0, label="O2", config=_spin_test_orca_config(),
        sc_converter="NORMAL", sc_preopt="", solvent="water", cores=2,
        cwd_lock=threading.RLock(),
    )

    occ_dir = workdir / "species_OCCUPIER"
    assert ran == [occ_dir]
    assert (occ_dir / "input.xyz").is_file()
    assert "charge=0" in (occ_dir / "CONTROL.txt").read_text(encoding="utf-8")
    assert "* xyz 0 3\n" in (workdir / "calc.inp").read_text(encoding="utf-8")


# --------------------------------------------------------------------------
# Evaluation and report
# --------------------------------------------------------------------------

def test_report_names_charge_multiplicity_bs_and_where_the_spin_came_from(tmp_path, monkeypatch):
    import delfin.copy_helpers

    reaction = (
        "{[Fe+2]}+{[O][O]|m=3}+{N}+{[O][O]|m=1|bs=1,1}+{C|occ=yes}"
        ">>>{[Fe+2]}+{[O][O]|m=3}+{N}+{[O][O]|m=1|bs=1,1}+{C|occ=yes}"
    )
    analysis = _parse_rxn_spin(reaction)
    sc_dir = tmp_path / sc.THERMODYNAMICS_DIRNAME
    for spec in analysis.unique_species:
        (sc_dir / spec.folder_name).mkdir(parents=True)
        if spec.use_occupier:
            occ = sc_dir / spec.folder_name / "species_OCCUPIER"
            occ.mkdir()
            (occ / "OCCUPIER.txt").write_text("stub\n", encoding="utf-8")

    monkeypatch.setattr(
        sc, "extract_free_energy",
        lambda out_path: sc.SpeciesEnergy(
            label="", folder="", charge=0, multiplicity=0, e_el=-1.0, g_rrho=0.01, g_total=-0.99,
        ),
    )
    monkeypatch.setattr(
        delfin.copy_helpers, "read_occupier_file",
        lambda folder, *a, **kw: (5, "", 2, None) if "Fe_2" in str(folder) else (1, "%scf BrokenSym 1,1 end", 3, None),
    )

    sc._run_reaction_postprocessing(
        sc_dir=sc_dir, analysis=analysis, config={}, temperature=298.15, logK_exp=None, initial_out=None,
    )
    report = (sc_dir / "STABILITY.txt").read_text(encoding="utf-8")
    blocks = []
    for spec in analysis.unique_species:
        start = report.index(f"  {spec.label}\n    SMILES:       {spec.smiles}\n")
        blocks.append(report[start:report.index("    Source:", start)])

    fe, o2_t, n, o2_bs, c = blocks
    assert "Charge:       +2" in fe and "Multiplicity: 5" in fe
    assert "Broken sym:   none" in fe and "Spin from:    OCCUPIER (default with a metal)" in fe
    assert "Multiplicity: 3" in o2_t and "Spin from:    set by hand (m=3)" in o2_t
    assert "Multiplicity: 1" in n and "Spin from:    default without a metal (m=1)" in n
    assert "Multiplicity: 1" in o2_bs and "Broken sym:   1,1" in o2_bs
    assert "Spin from:    set by hand (m=1, bs=1,1)" in o2_bs
    assert "Multiplicity: 1" in c and "Broken sym:   1,1" in c
    assert "Spin from:    OCCUPIER (asked for with occ=yes)" in c
    assert "Raw:       " + reaction in report


def test_the_example_of_the_help_and_the_messages_is_a_valid_reaction():
    sc.validate_stability_reaction_syntax(sc.REACTION_SPIN_EXAMPLE, input_smiles="O")
    analysis = _parse_rxn_spin(sc.REACTION_SPIN_EXAMPLE)
    complex_hs, dioxygen, adduct = analysis.unique_species
    assert (complex_hs.multiplicity, complex_hs.use_occupier, complex_hs.charge) == (5, False, 2)
    assert (dioxygen.multiplicity, dioxygen.use_occupier) == (3, False)
    assert (adduct.multiplicity, adduct.use_occupier, adduct.charge) == (None, True, 2)
    from delfin.common.control_validator import CONTROL_FIELD_SPECS

    spec = next(s for s in CONTROL_FIELD_SPECS if s.name == "stability_reaction")
    assert sc.REACTION_SPIN_EXAMPLE in spec.help


def test_a_radical_sent_to_occupier_is_preoptimised_as_a_doublet(tmp_path, monkeypatch):
    _plan, _closed, occ = _spin_species_plan(
        tmp_path, "2*{[CH3]|occ=yes}+{[Fe+3]}>>>2*{[CH3]|occ=yes}+{[Fe+3]}", monkeypatch,
    )
    by_smiles = {call["smiles"]: call for call in occ}
    assert by_smiles["[CH3]"]["preopt_multiplicity"] == 2
    # a metal species is handed on exactly as before
    assert "preopt_multiplicity" not in by_smiles["[Fe+3]"]
