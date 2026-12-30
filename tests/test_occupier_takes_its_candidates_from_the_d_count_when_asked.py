"""OCCUPIER takes its spin candidates from the d count only when the CONTROL asks for it.

OCCUPIER_candidates=auto or manually (or only the older OCCUPIER_method) leaves every sequence as it was.
With dcount the parent d count is read from the SMILES (or the stated
metal_oxidation_state); no SMILES, several metals or an implausible
oxidation state keep the fixed sequence, and OCCUPIER.txt says which source
was used and why.
"""

from __future__ import annotations

import json

import pytest

from delfin.common.control_validator import validate_control_config
from delfin.config import parse_control_text, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_dcount import is_dcount_sequence
from delfin.occupier_dcount_source import (
    dcount_mode,
    RECORD_NAME,
    dcount_resolution,
    load_parent,
    parent_from_smiles,
    parent_smiles,
    record_parent,
    sequence_note,
)
from delfin.occupier_sequences import _resolve_fixed_sequences_for_delta, resolve_sequences_for_delta

FE3 = {"status": "ok", "reason": "", "metal": "Fe", "n_metals": 1, "os": 3, "d": 5, "source": "CONTROL SMILES"}


def _config(**values):
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    text = set_control_value(text, "solvent", "water")
    for key, value in values.items():
        text = text + f"\n{key}={value}\n"
    return parse_control_text(text)


# ------------------------------------------------------------- the parent

def test_iron_three_is_read_from_the_smiles():
    info = parent_from_smiles("Cl[Fe](Cl)Cl", 0)
    assert (info["status"], info["metal"], info["os"], info["d"]) == ("ok", "Fe", 3, 5)


def test_the_control_charge_is_a_redox_step_of_the_smiles_species():
    # user decision 29.12.2026: a CONTROL charge other than the SMILES charge is
    # not put on the metal; the d count stays the SMILES reading (Fe(III) d5) and
    # the difference is one more redox step, metal- and ligand-centred
    info = parent_from_smiles("Cl[Fe](Cl)Cl", -1)
    assert (info["d"], info["os"], info["charge_shift"]) == (5, 3, -1)
    assert parent_from_smiles("Cl[Fe](Cl)Cl", 0)["charge_shift"] == 0


def test_an_implausible_oxidation_state_falls_back_with_a_reason():
    info = parent_from_smiles("[O][Fe]([O])([O])[O]", -1)        # Fe(VII)
    assert info["status"] == "implausible" and "metal_oxidation_state" in info["reason"]


def test_a_stated_oxidation_state_replaces_the_cut():
    info = parent_from_smiles("Cl[Fe](Cl)Cl", 0, "+2")
    assert (info["os"], info["d"], info["source"]) == (2, 6, "metal_oxidation_state")
    assert parent_from_smiles("Cl[Fe](Cl)Cl", 0, "eleven")["status"] == "override_invalid"


def test_no_smiles_and_several_metals_fall_back():
    assert parent_from_smiles("", 0)["status"] == "no_smiles"
    assert parent_from_smiles("", 0, "+3", xyz_elements=[])["status"] == "no_structure"
    assert parent_from_smiles("Cl[Fe]Cl.Cl[Fe]Cl", 0)["status"] == "multinuclear"
    assert parent_from_smiles("CCO", 0)["status"] == "no_d_metal"


def test_the_smiles_comes_from_control_or_from_the_input_file(tmp_path):
    (tmp_path / "input.txt").write_text("Cl[Fe](Cl)Cl\n")
    assert parent_smiles({"SMILES": "Cl[Co](Cl)Cl"}, tmp_path) == ("Cl[Co](Cl)Cl", "CONTROL SMILES")
    assert parent_smiles({"input_file_original": "input.txt"}, tmp_path)[0] == "Cl[Fe](Cl)Cl"
    (tmp_path / "start.txt").write_text("Fe 0 0 0\nCl 0 0 2\n")
    assert parent_smiles({"input_file": "start.txt"}, tmp_path) == ("", "")


def test_the_parent_is_recorded_for_every_stage(tmp_path, monkeypatch):
    config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 0}
    record_parent(config, tmp_path)
    assert json.loads((tmp_path / RECORD_NAME).read_text())["d"] == 5
    stage = tmp_path / "ox_step_1_OCCUPIER"
    stage.mkdir()
    monkeypatch.chdir(stage)
    stage_config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 1}
    assert load_parent(stage_config, 1)[0]["d"] == 5


def test_nothing_is_recorded_in_the_fixed_mode(tmp_path):
    assert record_parent({"SMILES": "Cl[Fe](Cl)Cl"}, tmp_path) is None
    assert not (tmp_path / RECORD_NAME).exists()


# ------------------------------------------------------------ the sequence

@pytest.mark.parametrize("method", ["auto", "manually"])
@pytest.mark.parametrize("delta", [-2, -1, 0, 1, 2])
def test_the_fixed_mode_resolves_exactly_as_before(method, delta):
    config = _config(OCCUPIER_method=method)
    keyed = _config(OCCUPIER_method=method, OCCUPIER_candidates=method)
    assert resolve_sequences_for_delta(config, delta) == _resolve_fixed_sequences_for_delta(_config(OCCUPIER_method=method), delta)
    assert resolve_sequences_for_delta(keyed, delta) == resolve_sequences_for_delta(config, delta)


@pytest.mark.parametrize("delta, key", [(0, "odd_seq"), (1, "even_seq"), (-1, "even_seq"), (-2, "odd_seq")])
def test_the_dcount_mode_puts_the_d_count_list_under_the_stage_parity(delta, key):
    config = _config(OCCUPIER_candidates="dcount")
    config["_occupier_dcount_parent"] = FE3
    bundle = resolve_sequences_for_delta(config, delta, "even" if key == "even_seq" else "odd")
    assert is_dcount_sequence(bundle[key])
    if delta == 0:
        # d5 ladder plus the parent ligand radical states (d6 or d4 with one ligand radical)
        assert {(e["m"], e["BS"]) for e in bundle[key]} == {(2, ""), (4, ""), (6, ""), (2, "2,1"), (4, "4,1")}


def test_a_parity_the_d_count_cannot_give_keeps_the_fixed_list():
    config = _config(OCCUPIER_candidates="dcount")
    config["_occupier_dcount_parent"] = FE3
    bundle = resolve_sequences_for_delta(config, 0, "even")
    assert not is_dcount_sequence(bundle.get("even_seq"))
    assert "parity" in dcount_resolution(config, 0, "even")[1]


def test_without_a_record_the_fixed_list_stands(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    config = _config(OCCUPIER_candidates="dcount")
    bundle = resolve_sequences_for_delta(config, 1, "even")
    assert bundle == _resolve_fixed_sequences_for_delta(config, 1, "even")


def test_occupier_txt_names_the_source_only_in_dcount_mode():
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": FE3}
    seq, _ = dcount_resolution(config, 1, "even")
    note = sequence_note(config, 1, seq, True)
    assert note.startswith("Sequence source: d count: parent Fe(III) d5")
    fallback = sequence_note({"OCCUPIER_candidates": "dcount",
                              "_occupier_dcount_parent": {"status": "no_smiles", "reason": "no SMILES"}},
                             1, [{"index": 1, "m": 1, "BS": ""}], True)
    # no ladder in this config: the built-in one stood in, and the note says so (29.12.2026)
    assert fallback == ("Sequence source: fixed sequence (OCCUPIER_candidates=dcount fell back: no SMILES; "
                        "built-in ladder of the CONTROL template)")
    assert sequence_note({}, 1, seq, True) == ""


# ------------------------------------------------------------ the CONTROL keys

def test_the_keys_are_validated_and_default_to_auto():
    validated = validate_control_config(_config())
    assert validated["OCCUPIER_candidates"] == "auto" and validated["OCCUPIER_method"] == "auto"
    assert validated["metal_oxidation_state"] == ""
    validated = validate_control_config(_config(OCCUPIER_candidates="DCOUNT", metal_oxidation_state="+3"))
    assert validated["OCCUPIER_candidates"] == "dcount" and validated["OCCUPIER_method"] == "auto"
    # an unknown value warns and runs as auto (user decision 30.12.2026; before: refused)
    assert validate_control_config(_config(OCCUPIER_candidates="maybe"))["OCCUPIER_candidates"] == "auto"
    with pytest.raises(Exception):
        validate_control_config(_config(metal_oxidation_state="+12"))


def test_the_older_occupier_method_is_still_read():
    validated = validate_control_config(_config(OCCUPIER_method="manually"))
    assert (validated["OCCUPIER_candidates"], validated["OCCUPIER_method"]) == ("custom", "manually")   # manually is custom since 30.12.2026
    assert not dcount_mode(validated)


def test_occupier_candidates_wins_over_a_contradicting_occupier_method(caplog):
    import delfin.common.control_validator as cv
    cv._CANDIDATES_WARNED.clear()
    with caplog.at_level("WARNING"):
        validated = validate_control_config(_config(OCCUPIER_method="manually", OCCUPIER_candidates="dcount"))
    assert (validated["OCCUPIER_candidates"], validated["OCCUPIER_method"]) == ("dcount", "auto")
    assert dcount_mode(validated)
    assert any("OCCUPIER_candidates=dcount" in r.getMessage() and "disagree" in r.getMessage()
               for r in caplog.records)
    validated = validate_control_config(_config(OCCUPIER_method="auto", OCCUPIER_candidates="manually"))
    assert validated["OCCUPIER_method"] == "manually"


def test_the_template_writes_the_four_modes_as_a_choice_list_and_nothing_else():
    # user decision 30.12.2026: the shipped head offers the four modes in place of OCCUPIER_method=auto;
    # OLD_TEMPLATE (the source of the defaults) still writes OCCUPIER_method=auto and no new key
    from delfin.define import OLD_TEMPLATE
    assert "\nOCCUPIER_candidates=[auto|custom|dcount|dcount_all]\n" in TEMPLATE
    assert "OCCUPIER_method" not in TEMPLATE and "metal_oxidation_state" not in TEMPLATE
    assert "OCCUPIER_initial_bs" not in TEMPLATE
    assert "\nOCCUPIER_method=auto\n" in OLD_TEMPLATE and "OCCUPIER_candidates" not in OLD_TEMPLATE


# ------------------------------------------------- the record belongs to its run

def _recorded_run(tmp_path, **extra):
    root = tmp_path / "run"
    root.mkdir()
    config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 0, **extra}
    record_parent(config, root)
    stage = root / "red_step_1_OCCUPIER"
    stage.mkdir()
    return root, stage


def test_the_record_holds_what_it_was_read_from(tmp_path):
    root, _ = _recorded_run(tmp_path, metal_oxidation_state="+2")
    record = json.loads((root / RECORD_NAME).read_text())
    assert (record["smiles"], record["charge"], record["override"]) == ("Cl[Fe](Cl)Cl", 0, "+2")
    assert record["root"] == str(root.resolve()) and record["d"] == 6


@pytest.mark.parametrize("edit, word", [
    ({"SMILES": "Cl[Co](Cl)Cl"}, "SMILES"),
    ({"metal_oxidation_state": "+2"}, "metal_oxidation_state"),
    ({"charge": 3}, "charge"),
])
def test_a_stage_whose_control_says_otherwise_keeps_the_fixed_list(tmp_path, monkeypatch, edit, word):
    _root, stage = _recorded_run(tmp_path)
    monkeypatch.chdir(stage)
    stage_config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": -1, **edit}
    assert load_parent(stage_config, -1)[0] is None
    seq, why = dcount_resolution(stage_config, -1, "even")
    assert seq is None and word in why
    assert sequence_note(stage_config, -1, [{"index": 1}], True).startswith(
        "Sequence source: fixed sequence (OCCUPIER_candidates=dcount fell back:")


def test_a_record_copied_from_another_run_is_not_used(tmp_path, monkeypatch):
    root, _stage = _recorded_run(tmp_path)
    other = tmp_path / "other_run"
    (other / "initial_OCCUPIER").mkdir(parents=True)
    (other / RECORD_NAME).write_bytes((root / RECORD_NAME).read_bytes())
    monkeypatch.chdir(other / "initial_OCCUPIER")
    config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 0}
    record, why = load_parent(config, 0)
    assert record is None and "another run folder" in why
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(root))       # a foreign run's root in the environment
    assert load_parent(config, 0)[0] is None or load_parent(config, 0)[0]["root"] == str(root.resolve())


def test_a_record_that_cannot_be_written_means_the_fixed_list_for_this_caller(tmp_path, monkeypatch):
    root = tmp_path / "run"
    root.mkdir()
    (root / RECORD_NAME).write_text(json.dumps({"status": "ok", "d": 5, "metal": "Fe", "os": 3,
                                                "root": str(root.resolve()), "smiles": "Cl[Fe](Cl)Cl",
                                                "smiles_source": "CONTROL SMILES", "charge": 0,
                                                "override": "", "source": "CONTROL SMILES"}))
    real_replace = __import__("os").replace

    def refuse(src, dst):
        if str(dst).endswith(RECORD_NAME):
            raise OSError("read-only file system")
        return real_replace(src, dst)

    before = (root / RECORD_NAME).read_text()
    monkeypatch.setattr("delfin.occupier_dcount_source.os.replace", refuse)
    config = {"OCCUPIER_candidates": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 0}
    record = record_parent(config, root)
    assert record["status"] == "record_failed"
    assert (root / RECORD_NAME).read_text() == before, "a record another stage wrote is never removed"
    assert not list(root.glob("*.tmp")), "no temporary file is left"
    seq, why = dcount_resolution(config, 0, "odd")
    assert seq is None and "could not be written" in why


# --------------------------------------------- start geometry + stated oxidation state

def _xyz_run(tmp_path, body):
    root = tmp_path / "run"
    root.mkdir()
    (root / "start.txt").write_text(body)
    return root


def test_an_xyz_start_with_a_stated_oxidation_state_takes_the_d_count(tmp_path):
    root = _xyz_run(tmp_path, "Fe 0.0 0.0 0.0\nCl 0.0 0.0 2.2\nCl 2.2 0.0 0.0\nCl 0.0 2.2 0.0\n")
    config = {"OCCUPIER_candidates": "dcount", "input_file": "start.txt", "charge": 0,
              "metal_oxidation_state": "+3"}
    record = record_parent(config, root)
    assert (record["status"], record["metal"], record["d"]) == ("ok", "Fe", 5)
    seq, note = dcount_resolution(config, 0, "odd")
    assert is_dcount_sequence(seq) and "start geometry" in note


def test_an_xyz_start_without_an_oxidation_state_keeps_the_fixed_list(tmp_path):
    root = _xyz_run(tmp_path, "Fe 0.0 0.0 0.0\nCl 0.0 0.0 2.2\n")
    config = {"OCCUPIER_candidates": "dcount", "input_file": "start.txt", "charge": 0}
    assert record_parent(config, root)["status"] == "no_smiles"
    assert dcount_resolution(config, 0, "odd")[0] is None


def test_an_xyz_start_with_two_metals_keeps_the_fixed_list(tmp_path):
    root = _xyz_run(tmp_path, "2\ncomment\nFe 0.0 0.0 0.0\nFe 0.0 0.0 2.6\nCl 0.0 2.2 0.0\n")
    config = {"OCCUPIER_candidates": "dcount", "input_file": "start.txt", "charge": 0,
              "metal_oxidation_state": "+3"}
    assert record_parent(config, root)["status"] == "multinuclear"


# ---------------------------------------------------------------- the legacy path

def test_the_legacy_stage_setup_records_the_parent_and_writes_the_d_count_list(tmp_path, monkeypatch):
    from delfin.copy_helpers import prepare_occ_folder_only_setup
    root = tmp_path / "run"
    root.mkdir()
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    text = set_control_value(text, "solvent", "water")
    text = set_control_value(text, "input_file", "input.txt")
    text = set_control_value(text, "smiles_converter", "NORMAL")
    (root / "CONTROL.txt").write_text(text + "\nOCCUPIER_candidates=dcount\n")
    (root / "input.txt").write_text("Cl[Fe](Cl)Cl\n")
    (root / "start.txt").write_text("Fe 0.0 0.0 0.0\nCl 0.0 0.0 2.2\nCl 2.2 0.0 0.0\nCl 0.0 2.2 0.0\n")
    monkeypatch.chdir(root)
    stage = prepare_occ_folder_only_setup("initial_OCCUPIER", 0, parent_dir=root)
    assert json.loads((root / RECORD_NAME).read_text())["d"] == 5
    stage_config = parse_control_text((stage / "CONTROL.txt").read_text())
    monkeypatch.chdir(stage)
    bundle = resolve_sequences_for_delta(stage_config, 0, "odd")
    assert is_dcount_sequence(bundle["odd_seq"])


def test_a_broken_fixed_resolution_is_not_swallowed_when_no_d_count_list_stands_in(monkeypatch, tmp_path):
    import delfin.occupier_sequences as seqs

    def broken(*a, **k):
        raise RuntimeError("auto rules failed")

    monkeypatch.setattr(seqs, "_resolve_fixed_sequences_for_delta", broken)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(RuntimeError):
        seqs.resolve_sequences_for_delta({"OCCUPIER_candidates": "dcount"}, 1, "even")
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": FE3}
    assert is_dcount_sequence(seqs.resolve_sequences_for_delta(config, 1, "even")["even_seq"])


# ------------------------------------- SMILES the bond cut would misread (Fable review F2/F3)

@pytest.mark.parametrize("smiles", [
    "N[Cr](N)(N)(Cl)(Cl)Cl",                         # NH3 with implicit H: reads as amide, Cr(VI)
    "O[Fe](O)(Cl)(Cl)Cl",                            # water with implicit H: reads as hydroxide
    "CP(C)(C)[Ni](Cl)(Cl)P(C)(C)C",                  # phosphane on a plain bond: reads as P-H phosphide
    "Cl[Fe](Cl)(n1ccccc1)n1ccccc1",                  # pyridine, lower-case, plain bond
    "Cl[Mn]2(Cl)n1cccc3ccc4cccn2c4c13",              # phen, lower-case, plain bonds
])
def test_a_donor_the_cut_would_misread_falls_back(smiles):
    info = parent_from_smiles(smiles, 0)
    assert info["status"] in {"donor_unreadable", "smiles_unsanitisable", "smiles_unreadable"}, info
    assert info.get("reason")


@pytest.mark.parametrize("smiles, metal, os_, d", [
    ("[NH3+][Cr-3]([NH3+])([NH3+])(Cl)(Cl)Cl", "Cr", 3, 3),   # charge-separated
    ("N->[Cr](<-N)(<-N)(Cl)(Cl)Cl", "Cr", 3, 3),              # dative
    ("Cl[Fe-2](Cl)([n+]1ccccc1)[n+]1ccccc1", "Fe", 2, 6),     # pyridine charge-separated
])
def test_the_charge_separated_and_dative_writings_are_read_right(smiles, metal, os_, d):
    info = parent_from_smiles(smiles, 0)
    assert (info["status"], info["metal"], info["os"], info["d"]) == ("ok", metal, os_, d), info


def test_a_stated_oxidation_state_rescues_a_misread_smiles():
    info = parent_from_smiles("N[Cr](N)(N)(Cl)(Cl)Cl", 0, "+3")
    assert (info["status"], info["d"]) == ("ok", 3)


@pytest.mark.parametrize("smiles", ["Cl[Cu]Cl.Cl[Gd](Cl)Cl", "Cl[Fe](Cl)(Cl)(Cl)[Na]", "Cl[Co](Cl)[Sn](Cl)(Cl)Cl"])
def test_a_second_metal_of_any_kind_falls_back(smiles):
    info = parent_from_smiles(smiles, 0)
    assert info["status"] == "multinuclear" and "f-block" in info["reason"], info


def test_a_second_metal_in_the_start_geometry_falls_back():
    info = parent_from_smiles("", 0, "+3", xyz_elements=["Fe", "Cl", "Gd", "Cl"])
    assert info["status"] == "multinuclear"


def test_occupier_txt_says_the_oxidation_state_was_read_and_how_to_correct_it():
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": FE3}
    seq, note = dcount_resolution(config, 1, "even")
    assert "Fe(III) d5" in note and "set metal_oxidation_state if it is wrong" in note
    stated = dict(FE3, source="metal_oxidation_state")
    _seq, note2 = dcount_resolution({"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": stated}, 1, "even")
    assert "if it is wrong" not in note2


def test_an_aryl_carbon_on_a_plain_bond_is_still_read():
    info = parent_from_smiles("Cl[Ni]c1ccccc1", 0)
    assert (info["status"], info["metal"], info["os"]) == ("ok", "Ni", 2), info


def test_lower_case_pyridine_on_a_plain_bond_is_not_cut_unsanitised():
    # RDKit cannot sanitise a neutral pyridine N with a third bond; the cut must
    # not run on the molecule taken unsanitised (it would read an amide)
    info = parent_from_smiles("Cl[Fe](Cl)(n1ccccc1)n1ccccc1", 0)
    assert info["status"] == "smiles_unsanitisable", info
    assert "metal_oxidation_state" in info["reason"]
