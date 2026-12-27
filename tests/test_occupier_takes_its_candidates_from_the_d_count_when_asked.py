"""OCCUPIER takes its spin candidates from the d count only when the CONTROL asks for it.

OCCUPIER_sequence_source=fixed (the default) leaves every sequence as it was.
With dcount the parent d count is read from the SMILES (or the stated
OCCUPIER_metal_oxidation_state); no SMILES, several metals or an implausible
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


def test_the_control_charge_counts_not_the_smiles_charge():
    assert parent_from_smiles("Cl[Fe](Cl)Cl", -1)["d"] == 6


def test_an_implausible_oxidation_state_falls_back_with_a_reason():
    info = parent_from_smiles("[O][Fe]([O])([O])[O]", -1)        # Fe(VII)
    assert info["status"] == "implausible" and "OCCUPIER_metal_oxidation_state" in info["reason"]


def test_a_stated_oxidation_state_replaces_the_cut():
    info = parent_from_smiles("Cl[Fe](Cl)Cl", 0, "+2")
    assert (info["os"], info["d"], info["source"]) == (2, 6, "OCCUPIER_metal_oxidation_state")
    assert parent_from_smiles("Cl[Fe](Cl)Cl", 0, "eleven")["status"] == "override_invalid"


def test_no_smiles_and_several_metals_fall_back():
    assert parent_from_smiles("", 0)["status"] == "no_smiles"
    assert parent_from_smiles("", 0, "+3")["status"] == "no_smiles", "coordinates alone never give a d count"
    assert parent_from_smiles("Cl[Fe]Cl.Cl[Fe]Cl", 0)["status"] == "multinuclear"
    assert parent_from_smiles("CCO", 0)["status"] == "no_d_metal"


def test_the_smiles_comes_from_control_or_from_the_input_file(tmp_path):
    (tmp_path / "input.txt").write_text("Cl[Fe](Cl)Cl\n")
    assert parent_smiles({"SMILES": "Cl[Co](Cl)Cl"}, tmp_path) == ("Cl[Co](Cl)Cl", "CONTROL SMILES")
    assert parent_smiles({"input_file_original": "input.txt"}, tmp_path)[0] == "Cl[Fe](Cl)Cl"
    (tmp_path / "start.txt").write_text("Fe 0 0 0\nCl 0 0 2\n")
    assert parent_smiles({"input_file": "start.txt"}, tmp_path) == ("", "")


def test_the_parent_is_recorded_for_every_stage(tmp_path, monkeypatch):
    config = {"OCCUPIER_sequence_source": "dcount", "SMILES": "Cl[Fe](Cl)Cl", "charge": 0}
    record_parent(config, tmp_path)
    assert json.loads((tmp_path / RECORD_NAME).read_text())["d"] == 5
    stage = tmp_path / "ox_step_1_OCCUPIER"
    stage.mkdir()
    monkeypatch.chdir(stage)
    assert load_parent({"OCCUPIER_sequence_source": "dcount"})["d"] == 5


def test_nothing_is_recorded_in_the_fixed_mode(tmp_path):
    assert record_parent({"SMILES": "Cl[Fe](Cl)Cl"}, tmp_path) is None
    assert not (tmp_path / RECORD_NAME).exists()


# ------------------------------------------------------------ the sequence

@pytest.mark.parametrize("method", ["auto", "manually"])
@pytest.mark.parametrize("delta", [-2, -1, 0, 1, 2])
def test_the_fixed_mode_resolves_exactly_as_before(method, delta):
    config = _config(OCCUPIER_method=method)
    keyed = _config(OCCUPIER_method=method, OCCUPIER_sequence_source="fixed")
    assert resolve_sequences_for_delta(config, delta) == _resolve_fixed_sequences_for_delta(_config(OCCUPIER_method=method), delta)
    assert resolve_sequences_for_delta(keyed, delta) == resolve_sequences_for_delta(config, delta)


@pytest.mark.parametrize("delta, key", [(0, "odd_seq"), (1, "even_seq"), (-1, "even_seq"), (-2, "odd_seq")])
def test_the_dcount_mode_puts_the_d_count_list_under_the_stage_parity(delta, key):
    config = _config(OCCUPIER_method="manually", OCCUPIER_sequence_source="dcount")
    config["_occupier_dcount_parent"] = FE3
    bundle = resolve_sequences_for_delta(config, delta, "even" if key == "even_seq" else "odd")
    assert is_dcount_sequence(bundle[key])
    if delta == 0:
        assert {(e["m"], e["BS"]) for e in bundle[key]} == {(2, ""), (4, ""), (6, "")}


def test_a_parity_the_d_count_cannot_give_keeps_the_fixed_list():
    config = _config(OCCUPIER_method="manually", OCCUPIER_sequence_source="dcount")
    config["_occupier_dcount_parent"] = FE3
    bundle = resolve_sequences_for_delta(config, 0, "even")
    assert not is_dcount_sequence(bundle.get("even_seq"))
    assert "parity" in dcount_resolution(config, 0, "even")[1]


def test_without_a_record_the_fixed_list_stands(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    config = _config(OCCUPIER_method="manually", OCCUPIER_sequence_source="dcount")
    bundle = resolve_sequences_for_delta(config, 1, "even")
    assert bundle == _resolve_fixed_sequences_for_delta(config, 1, "even")


def test_occupier_txt_names_the_source_only_in_dcount_mode():
    config = {"OCCUPIER_sequence_source": "dcount", "_occupier_dcount_parent": FE3}
    seq, _ = dcount_resolution(config, 1, "even")
    note = sequence_note(config, 1, seq, True)
    assert note.startswith("Sequence source: d count: parent Fe(III) d5")
    fallback = sequence_note({"OCCUPIER_sequence_source": "dcount",
                              "_occupier_dcount_parent": {"status": "no_smiles", "reason": "no SMILES"}},
                             1, [{"index": 1, "m": 1, "BS": ""}], True)
    assert fallback == "Sequence source: fixed sequence (OCCUPIER_sequence_source=dcount fell back: no SMILES)"
    assert sequence_note({}, 1, seq, True) == ""


# ------------------------------------------------------------ the CONTROL keys

def test_the_keys_are_validated_and_default_to_the_fixed_sequence():
    validated = validate_control_config(_config())
    assert validated["OCCUPIER_sequence_source"] == "fixed"
    assert validated["OCCUPIER_metal_oxidation_state"] == ""
    validated = validate_control_config(_config(OCCUPIER_sequence_source="DCOUNT",
                                                OCCUPIER_metal_oxidation_state="+3"))
    assert validated["OCCUPIER_sequence_source"] == "dcount"
    with pytest.raises(Exception):
        validate_control_config(_config(OCCUPIER_sequence_source="maybe"))
    with pytest.raises(Exception):
        validate_control_config(_config(OCCUPIER_metal_oxidation_state="+12"))


def test_the_template_is_unchanged():
    assert "OCCUPIER_sequence_source" not in TEMPLATE
