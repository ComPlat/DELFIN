"""OCCUPIER_initial_bs = auto | yes | no: ligand radicals at the starting structure (user decision 29.12.2026).

An expert key, read only with OCCUPIER_candidates=dcount and written in no
template: everyone gets ``auto`` without setting anything.

* no:   the initial stage gets its metal spins only (no ligand radical, no
        broken symmetry, no pairs or triples).
* yes:  one, two and three ligand radicals for every complex.
* auto: one ligand radical per redox-active ligand unit on the metal, three at
        most ("immer BS bis 3,3 in initial teurer"); a complex without one
        gets its metal spins only.

The log and OCCUPIER.txt say in one line what was chosen and why.
"""

from __future__ import annotations

import logging

import pytest

from delfin.common.control_validator import cross_key_consistency_notes, validate_control_config
from delfin.config import parse_control_text, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_dcount import dcount_candidates
from delfin.occupier_dcount_source import dcount_resolution, parent_from_smiles

FE_AQUA = ("[OH2+][Fe-4]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]", 2)
FE_ISQ2 = ("Cl[Fe-4]12([O+]=C3C=CC=CC3=[N+]1c1ccccc1)[O+]=C1C=CC=CC1=[N+]2c1ccccc1", 0)   # Fe(III)(ISQ)2Cl
RU_BPY3 = ("[Ru-4]123([n+]4ccccc4-c4cccc[n+]14)([n+]1ccccc1-c1cccc[n+]21)[n+]1ccccc1-c1cccc[n+]31", 2)
CR_BPY3 = ("[Cr-6]123([n+]4ccccc4-c4cccc[n+]14)([n+]1ccccc1-c1cccc[n+]21)[n+]1ccccc1-c1cccc[n+]31", 0)
NI_DITHIOLENE = ("C1=CS[Ni-2](S1)([P+](C)(C)C)[P+](C)(C)C", 0)                              # one dithiolene
INNOCENT = [
    FE_AQUA,
    ("[NH3+][Pt-2]([NH3+])(Cl)Cl", 0),                                   # cisplatin
    ("[NH3+][Co-3]([NH3+])([NH3+])([NH3+])([NH3+])[NH3+]", 3),           # [Co(NH3)6]3+
    ("Cl[Cu-2](Cl)(Cl)Cl", -2),                                          # halide
    ("C[P+](C)(C)[Ni-2](Cl)(Cl)[P+](C)(C)C", 0),                         # phosphine
    ("[O+]#C[Cr-6](C#[O+])(C#[O+])(C#[O+])(C#[O+])C#[O+]", 0),           # CO
]


def _initial(case, mode=None):
    smiles, charge = case
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "ok", info
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": charge}
    if mode is not None:
        config["OCCUPIER_initial_bs"] = mode
    seq, note = dcount_resolution(config, 0, None)
    assert seq is not None, note
    return info, seq, note


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


def _plain_ladder(info):
    return dcount_candidates(d_parent=info["d"], delta=0, metal=info["metal"], parent_ligand_radical=False).sequence


@pytest.mark.parametrize("case", [FE_AQUA, FE_ISQ2, RU_BPY3, NI_DITHIOLENE])
def test_no_gives_the_metal_spins_only(case):
    info, seq, note = _initial(case, "no")
    assert seq == _plain_ladder(info)
    assert not any(e["BS"] for e in seq)
    assert "initial: OCCUPIER_initial_bs=no -> metal spins only" in note


@pytest.mark.parametrize("case", [FE_AQUA, FE_ISQ2, RU_BPY3, NI_DITHIOLENE])
def test_yes_gives_pairs_and_triples_to_every_complex(case):
    info, seq, note = _initial(case, "yes")
    full = dcount_candidates(d_parent=info["d"], delta=0, metal=info["metal"], parent_ligand_radicals=3)
    assert seq == full.sequence
    origins = {o for row in full.origins for o in row}
    assert any(o.startswith("parent-ligand-triple") for o in origins)
    assert "OCCUPIER_initial_bs=yes" in note


@pytest.mark.parametrize("case", INNOCENT)
def test_auto_gives_an_innocent_complex_the_same_list_as_no(case):
    _info, auto, note = _initial(case)
    _info, no, _note = _initial(case, "no")
    assert auto == no
    assert "initial: no redox-active ligand unit -> metal spins only" in note


def test_auto_caps_the_radicals_by_the_number_of_redox_active_ligands():
    # one dithiolene: the single ligand radical, no pair
    info, seq, note = _initial(NI_DITHIOLENE)
    assert (1, "1,1") in _pairs(seq) and (1, "2,2") not in _pairs(seq)
    assert seq == dcount_candidates(d_parent=info["d"], delta=0, metal="Ni", parent_ligand_radicals=1).sequence
    assert "initial: 1 redox-active ligand unit (dithiolene) -> metal spins + one ligand radical" in note
    # two iminosemiquinonates: the pair (BS 5,2), no triple
    info, seq, note = _initial(FE_ISQ2)
    assert (4, "5,2") in _pairs(seq)
    assert seq == dcount_candidates(d_parent=info["d"], delta=0, metal="Fe", parent_ligand_radicals=2).sequence
    assert "initial: 2 redox-active ligand units (iminosemiquinone x2) -> metal spins + ligand radicals and " \
           "ligand-radical pairs" in note
    # three bpy: the triple (BS 3,3)
    for case in (CR_BPY3, RU_BPY3):
        info, seq, note = _initial(case)
        assert (1, "3,3") in _pairs(seq)
        assert "3 redox-active ligand units (diimine x3)" in note
    # the aqua complex: none
    info, seq, _note = _initial(FE_AQUA)
    assert seq == _plain_ladder(info)


def test_the_key_touches_only_the_initial_stage():
    info = parent_from_smiles(*FE_ISQ2)
    for delta in (-1, 1, -2):
        lists = []
        for mode in ("no", "yes", "auto"):
            config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": delta,
                      "OCCUPIER_initial_bs": mode}
            lists.append(dcount_resolution(config, delta, None)[0])
        assert lists[0] == lists[1] == lists[2]


def _config(**values):
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    text = set_control_value(text, "solvent", "water")
    for key, value in values.items():
        text = text + f"\n{key}={value}\n"
    return parse_control_text(text)


def test_an_invalid_value_warns_and_runs_as_auto(caplog):
    with caplog.at_level(logging.WARNING):
        validated = validate_control_config(_config(OCCUPIER_candidates="dcount", OCCUPIER_initial_bs="maybe"))
    assert validated["OCCUPIER_initial_bs"] == "auto"
    assert any("OCCUPIER_initial_bs=maybe is not auto, yes or no; running as auto" in r.getMessage()
               for r in caplog.records)
    info = parent_from_smiles(*FE_AQUA)
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": 2,
              "OCCUPIER_initial_bs": "maybe"}
    assert dcount_resolution(config, 0, None)[0] == _plain_ladder(info)


@pytest.mark.parametrize("value, expected", [("", "auto"), ("auto", "auto"), ("YES", "yes"), ("no", "no")])
def test_the_values_are_read(value, expected):
    validated = validate_control_config(_config(OCCUPIER_candidates="dcount", OCCUPIER_initial_bs=value))
    assert validated["OCCUPIER_initial_bs"] == expected


@pytest.mark.parametrize("candidates", ["auto", "manually"])
def test_the_key_is_ignored_with_a_note_outside_dcount(candidates):
    validated = validate_control_config(_config(OCCUPIER_candidates=candidates, OCCUPIER_initial_bs="yes"))
    notes = cross_key_consistency_notes(validated)
    assert any("OCCUPIER_initial_bs=yes is read only with OCCUPIER_candidates=dcount or dcount_all; ignored here" in n
               for n in notes), notes


def test_no_note_with_dcount_or_the_default():
    for values in ({"OCCUPIER_candidates": "dcount", "OCCUPIER_initial_bs": "no"},
                   {"OCCUPIER_candidates": "dcount_all", "OCCUPIER_initial_bs": "yes"},
                   {"OCCUPIER_candidates": "auto"}):
        notes = cross_key_consistency_notes(validate_control_config(_config(**values)))
        assert not any("OCCUPIER_initial_bs" in n for n in notes)


def test_it_is_an_expert_key_no_template_writes():
    assert "OCCUPIER_initial_bs" not in TEMPLATE
    assert "OCCUPIER_initial_bs" not in TEMPLATE.replace("OCCUPIER_candidates=auto", "OCCUPIER_candidates=dcount")


def test_the_help_says_what_the_key_does():
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    spec = next(s for s in CONTROL_FIELD_SPECS if s.name == "OCCUPIER_initial_bs")
    assert spec.default == "auto" and "redox-active" in spec.help and "auto, yes, no" in spec.allowed
