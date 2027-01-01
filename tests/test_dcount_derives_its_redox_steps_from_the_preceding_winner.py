"""OCCUPIER_candidates has two d-count sub-modes (user decision 30.12.2026).

``dcount``: the start gets the full d-count list; every oxidation and
reduction keeps every pure m of the d-count list, the one-ligand-radical
broken symmetry (at an oxidation after an open-shell winner only), the
ligand radicals a closed-shell drawing hides, and the other broken-symmetry
states where the auto rules name them around the preceding step's winner
(broken-symmetry rules, every thermally populated configuration, the
CONTROL's OWN_* settings; round 10, user decisions 30.12.2026).  Without a
recorded preceding winner the full list stands and the note says so.

``dcount_all``: the full d-count list at every step (the behaviour before).
"""

from __future__ import annotations

import pytest

from delfin.common.control_validator import validate_control_config
from delfin.config import _load_template_defaults, parse_control_text, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_auto import record_auto_preference
from delfin.occupier_dcount_source import dcount_mode, dcount_resolution, parent_from_smiles, sequence_note

import delfin.occupier_dcount_source as src

BPY3 = "[{M}]123([n+]4ccccc4-c4cccc[n+]14)([n+]1ccccc1-c1cccc[n+]21)[n+]1ccccc1-c1cccc[n+]31"
CR_BPY3 = (BPY3.format(M="Cr-4"), 2)                       # [Cr(bpy)3]2+ drawn as Cr(II) d4
FE_AQUA3 = ("[OH2+][Fe-3]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]", 3)   # Fe(III) d5, no redox-active unit


def _config(smiles, charge, delta, submode="dcount", **extra):
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "ok", info
    return {**_load_template_defaults(), "OCCUPIER_candidates": submode, "_occupier_dcount_parent": info,
            "charge": charge + delta, **extra}


def _control_text():
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    return set_control_value(text, "solvent", "water")


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


@pytest.fixture
def run_root(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _won(delta, m, bs="", index=1):
    parity = "even" if m % 2 == 1 else "odd"
    record_auto_preference(parity, index, delta, m_value=m, bs_value=bs)


# ------------------------------------------------------------- the two values

def test_both_values_are_read_and_are_d_count_modes():
    # red before: dcount_all was not a value
    text = _control_text()
    for value in ("dcount", "dcount_all", "DCOUNT_ALL"):
        validated = validate_control_config(parse_control_text(text + f"\nOCCUPIER_candidates={value}\n"))
        assert validated["OCCUPIER_candidates"] == value.lower()
        assert validated["OCCUPIER_method"] == "auto"
        assert dcount_mode(validated) and src.dcount_submode(validated) == value.lower()
    assert src.dcount_submode({"OCCUPIER_candidates": "auto"}) == ""


@pytest.mark.parametrize("typo, guess", [("dcount-all", "dcount_all"), ("dcount_full", "dcount_all"),
                                         ("dcount full", "dcount_all"), ("dcont", "dcount"),
                                         ("automatic", "auto"), ("xyz", "")])
def test_an_unknown_value_warns_with_did_you_mean_and_runs_as_auto(typo, guess, caplog):
    # red before: an unknown value stopped the run without a suggestion
    import logging
    from delfin.common import control_validator
    control_validator._CANDIDATES_WARNED.discard(typo)       # warned once per process
    caplog.set_level(logging.WARNING)
    validated = validate_control_config(parse_control_text(_control_text() + f"\nOCCUPIER_candidates={typo}\n"))
    assert validated["OCCUPIER_candidates"] == "auto"
    hint = f" (did you mean {guess}?)" if guess else ";"
    assert any(f"OCCUPIER_candidates={typo} is not auto, custom, dcount or dcount_all" in r.getMessage()
               and hint in r.getMessage() for r in caplog.records), [r.getMessage() for r in caplog.records]


# -------------------------------------------------------------- the start

@pytest.mark.parametrize("submode", ["dcount", "dcount_all"])
def test_the_start_gets_the_full_list_in_both(run_root, submode):
    # red before: the note did not name the sub-mode
    seq, note = dcount_resolution(_config(*CR_BPY3, 0, submode), 0, None)
    full, _ = dcount_resolution(_config(*CR_BPY3, 0, "dcount_all"), 0, None)
    assert seq == full
    assert note.endswith(f"OCCUPIER_candidates={submode}: the full list at the start")


# ----------------------------------------------------- from the preceding winner

def test_a_reduction_keeps_the_neighbourhood_and_the_hidden_radicals(run_root):
    # red before: every redox step got the full list.  [Cr(bpy)3]2+ red1 after a high-spin
    # quintet: BS 3,2 (Cr(III) with two bpy radicals) is no neighbour of m 5 by the auto rules,
    # but stays as a hidden ligand-radical state from the d count
    _won(0, 5)
    seq, note = dcount_resolution(_config(*CR_BPY3, -1), -1, None)
    full, _ = dcount_resolution(_config(*CR_BPY3, -1, "dcount_all"), -1, None)
    from delfin.occupier_auto import winner_rule_neighbourhood
    from delfin.occupier_sequences import _get_custom_baseline_sequences
    cfg = _config(*CR_BPY3, -1)
    near, _w = winner_rule_neighbourhood(-1, _get_custom_baseline_sequences(cfg), "odd", config=cfg)
    assert (2, "3,2") not in _pairs(near)
    assert (2, "3,2") in _pairs(seq) and (4, "4,1") in _pairs(seq)
    assert _pairs(seq) <= _pairs(full)
    assert "OCCUPIER_candidates=dcount: near the preceding winner (m 5)" in note


def test_an_oxidation_keeps_every_pure_m_and_the_radical_bs_after_an_open_shell_winner(run_root):
    # red before: the full list; round 10 (user decision 30.12.2026, "Reine m immer +
    # Radikal-BS"): Fe(III) aqua d5 high spin oxidised keeps m 1 (outside the window of m 6)
    # and the Fe(III)-ligand-radical BS 5,1, 3,1, 1,1 whatever OWN_BS_IN_OXIDATION says
    _won(0, 6)
    seq, _ = dcount_resolution(_config(*FE_AQUA3, 1), 1, None)
    full, _ = dcount_resolution(_config(*FE_AQUA3, 1, "dcount_all"), 1, None)
    assert _pairs(seq) == _pairs(full) and len(full) == 7
    assert {(1, ""), (5, "5,1"), (3, "3,1"), (1, "1,1")} <= _pairs(seq)
    with_bs, _ = dcount_resolution(_config(*FE_AQUA3, 1, OWN_BS_IN_OXIDATION="yes"), 1, None)
    assert _pairs(with_bs) == _pairs(seq)


def test_the_preceding_step_is_the_step_just_before(run_root):
    # red before: red2 got the full list.  As in auto, red2 follows red1's winner, not the start's
    _won(0, 5)
    _won(-1, 2, "3,2", index=1032)
    seq, note = dcount_resolution(_config(*CR_BPY3, -2), -2, None)
    assert "near the preceding winner (m 2 BrokenSym 3,2)" in note
    assert (1, "3,3") in _pairs(seq)                      # Cr(III) with three bpy radicals


def test_own_progressive_from_changes_only_the_from_fields(run_root):
    # pin (green before as well for the set): the kept candidates do not depend on it
    _won(0, 5)
    plain, _ = dcount_resolution(_config(*CR_BPY3, -1), -1, None)
    prog, _ = dcount_resolution(_config(*CR_BPY3, -1, OWN_progressive_from="yes"), -1, None)
    assert _pairs(plain) == _pairs(prog)


def test_every_kept_candidate_starts_from_a_kept_one(run_root):
    # pin (green before as well, with the full list): a BS candidate starts from its high-spin
    # m = NA + NB + 1 where that is kept, every other source is a kept candidate or the start
    # geometry (0)
    _won(0, 5)
    seq, _ = dcount_resolution(_config(*CR_BPY3, -1), -1, None)
    kept = {e["index"] for e in seq}
    plain = {e["m"]: e["index"] for e in seq if not e["BS"]}
    for e in seq:
        assert e["from"] == 0 or e["from"] in kept, e
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert e["from"] == plain.get(na + nb + 1, 0), e


def test_without_a_preceding_winner_the_full_list_stands_with_a_note(run_root):
    # red before: the note did not say why
    seq, note = dcount_resolution(_config(*CR_BPY3, -1), -1, None)
    full, _ = dcount_resolution(_config(*CR_BPY3, -1, "dcount_all"), -1, None)
    assert seq == full
    assert note.endswith("OCCUPIER_candidates=dcount: no winner of the preceding step recorded, "
                         "so the full list")


def test_dcount_all_keeps_the_full_list_whatever_won(run_root):
    # red before: dcount_all was not a value
    # (round 10: red2 after a closed-shell red1 winner, where dcount leaves the two-radical BS out)
    _won(-1, 1)
    seq, note = dcount_resolution(_config(*FE_AQUA3, -2, "dcount_all"), -2, None)
    near, near_note = dcount_resolution(_config(*FE_AQUA3, -2), -2, None)
    assert _pairs(near) < _pairs(seq)
    assert note.endswith("OCCUPIER_candidates=dcount_all: the full list")
    assert "left out (dcount_all would add): BS " in near_note


# ----------------------------------------------------------- OCCUPIER.txt, recalc

def test_occupier_txt_names_the_sub_mode(run_root):
    # red before: no sub-mode in the line
    _won(0, 5)
    cfg = _config(*CR_BPY3, -1)
    seq, _ = dcount_resolution(cfg, -1, None)
    assert "OCCUPIER_candidates=dcount: near the preceding winner" in sequence_note(cfg, -1, seq, False)
    fallback = sequence_note({"OCCUPIER_candidates": "dcount_all",
                              "_occupier_dcount_parent": {"status": "no_smiles", "reason": "no SMILES"}},
                             1, [{"index": 1, "m": 1, "BS": ""}], True)
    assert fallback.startswith("Sequence source: fixed sequence (OCCUPIER_candidates=dcount_all fell back: ")


def test_switching_the_sub_mode_is_a_change_that_reaches_the_configurations():
    # pin (green before as well): the recalc fingerprint of a CONTROL compares every key
    from delfin import recalc_control
    base = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    one, two = base + "\nOCCUPIER_candidates=dcount\n", base + "\nOCCUPIER_candidates=dcount_all\n"
    keys = recalc_control.changed_keys(one, two)
    assert "OCCUPIER_candidates" in keys
    assert recalc_control.ControlChange(keys=keys).reaches_occupier_fobs


def test_the_auto_mode_resolves_as_before_with_a_recorded_winner(run_root):
    # pin (green before as well): auto is untouched by the shared rules helper
    from delfin.occupier_sequences import resolve_sequences_for_delta
    _won(0, 5)
    cfg = {**_load_template_defaults(), "OCCUPIER_candidates": "auto", "charge": 1}
    bundle = resolve_sequences_for_delta(cfg, -1)
    assert [(e["m"], e["BS"]) for e in bundle["odd_seq"]] == [(2, ""), (4, ""), (4, "4,1"), (6, ""), (8, "")]
