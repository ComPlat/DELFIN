"""Under OCCUPIER_candidates=auto the start takes the CONTROL's own ladder (user decision 30.12.2026).

Before, reading the main CONTROL under auto dropped its OCCUPIER_sequence_profiles
block unless the text said OCCUPIER_tree=own, and the template's ladder ran at
the start and as the winner rules' baseline.  Now the CONTROL's ladder is kept
on read and in the stage copies; without one the template's stands, and a
CONTROL whose ladder is the template's resolves exactly as before.
"""

from __future__ import annotations

import logging
import re

import pytest

from delfin.config import OCCUPIER_parser, _load_template_defaults, read_control_file, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_auto import record_auto_preference
from delfin.occupier_sequences import remove_existing_sequence_blocks, resolve_sequences_for_delta

_BLOCK = re.compile(r"OCCUPIER_sequence_profiles:\n.*?\n\]\n\]\n", re.S)
USER_LADDER = """OCCUPIER_sequence_profiles:
-3,-2,-1,0,+1,+2,+3=[
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": "",    "from": 0},
  {"index": 2, "m": 5, "BS": "",    "from": 1}
]
---------------------------------
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": "",    "from": 0},
  {"index": 2, "m": 6, "BS": "",    "from": 1}
]
]
"""


def _text(ladder=None, method="auto", extra=""):
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    text = set_control_value(set_control_value(text, "solvent", "water"), "smiles_converter", "QUICK")
    text = set_control_value(text, "OCCUPIER_candidates", method)
    if ladder is not None:
        text = _BLOCK.sub(ladder, text, count=1)
    return text + extra


def _write(tmp_path, text, name="CONTROL.txt"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    (tmp_path / "input.txt").write_text("[Fe+3]\n", encoding="utf-8")
    return path


def _pairs(seq):
    return [(e["m"], e.get("BS") or "") for e in seq or []]


@pytest.fixture(autouse=True)
def _root(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(tmp_path))
    monkeypatch.chdir(tmp_path)


@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser])
def test_the_start_takes_the_controls_own_ladder(tmp_path, reader):
    # red before: the template's seven-entry ladders ran at the start
    bundle = resolve_sequences_for_delta(reader(str(_write(tmp_path, _text(USER_LADDER)))), 0)
    assert _pairs(bundle["even_seq"]) == [(1, ""), (5, "")]
    assert _pairs(bundle["odd_seq"]) == [(2, ""), (6, "")]


def test_a_stage_copy_keeps_the_ladder_for_the_winner_rules(tmp_path):
    # red before: the copy lost its ladder, so a stage read the template's
    stage = tmp_path / "initial_OCCUPIER"
    stage.mkdir()
    copy = _write(stage, _text(USER_LADDER))
    remove_existing_sequence_blocks(copy, force=True)
    text = copy.read_text(encoding="utf-8")
    assert "OCCUPIER_sequence_profiles:" in text and '"m": 5' in text
    assert "INFOS:" not in text
    bundle = resolve_sequences_for_delta(read_control_file(str(copy)), 0)
    assert _pairs(bundle["even_seq"]) == [(1, ""), (5, "")]


def test_the_winner_rules_give_the_redox_steps_as_before(tmp_path):
    # pin (green before as well): the rules window around the winner within m 1..8 whatever the
    # ladder, so the redox steps come out as with the template ladder
    config = read_control_file(str(_write(tmp_path, _text(USER_LADDER))))
    record_auto_preference("even", 2, 0, m_value=5, bs_value="")
    red1 = resolve_sequences_for_delta(config, -1)["odd_seq"]
    template = read_control_file(str(_write(tmp_path, _text(), "CONTROL_t.txt")))
    red1_template = resolve_sequences_for_delta(template, -1)["odd_seq"]
    # the pure window around m 5 and BS(4,1) after a pure winner, as before
    assert (4, "4,1") in _pairs(red1) and (4, "4,1") in _pairs(red1_template)
    assert _pairs(red1) == [(2, ""), (4, ""), (4, "4,1"), (6, ""), (8, "")]


def test_a_ladder_equal_to_the_templates_resolves_exactly_as_before(tmp_path):
    # pin (green before as well): the shipped template -- what Paper 1 ran -- is byte-identical
    config = read_control_file(str(_write(tmp_path, _text())))
    defaults = _load_template_defaults()
    assert config["_occupier_sequence_blocks"] == defaults["_occupier_sequence_blocks"]
    for delta in (0, 1, -1):
        record_auto_preference("odd" if delta else "even", 1, 0, m_value=5 if not delta else 4, bs_value="")
        assert resolve_sequences_for_delta(config, delta) == \
            resolve_sequences_for_delta({**config, "_occupier_sequence_blocks":
                                         defaults["_occupier_sequence_blocks"]}, delta)


def test_without_a_ladder_the_templates_stands(tmp_path):
    # pin (green before as well)
    config = read_control_file(str(_write(tmp_path, _text(""))))
    assert config["_occupier_sequence_blocks"] == _load_template_defaults()["_occupier_sequence_blocks"]


def test_occupier_tree_own_changes_nothing_and_is_read_quietly(tmp_path, caplog):
    # red before: only with the old own-mode text was the ladder kept, so the two differed
    caplog.set_level(logging.WARNING)
    plain = resolve_sequences_for_delta(read_control_file(str(_write(tmp_path, _text(USER_LADDER)))), 0)
    own = resolve_sequences_for_delta(
        read_control_file(str(_write(tmp_path, _text(USER_LADDER, extra="\nOCCUPIER_tree=own\n"), "C2.txt"))), 0)
    assert plain == own
    assert not [r for r in caplog.records if "OCCUPIER_tree" in r.getMessage()]


def test_manually_still_takes_the_ladder_for_every_step(tmp_path):
    # pin (green before as well)
    config = read_control_file(str(_write(tmp_path, _text(USER_LADDER, method="manually"))))
    for delta in (0, 1, -2):
        bundle = resolve_sequences_for_delta(config, delta)
        assert _pairs(bundle.get("even_seq")) == [(1, ""), (5, "")], delta
