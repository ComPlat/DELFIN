"""A d-count CONTROL needs no OCCUPIER ladder of its own (user decision 29.12.2026).

With OCCUPIER_candidates=dcount the candidates come from the d count.  Where
the d count falls back (no SMILES, several metals, an unknown or implausible
oxidation state, a high one without a hard donor) the fixed list stands, and a
CONTROL that holds no OCCUPIER_sequence_profiles block gets the built-in
ladder of the CONTROL template -- never a crash or an empty sequence -- and
OCCUPIER.txt says so.  A ladder the user still writes is read without a
warning and, as in auto mode, is that fallback (user decision 30.12.2026).
"""

from __future__ import annotations

import logging
import re

from delfin.config import _load_template_defaults, parse_control_text, read_control_file, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_dcount import is_dcount_sequence
from delfin.occupier_dcount_source import dcount_resolution, sequence_note
from delfin.occupier_sequences import resolve_sequences_for_delta

FE3 = {"status": "ok", "reason": "", "metal": "Fe", "n_metals": 1, "os": 3, "d": 5, "source": "CONTROL SMILES"}
NO_SMILES = {"status": "no_smiles", "reason": "no SMILES"}
_BLOCK = re.compile(r"OCCUPIER_sequence_profiles:\n.*?\n\]\n\]\n", re.S)
_USER_LADDER = """OCCUPIER_sequence_profiles:
-3,-2,-1,0,+1,+2,+3=[
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": "",    "from": 0},
  {"index": 2, "m": 3, "BS": "",    "from": 1}
]
---------------------------------
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": "",    "from": 0},
  {"index": 2, "m": 4, "BS": "",    "from": 1}
]
]
"""


def _control_text(ladder: str = "") -> str:
    text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
    text = set_control_value(text, "solvent", "water")
    text = set_control_value(set_control_value(text, "OCCUPIER_candidates", "dcount"), "smiles_converter", "QUICK")
    stripped = _BLOCK.sub(ladder, text, count=1)
    assert "OCCUPIER_sequence_profiles" not in stripped or ladder
    return stripped


def _template_ladder(key: str):
    blocks = _load_template_defaults()["_occupier_sequence_blocks"]
    return next(b for b in blocks if 0 in [int(d) for d in b["deltas"]])[key]


def _read(tmp_path, ladder: str = ""):
    control = tmp_path / "CONTROL.txt"
    control.write_text(_control_text(ladder), encoding="utf-8")
    (tmp_path / "input.txt").write_text("[Fe+3]\n", encoding="utf-8")
    return read_control_file(str(control))


def test_a_control_without_a_ladder_runs_the_d_count_and_the_fallback(tmp_path):
    # pin (green before as well): the template ladder is merged into a CONTROL that has none
    config = _read(tmp_path)
    assert config["OCCUPIER_candidates"] == "dcount"
    derived = resolve_sequences_for_delta({**config, "_occupier_dcount_parent": FE3}, 0, "odd")
    assert is_dcount_sequence(derived["odd_seq"])
    fallback = resolve_sequences_for_delta({**config, "_occupier_dcount_parent": NO_SMILES}, 0, "odd")
    assert fallback["odd_seq"] and not is_dcount_sequence(fallback["odd_seq"])
    assert [(e["m"], e["BS"]) for e in fallback["odd_seq"]] == \
        [(e["m"], e["BS"]) for e in _template_ladder("odd_seq")]


def test_a_config_without_any_ladder_falls_back_to_the_built_in_one():
    # red before: a config that never got the template ladder (parsed, not read) fell back to nothing
    config = parse_control_text(_control_text())
    assert "_occupier_sequence_blocks" not in config
    for delta, parity in ((0, "odd"), (1, "even"), (-1, "even")):
        bundle = resolve_sequences_for_delta({**config, "_occupier_dcount_parent": NO_SMILES}, delta, parity)
        assert bundle.get(f"{parity}_seq"), (delta, parity)


def test_occupier_txt_names_the_built_in_ladder(tmp_path):
    # red before: the fallback note did not say which ladder stood in
    config = {**_read(tmp_path), "_occupier_dcount_parent": NO_SMILES}
    seq = resolve_sequences_for_delta(config, 1, "even")["even_seq"]
    note = sequence_note(config, 1, seq, True)
    assert note == ("Sequence source: fixed sequence (OCCUPIER_candidates=dcount fell back: "
                    "no SMILES; built-in ladder of the CONTROL template)")


def test_a_ladder_the_user_writes_is_read_quietly_and_is_the_fallback(tmp_path, caplog):
    # red before (the fallback part): as in auto, the CONTROL's own ladder was dropped on read and the
    # built-in one stood in; now it is kept (user decision 30.12.2026) and is the fallback
    caplog.set_level(logging.WARNING)
    config = _read(tmp_path, _USER_LADDER)
    assert not [r for r in caplog.records if "sequence" in r.getMessage().lower()]
    derived, _ = dcount_resolution({**config, "_occupier_dcount_parent": FE3}, 0, "odd")
    assert is_dcount_sequence(derived)
    fallback = resolve_sequences_for_delta({**config, "_occupier_dcount_parent": NO_SMILES}, 0, "odd")
    assert [(e["m"], e["BS"]) for e in fallback["odd_seq"]] == [(2, ""), (4, "")]
    note = sequence_note({**config, "_occupier_dcount_parent": NO_SMILES}, 0, fallback["odd_seq"], False)
    assert note == "Sequence source: fixed sequence (OCCUPIER_candidates=dcount fell back: no SMILES)"
