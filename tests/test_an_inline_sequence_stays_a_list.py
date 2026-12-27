"""An inline ``even_seq = [...]`` / ``odd_seq = [...]`` reaches OCCUPIER as a list.

CONTROL files of every template generation carry the OCCUPIER sequence as an
inline list at the top level: the older templates wrote it there, and every
OCCUPIER stage folder gets one appended by the auto-sequence writer
(delfin.occupier_sequences.append_sequence_overrides).  The parser reads it as
a list of mappings.  The help-text specs for the two keys (control_validator,
CONTROL_FIELD_SPECS) used the ``_as_str`` coercer, so validation turned the list
into its ``str()`` and every reader got text.  A redox OCCUPIER stage whose
bundle lacks one parity falls back to the top-level value and stopped in
``_print_preferred_settings`` on ``'str' object has no attribute 'get'``.

The spec now checks and never changes the value (advisory): the list stays a
list, an unset key stays unset, as before the spec existed.  Which candidates
OCCUPIER computes and which one it picks is not touched.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pytest

from delfin import thread_safe_helpers as tsh
from delfin.common import control_validator as cv
from delfin.config import OCCUPIER_parser, read_control_file, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_sequences import append_sequence_overrides, resolve_sequences_for_delta

# The nine-step profile of the oldest template generation.
OLD_PROFILE = """
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": ""},
  {"index": 2, "m": 1, "BS": "1,1", "from": 1},
  {"index": 3, "m": 1, "BS": "2,2", "from": 2},
  {"index": 4, "m": 3, "BS": "", "from": 1},
  {"index": 5, "m": 3, "BS": "3,1", "from": 4},
  {"index": 6, "m": 3, "BS": "3,2", "from": 5},
  {"index": 7, "m": 5, "BS": "", "from": 1},
  {"index": 8, "m": 5, "BS": "5,1", "from": 7},
  {"index": 9, "m": 5, "BS": "5,2", "from": 8}
]
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": ""},
  {"index": 2, "m": 2, "BS": "2,1", "from": 1},
  {"index": 3, "m": 2, "BS": "3,2", "from": 2},
  {"index": 4, "m": 4, "BS": "", "from": 1},
  {"index": 5, "m": 4, "BS": "4,1", "from": 4},
  {"index": 6, "m": 4, "BS": "4,2", "from": 5},
  {"index": 7, "m": 6, "BS": "", "from": 1},
  {"index": 8, "m": 6, "BS": "6,1", "from": 7},
  {"index": 9, "m": 6, "BS": "6,2", "from": 8}
]
"""

# The 1.0.x template: the same nine steps, written with "from": 0 and the
# BrokenSym pairs of the matching parity.
PROFILE_1_0 = """
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": "",    "from": 0},
  {"index": 2, "m": 1, "BS": "1,1", "from": 1},
  {"index": 3, "m": 1, "BS": "2,2", "from": 2},
  {"index": 4, "m": 3, "BS": "",    "from": 1},
  {"index": 5, "m": 3, "BS": "3,1", "from": 4},
  {"index": 6, "m": 3, "BS": "4,2", "from": 5},
  {"index": 7, "m": 5, "BS": "",    "from": 4},
  {"index": 8, "m": 5, "BS": "5,1", "from": 7},
  {"index": 9, "m": 5, "BS": "6,2", "from": 8}
]
-------------------
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": "",    "from": 0},
  {"index": 2, "m": 2, "BS": "2,1", "from": 1},
  {"index": 3, "m": 2, "BS": "3,2", "from": 2},
  {"index": 4, "m": 4, "BS": "",    "from": 1},
  {"index": 5, "m": 4, "BS": "4,1", "from": 4},
  {"index": 6, "m": 4, "BS": "5,2", "from": 5},
  {"index": 7, "m": 6, "BS": "",    "from": 4},
  {"index": 8, "m": 6, "BS": "6,1", "from": 7},
  {"index": 9, "m": 6, "BS": "7,2", "from": 8}
]
"""

_PROFILE_SECTION = re.compile(r"OCCUPIER_sequence_profiles:\n.*?\n\]\n\]\n", re.S)


def _isl_control_text(sequences: str = "", *, method: str = "auto", keep_profiles: bool = False) -> str:
    """The shipped template as an OCCUPIER run, optionally without its profile block."""
    text = TEMPLATE
    for key, value in (("method", "OCCUPIER"), ("charge", "0"), ("solvent", "water"),
                       ("OCCUPIER_method", method)):
        text = set_control_value(text, key, value)
    if not keep_profiles:
        text, n = _PROFILE_SECTION.subn("", text, count=1)
        assert n == 1, "the template's OCCUPIER_sequence_profiles block was not found"
    return text + sequences


def _isl_put_control(folder: Path, text: str) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "CONTROL.txt"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("method", ["auto", "manually"])
def test_the_inline_profile_is_a_list_of_nine(tmp_path, method):
    cfg = OCCUPIER_parser(str(_isl_put_control(tmp_path, _isl_control_text(OLD_PROFILE, method=method))))

    for key in ("even_seq", "odd_seq"):
        assert isinstance(cfg[key], list), (key, type(cfg[key]).__name__)
        assert len(cfg[key]) == 9
        assert all(isinstance(entry, dict) for entry in cfg[key])
    assert cfg["even_seq"][5] == {"index": 6, "m": 3, "BS": "3,2", "from": 5}


def test_read_control_file_reads_it_as_a_list_too(tmp_path):
    path = _isl_put_control(tmp_path, _isl_control_text(OLD_PROFILE, method="manually"))
    cfg = read_control_file(str(path))

    assert isinstance(cfg["even_seq"], list) and len(cfg["even_seq"]) == 9
    assert isinstance(cfg["odd_seq"], list) and len(cfg["odd_seq"]) == 9


def test_a_redox_stage_falling_back_to_the_top_level_list_prints_its_settings(tmp_path, capsys):
    cfg = OCCUPIER_parser(str(_isl_put_control(tmp_path, _isl_control_text(OLD_PROFILE, method="manually"))))
    # The run knows its electron count: the bundle of red_step_2 (delta -2)
    # then holds the odd sequence only, and the even one is the top-level list.
    cfg["_neutral_electrons"] = 101
    folder = tmp_path / "red_step_2_OCCUPIER"
    folder.mkdir()
    assert list(resolve_sequences_for_delta(cfg, -2)) == ["odd_seq"]

    tsh._print_preferred_settings(folder, 2, None, 2, cfg)

    out = capsys.readouterr().out
    assert "Preferred OCCUPIER setting" in out
    assert "parity:         even_seq" in out


def test_a_sequence_that_is_text_is_named_not_an_attribute_error(tmp_path, capsys, caplog):
    folder = tmp_path / "red_step_2_OCCUPIER"
    cfg = {"OCCUPIER_method": "manually", "even_seq": "[{'index': 2}]", "odd_seq": "[]"}

    with caplog.at_level(logging.WARNING, logger=tsh.logger.name):
        tsh._print_preferred_settings(folder, 2, None, 2, cfg)

    assert "Preferred OCCUPIER setting" in capsys.readouterr().out
    assert "even_seq is str, not a list of mappings" in caplog.text


@pytest.mark.parametrize("generation", ["oldest", "1.0", "1.3"])
def test_each_template_generation_round_trips(tmp_path, generation):
    if generation == "oldest":
        text = _isl_control_text(OLD_PROFILE, method="manually")
        expected = 9
    elif generation == "1.0":
        text = _isl_control_text(PROFILE_1_0, method="manually")
        expected = 9
    else:
        # 1.3: the profile block of the shipped template; the stage folder
        # gets the resolved sequences appended as an inline list.
        text = _isl_control_text(method="manually", keep_profiles=True)
        expected = 7
    cfg = OCCUPIER_parser(str(_isl_put_control(tmp_path / generation / "red_step_1_OCCUPIER", text)))
    bundle = resolve_sequences_for_delta(cfg, -1)
    sequences = {key: cfg.get(key) or bundle.get(key) for key in ("even_seq", "odd_seq")}
    assert all(isinstance(seq, list) for seq in sequences.values())
    stage_path = _isl_put_control(tmp_path / generation / "stage" / "red_step_2_OCCUPIER", text)
    append_sequence_overrides(stage_path, sequences)

    again = OCCUPIER_parser(str(stage_path))

    for key in ("even_seq", "odd_seq"):
        assert isinstance(again[key], list), (generation, key, type(again[key]).__name__)
        assert len(again[key]) == expected
        assert again[key] == sequences[key]


def test_an_unset_sequence_stays_unset_as_before_the_spec(tmp_path):
    cfg = OCCUPIER_parser(str(_isl_put_control(tmp_path, _isl_control_text(keep_profiles=True))))

    assert "even_seq" not in cfg and "odd_seq" not in cfg
    assert cfg["_occupier_sequence_blocks"]


def test_the_spec_keeps_its_help_and_a_broken_sequence_is_still_refused():
    specs = {spec.name: spec for spec in cv.CONTROL_FIELD_SPECS}
    for key in ("even_seq", "odd_seq"):
        assert specs[key].help and specs[key].allowed
    with pytest.raises(ValueError, match="even_seq must be a list of mappings"):
        cv.validate_control_config({"even_seq": "not a list"})


def test_the_selection_path_reads_the_top_level_list_on_the_fallback(tmp_path):
    """The reader that hands the chosen candidate to the next step
    (copy_helpers.read_occupier_file) takes the same top-level list when the
    bundle lacks the parity: the preferred index maps to its multiplicity and
    BrokenSym exactly as written in the sequence."""
    from delfin.copy_helpers import read_occupier_file

    cfg = OCCUPIER_parser(str(_isl_put_control(tmp_path, _isl_control_text(OLD_PROFILE, method="manually"))))
    cfg["_neutral_electrons"] = 101
    folder = tmp_path / "red_step_2_OCCUPIER"
    folder.mkdir()
    (folder / "OCCUPIER.txt").write_text(
        "OCCUPIER summary\n(Preferred Index: 5)\n(Electron number: is_even)\n", encoding="utf-8")
    assert list(resolve_sequences_for_delta(cfg, -2)) == ["odd_seq"]

    multiplicity, broken_sym, index, _gbw = read_occupier_file(
        folder, "OCCUPIER.txt", None, None, None, cfg, verbose=False, skip_file_copy=True)

    assert (multiplicity, index) == (3, 5)
    assert broken_sym == "%scf BrokenSym 3,1 end"
