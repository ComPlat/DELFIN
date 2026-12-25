"""An OCCUPIER redox stage gets the parent's charge moved by its delta.

The stage CONTROL.txt was rewritten with ``charge=([+-]?\\d+)``: a parent
line ``charge = 0`` (spaces, which the CONTROL parser reads as charge 0)
or a CONTROL without any charge line (default 0) was left as it was,
while the log still said "charge adjusted". The redox stage then ran at
the parent's charge. ``config.shift_control_charge`` is now the one place
the stage charge is derived, for every stage builder.
"""
from __future__ import annotations

import pytest

from delfin.config import parse_control_text, shift_control_charge
from delfin.copy_helpers import prepare_occ_folder_only_setup
from delfin.thread_safe_helpers import _update_control_file_threadsafe


def _charge(text: str) -> int:
    return int(str(parse_control_text(text).get("charge", 0)).strip())


@pytest.mark.parametrize("parent, delta, want", [
    ("input_file=x.xyz\ncharge = 0\nmultiplicity=1\n", -1, -1),
    ("input_file=x.xyz\ncharge = 0\nmultiplicity=1\n", +1, 1),
    ("input_file=x.xyz\ncharge=0\nmultiplicity=1\n", -2, -2),
    ("input_file=x.xyz\ncharge=+2\nmultiplicity=1\n", 1, 3),
    ("  charge   =   -1\nmultiplicity=2\n", -1, -2),
    ("input_file=x.xyz\nmultiplicity=1\n", -1, -1),   # no line: default 0
    ("input_file=x.xyz\nmultiplicity=1\n", 2, 2),
])
def test_the_charge_moves_by_the_delta(parent, delta, want):
    text, old, new = shift_control_charge(parent, delta)
    assert _charge(text) == want
    assert new == want and old == want - delta
    assert parse_control_text(text).get("multiplicity") == \
        parse_control_text(parent).get("multiplicity")


def test_a_zero_delta_leaves_the_text_alone():
    parent = "charge = [CHARGE]\nmultiplicity=1\n"
    assert shift_control_charge(parent, 0) == (parent, None, None)


def test_the_documentation_block_is_not_rewritten():
    parent = "charge=1\nmultiplicity=1\nINFOS:\ncharge=[CHARGE] the total charge\n"
    text, _, _ = shift_control_charge(parent, -1)
    assert text.splitlines()[0] == "charge=0"
    assert "charge=[CHARGE] the total charge" in text


def test_a_charge_that_is_not_a_number_refuses_the_stage():
    with pytest.raises(ValueError, match="not a whole number"):
        shift_control_charge("charge=[CHARGE]\nmultiplicity=1\n", -1)


@pytest.mark.parametrize("parent, want", [
    ("input_file=x.xyz\ncharge = 0\nmultiplicity=1\n", -1),
    ("input_file=x.xyz\nmultiplicity=1\n", -1),
])
def test_the_threadsafe_stage_control_carries_the_shifted_charge(
        tmp_path, capsys, parent, want):
    control = tmp_path / "CONTROL.txt"
    control.write_text(parent, encoding="utf-8")
    _update_control_file_threadsafe(control, -1)
    text = control.read_text(encoding="utf-8")
    assert _charge(text) == want
    assert parse_control_text(text)["input_file"] == "input.xyz"
    assert "charge 0 -> -1" in capsys.readouterr().out


def test_the_threadsafe_stage_fails_loudly_on_an_unreadable_charge(tmp_path):
    control = tmp_path / "CONTROL.txt"
    control.write_text("charge=[CHARGE]\nmultiplicity=1\n", encoding="utf-8")
    with pytest.raises(ValueError):
        _update_control_file_threadsafe(control, 1)


@pytest.mark.parametrize("parent", [
    "input_file=input.txt\ncharge = 0\nmultiplicity=1\nmethod=OCCUPIER\n",
    "input_file=input.txt\nmultiplicity=1\nmethod=OCCUPIER\n",
])
def test_the_scheduler_stage_control_carries_the_shifted_charge(tmp_path, parent):
    (tmp_path / "CONTROL.txt").write_text(parent, encoding="utf-8")
    (tmp_path / "input.txt").write_text("H 0 0 0\nH 0 0 0.74\n",
                                        encoding="utf-8")
    folder = prepare_occ_folder_only_setup("red_step_1_OCCUPIER", -1,
                                           parent_dir=tmp_path)
    assert _charge((folder / "CONTROL.txt").read_text(encoding="utf-8")) == -1
