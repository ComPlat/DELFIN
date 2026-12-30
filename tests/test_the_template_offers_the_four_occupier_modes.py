"""The CONTROL template offers the four OCCUPIER modes as a choice list (user decision 30.12.2026).

The shipped head (NEW_TEMPLATE) writes OCCUPIER_candidates=[auto|custom|dcount|dcount_all]
in place of OCCUPIER_method=auto, as method=[classic|manually|OCCUPIER] offers its
choices.  Left untouched the list is auto, read without a warning and never a
required key; each of the four values written in its place runs as itself;
validating the template gives no new message; the Submit tab passes the line on
as it stands and adds no funnel key for it.
"""

from __future__ import annotations

import logging

import pytest

import delfin.common.control_validator as cv
from delfin.common.control_validator import resolve_occupier_candidates
from delfin.config import OCCUPIER_parser, read_control_file, set_control_value, validate_control_text
from delfin.define import TEMPLATE

CHOICES = "[auto|custom|dcount|dcount_all]"


def _filled(line: str) -> str:
    text = TEMPLATE
    for key, value in (("charge", "0"), ("method", "OCCUPIER"), ("solvent", "water"),
                       ("smiles_converter", "NORMAL")):
        text = set_control_value(text, key, value)
    for old in (f"OCCUPIER_candidates={CHOICES}", "OCCUPIER_method=auto"):
        text = text.replace("\n" + old + "\n", "\n" + line + "\n")
    assert "\n" + line + "\n" in text
    return text


@pytest.fixture(autouse=True)
def _fresh(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cv._CANDIDATES_WARNED.clear()


@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser], ids=["read_control_file", "OCCUPIER_parser"])
def test_the_untouched_choice_list_runs_as_auto_without_a_word(tmp_path, caplog, reader):
    # red before: the list was an unknown value, warned about and run as auto by that route
    path = tmp_path / "CONTROL.txt"
    path.write_text(_filled(f"OCCUPIER_candidates={CHOICES}"))
    with caplog.at_level(logging.WARNING):
        config = reader(str(path))
    assert (config["OCCUPIER_candidates"], config["OCCUPIER_method"]) == ("auto", "auto")
    assert resolve_occupier_candidates(config) == "auto"
    assert not [r for r in caplog.records if "OCCUPIER_candidates" in r.getMessage()]


@pytest.mark.parametrize("value, method", [("auto", "auto"), ("custom", "manually"),
                                           ("dcount", "auto"), ("dcount_all", "auto")])
@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser], ids=["read_control_file", "OCCUPIER_parser"])
def test_each_of_the_four_modes_runs_as_itself(tmp_path, caplog, reader, value, method):
    # red before for custom (an unknown value then); auto, dcount, dcount_all green before as well
    path = tmp_path / "CONTROL.txt"
    path.write_text(_filled(f"OCCUPIER_candidates={value}"))
    with caplog.at_level(logging.WARNING):
        config = reader(str(path))
    assert (config["OCCUPIER_candidates"], config["OCCUPIER_method"]) == (value, method)
    assert not [r for r in caplog.records if "OCCUPIER_candidates" in r.getMessage()]


def test_manually_is_read_as_custom_and_manual_or_own_point_at_it(caplog):
    # red before: custom did not exist, manually was its own value
    assert resolve_occupier_candidates({"OCCUPIER_candidates": "manually"}) == "custom"
    assert resolve_occupier_candidates({"OCCUPIER_method": "manually"}) == "custom"
    with caplog.at_level(logging.WARNING):
        for typo in ("manual", "own"):
            assert cv._as_occupier_candidates(typo) == "auto"
    hints = [r.getMessage() for r in caplog.records]
    assert len(hints) == 2 and all("did you mean custom?" in h for h in hints), hints


def test_validating_the_template_gives_no_new_message():
    # pin (green before as well): the choice list adds nothing to what the old line gave
    new = validate_control_text(_filled(f"OCCUPIER_candidates={CHOICES}"))
    old = validate_control_text(_filled("OCCUPIER_method=auto"))
    assert new == old
    assert not [m for m in new if "OCCUPIER" in m]


def test_the_submit_tab_sends_the_line_as_it_stands_and_adds_no_funnel_for_it():
    # pin (green before as well): OCCUPIER_candidates is no funnel key of the new head, and the DELFIN
    # entry sends the template field as it stands
    from delfin.dashboard.submit_form import completed_for_the_run
    named_only = "charge=0\nmethod=OCCUPIER\nOCCUPIER_candidates=dcount\n"
    for calc in ("thermodynamics", "goat"):
        sent = completed_for_the_run(calc, named_only)
        assert "PRESET=" not in sent and "SELECTION=" not in sent, calc
        assert "OCCUPIER_candidates=dcount" in sent, calc
    field = _filled(f"OCCUPIER_candidates={CHOICES}")
    assert f"\nOCCUPIER_candidates={CHOICES}\n" in completed_for_the_run("delfin", field)
