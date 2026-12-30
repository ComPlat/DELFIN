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


# ------------------------------------------------- round 10 (independent review 30.12.2026)

@pytest.mark.parametrize("bracket, value, method", [("[dcount]", "dcount", "auto"),
                                                    ("[dcount_all]", "dcount_all", "auto"),
                                                    ("[custom]", "custom", "manually"),
                                                    ("[manually]", "custom", "manually"),
                                                    ("[auto]", "auto", "auto")])
@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser], ids=["read_control_file", "OCCUPIER_parser"])
def test_a_bracket_with_one_mode_is_that_mode(tmp_path, caplog, reader, bracket, value, method):
    # red before (review I2): every bracket of valid modes ran as auto without a word, so a user
    # who picked by deleting the other options got auto, and with [custom] lost the own ladder
    from delfin.occupier_sequences import _control_text_runs_auto
    text = _filled(f"OCCUPIER_candidates={bracket}")
    path = tmp_path / "CONTROL.txt"
    path.write_text(text)
    with caplog.at_level(logging.WARNING):
        config = reader(str(path))
    assert (config["OCCUPIER_candidates"], config["OCCUPIER_method"]) == (value, method)
    assert resolve_occupier_candidates(config) == value
    assert _control_text_runs_auto(text) == (value != "custom")
    assert not [r for r in caplog.records if "OCCUPIER_candidates" in r.getMessage()]


@pytest.mark.parametrize("bracket", ["[custom|dcount]", "[auto|custom|dcount]", "[dcount|dcount_all]"])
def test_a_narrowed_list_of_several_modes_runs_as_auto_and_says_so(tmp_path, caplog, bracket):
    # red before: no warning; the template's full list stays quiet (first test above)
    path = tmp_path / "CONTROL.txt"
    path.write_text(_filled(f"OCCUPIER_candidates={bracket}"))
    with caplog.at_level(logging.WARNING):
        config = read_control_file(str(path))
    assert (config["OCCUPIER_candidates"], config["OCCUPIER_method"]) == ("auto", "auto")
    said = [r.getMessage() for r in caplog.records if "OCCUPIER_candidates" in r.getMessage()]
    assert len(said) == 1 and f"OCCUPIER_candidates={bracket} is a list of several modes" in said[0], said


def test_the_text_check_agrees_with_the_resolver_for_the_empty_value_and_spaced_method_lines():
    # red before (review N3): the config said auto, the text check not (no literal
    # OCCUPIER_method=auto), so old generated override blocks were not stripped from a stage copy
    from delfin.config import parse_control_text
    from delfin.occupier_sequences import _control_text_runs_auto
    for line, extra in (("OCCUPIER_candidates=", ""), (f"OCCUPIER_candidates={CHOICES}", "\nOCCUPIER_method = auto\n"),
                        (f"OCCUPIER_candidates={CHOICES}", "\nOCCUPIER_method = manually\n")):
        text = _filled(line) + extra
        assert _control_text_runs_auto(text) == (resolve_occupier_candidates(parse_control_text(text)) != "custom"), \
            (line, extra)
    assert _control_text_runs_auto(_filled("OCCUPIER_candidates="))


@pytest.mark.parametrize("typo", ["manual", "own", "custum"])
def test_an_unknown_value_that_runs_as_auto_says_so_in_occupier_txt(tmp_path, typo):
    # red before (review N4): only the log said it; OCCUPIER.txt had no line outside the d-count modes
    from delfin.reporting.occupier_reports import _sequence_source_note
    path = tmp_path / "CONTROL.txt"
    path.write_text(_filled(f"OCCUPIER_candidates={typo}"))
    config = read_control_file(str(path))
    assert config["OCCUPIER_candidates"] == "auto"
    note = _sequence_source_note(config, [{"index": 1, "m": 1, "BS": "", "from": 0}], True)
    assert note == (f"Sequence source: OCCUPIER_candidates={typo} is not auto, custom, dcount or dcount_all; "
                    "ran as auto (see the log for a did-you-mean)")
    for good in ("auto", CHOICES, "custom"):
        path.write_text(_filled(f"OCCUPIER_candidates={good}"))
        assert _sequence_source_note(read_control_file(str(path)), [], True) == "", good


@pytest.mark.parametrize("before, after", [(f"OCCUPIER_candidates={CHOICES}", "OCCUPIER_candidates=auto"),
                                           ("OCCUPIER_method=auto", f"OCCUPIER_candidates={CHOICES}"),
                                           ("OCCUPIER_method=auto", "OCCUPIER_candidates=auto"),
                                           ("OCCUPIER_candidates=custom", "OCCUPIER_candidates=manually"),
                                           ("OCCUPIER_method=manually", "OCCUPIER_candidates=custom"),
                                           ("OCCUPIER_candidates=dcount", "OCCUPIER_candidates=[dcount]")])
def test_a_wording_only_change_of_the_mode_does_not_reach_the_configurations(before, after):
    # red before (review N8): smart recalc counted it as a change that reaches the OCCUPIER FoBs
    from delfin import recalc_control
    keys = recalc_control.changed_keys(_filled(before), _filled(after))
    assert not [k for k in keys if k.startswith("OCCUPIER")], keys
    change = recalc_control.ControlChange(keys=keys)
    assert not change.reaches_occupier_fobs and not change.reaches_occupier_frequency_jobs


def test_a_real_change_of_the_mode_still_reaches_the_configurations():
    # pin (green before as well)
    from delfin import recalc_control
    for before, after in ((f"OCCUPIER_candidates={CHOICES}", "OCCUPIER_candidates=custom"),
                          ("OCCUPIER_candidates=dcount", "OCCUPIER_candidates=dcount_all"),
                          ("OCCUPIER_method=auto", "OCCUPIER_candidates=[custom]")):
        keys = recalc_control.changed_keys(_filled(before), _filled(after))
        assert "OCCUPIER_candidates" in keys and recalc_control.ControlChange(keys=keys).reaches_occupier_fobs
