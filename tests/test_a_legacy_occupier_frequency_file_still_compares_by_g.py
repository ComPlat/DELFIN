"""A CONTROL file that asked for OCCUPIER frequencies the old way still gets them.

Before OCCUPIER_compare (14.08.2026) a file said frequency_calculation_OCCUPIER
=yes to have the candidate configurations compared by Gibbs free energy. The
validator derives OCCUPIER_compare=G from that line, but read_control_file then
filled every key the file did not name with the template default, and the
template says OCCUPIER_compare=FSPE. resolve_occupier_compare saw an explicit
FSPE, the candidates ran without FREQ, the spin state was chosen by electronic
energy, and the run warned that two keys disagreed that the user had never
set against each other.

The derived value is the file's own setting in the older spelling, so it is
recorded like a GUPPY_* alias fill and counts as set by the user.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pytest

from delfin import define
from delfin.common.control_validator import resolve_occupier_compare
from delfin.config import (
    OCCUPIER_parser,
    _load_template_defaults,
    read_control_file,
    set_control_value,
)

#: The template shipped on 26.06.2026: frequency_calculation_OCCUPIER, no
#: OCCUPIER_compare -- what an archived CONTROL file of that time looks like.
OLD = Path(__file__).parent / "fixtures" / "control_templates" / "2026-06-26_419afe2e.txt"
CHOICES = (("method", "classic"), ("charge", "0"), ("solvent", "water"))


def _old_file(legacy: str | None, compare: str | None = None) -> str:
    text = OLD.read_text(encoding="utf-8")
    assert "frequency_calculation_OCCUPIER=" in text and "OCCUPIER_compare" not in text
    for key, value in CHOICES:
        text = set_control_value(text, key, value)
    line = next(l for l in text.splitlines() if l.startswith("frequency_calculation_OCCUPIER="))
    new = "" if legacy is None else f"frequency_calculation_OCCUPIER={legacy}"
    if compare is not None:
        new = (new + "\n" if new else "") + f"OCCUPIER_compare={compare}"
    return text.replace(line + "\n", new + "\n" if new else "", 1)


def _write(tmp_path, text: str) -> str:
    path = tmp_path / "CONTROL.txt"
    path.write_text(text, encoding="utf-8")
    return str(path)


def _disagree(caplog) -> list[str]:
    return [r.getMessage() for r in caplog.records
            if r.levelno >= logging.WARNING and "disagree" in r.getMessage()]


# --------------------------------------------------------------------------
# the old key alone
# --------------------------------------------------------------------------

@pytest.mark.parametrize("legacy", ["yes", "true", "1", "on", "YES"])
def test_the_old_yes_reaches_the_run_as_g(tmp_path, legacy):
    config = read_control_file(_write(tmp_path, _old_file(legacy)))

    assert config["OCCUPIER_compare"] == "G"
    assert resolve_occupier_compare(config) == "G"


def test_the_occupier_parser_reads_it_the_same_way(tmp_path):
    config = OCCUPIER_parser(_write(tmp_path, _old_file("yes")))

    assert config["OCCUPIER_compare"] == "G"
    assert resolve_occupier_compare(config) == "G"


def test_the_candidates_get_their_frequency_run(tmp_path):
    """G exists only after a frequency calculation: the FoB input carries FREQ."""
    from delfin.occupier import read_and_modify_file_OCCUPIER

    config = read_control_file(_write(tmp_path, _old_file("yes")))
    stage = tmp_path / "initial_OCCUPIER"
    stage.mkdir()
    (stage / "input0.xyz").write_text(
        "4\n\nN 0.0 0.0 0.0\nH 0.0 0.94 0.0\nH 0.81 -0.47 0.0\nH -0.81 -0.47 0.0\n")
    config = {**config, "functional": "PBE0", "main_basisset": "def2-SVP",
              "PAL": 4, "maxcore": 1000}

    read_and_modify_file_OCCUPIER(0, "input1.inp", 0, 1, "water", [], None, "def2-SVP",
                                  config, "", work_dir=stage)

    bang = [l for l in (stage / "input1.inp").read_text().splitlines() if l.startswith("!")]
    assert bang and any("FREQ" in l.split() for l in bang), bang


def test_no_disagreement_is_reported_when_only_the_old_key_is_set(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        config = read_control_file(_write(tmp_path, _old_file("yes")))
        resolve_occupier_compare(config)

    assert _disagree(caplog) == []


def test_the_old_no_stays_fspe(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        config = read_control_file(_write(tmp_path, _old_file("no")))
        assert resolve_occupier_compare(config) == "FSPE"

    assert config["OCCUPIER_compare"] == "FSPE"
    assert _disagree(caplog) == []


def test_a_file_with_neither_key_is_fspe_as_before(tmp_path):
    config = read_control_file(_write(tmp_path, _old_file(None)))

    assert config["OCCUPIER_compare"] == "FSPE"
    assert resolve_occupier_compare(config) == "FSPE"
    assert "OCCUPIER_compare" not in (config.get("_alias_fills") or {})


# --------------------------------------------------------------------------
# both keys: the new one wins, and says so when they differ
# --------------------------------------------------------------------------

def test_an_explicit_fspe_beside_the_old_yes_keeps_fspe_and_warns(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        config = read_control_file(_write(tmp_path, _old_file("yes", compare="FSPE")))
        assert resolve_occupier_compare(config) == "FSPE"

    assert config["OCCUPIER_compare"] == "FSPE"
    assert "OCCUPIER_compare" not in (config.get("_alias_fills") or {})
    assert _disagree(caplog), "the contradiction must be reported"


def test_an_explicit_g_beside_the_old_yes_agrees_quietly(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        config = read_control_file(_write(tmp_path, _old_file("yes", compare="G")))
        assert resolve_occupier_compare(config) == "G"

    assert _disagree(caplog) == []


# --------------------------------------------------------------------------
# the template and a file written from it
# --------------------------------------------------------------------------

def test_the_template_still_ships_fspe_and_not_the_old_key():
    for text in (define.TEMPLATE, define.NEW_TEMPLATE, define.OLD_TEMPLATE):
        lines = text.splitlines()
        assert [l for l in lines if l.startswith("OCCUPIER_compare")] == ["OCCUPIER_compare=FSPE"]
        assert not [l for l in lines if l.startswith("frequency_calculation_OCCUPIER")]
    defaults = _load_template_defaults()
    assert defaults["OCCUPIER_compare"] == "FSPE"
    assert "_alias_fills" not in defaults


def test_a_file_written_from_the_template_reads_fspe_with_nothing_derived(tmp_path):
    text = define.TEMPLATE
    for key, value in CHOICES + (("smiles_converter", "QUICK"),):
        text = set_control_value(text, key, value)
    config = read_control_file(_write(tmp_path, text))

    assert config["OCCUPIER_compare"] == "FSPE"
    assert "_alias_fills" not in config


# --------------------------------------------------------------------------
# smart recalc reads the old key the same way
# --------------------------------------------------------------------------

def test_recalc_sees_a_switch_from_the_old_yes_to_an_explicit_fspe():
    """Same frequency_calculation_OCCUPIER line, but the comparison goes from G
    to FSPE: the OCCUPIER inputs lose FREQ, so the edit must be seen."""
    from delfin.recalc_control import changed_keys

    assert "OCCUPIER_compare" in changed_keys(_old_file("yes"), _old_file("yes", compare="FSPE"))


def test_recalc_sees_no_change_when_the_old_yes_is_spelled_the_new_way():
    from delfin.recalc_control import changed_keys

    assert "OCCUPIER_compare" not in changed_keys(_old_file("yes"), _old_file("yes", compare="G"))
    assert "OCCUPIER_compare" not in changed_keys(_old_file("no"), _old_file("no", compare="FSPE"))
