"""The CONTROL validator accepts what its help and its messages promise, and no more.

Six places where the validator's word and its behaviour parted:

* PAL is documented as a positive core count, but any integer passed --
  a negative PAL went verbatim into ``%pal nprocs -4``.  PAL=0 stays
  accepted (only the delfin CLI run replaces a falsy PAL, via
  delfin/cluster_utils.py auto_configure_resources, and only when it
  detects available CPUs) and is logged once per process.
* ri_jkx kept a second candidate built with the old pattern
  ``r"[-_\\s]"``, which in a raw string strips the LETTER s.  Words that
  are no RI keyword (sri, rijks, RIs) passed and were written verbatim
  into the ORCA '!' line, where ORCA 6.1.1 stops on them.
* properties_of_interest and reorganisation_energy say "both" in their
  help and in their error message, and refused it.
* The PRESET help promised GOAT on the best 3 and three spin states for
  STANDARD; FUNNEL_PRESETS sets global_optimizer=none and
  MANTA_MULTIPLICITIES=auto.
* The MANTA_OPT=none advisory claimed a hand-over to GOAT whenever
  MANTA_REFINE was not none, but MANTA refines nothing while
  MANTA_REFINE_TOPK is 0 (its default; delfin/workflows/pipeline.py reads
  refine_topk), so PRESET=FAST warned about a GOAT run that never happens.
"""
from __future__ import annotations

import logging

import pytest

from delfin.common import control_validator as cv
from delfin.common.control_allowed_values import ALLOWED_BY_KEY

BASE = {"charge": "0", "method": "classic", "PAL": "8"}


# --- PAL -----------------------------------------------------------------------

@pytest.mark.parametrize("pal", ["-1", "-32"])
def test_a_negative_pal_is_refused(pal):
    with pytest.raises(ValueError, match="PAL"):
        cv.validate_control_config({**BASE, "PAL": pal})


def test_pal_zero_is_still_accepted_and_logged_once(caplog):
    cv._warn_pal_zero_once.cache_clear()
    with caplog.at_level(logging.WARNING, logger=cv.logger.name):
        validated = cv.validate_control_config({**BASE, "PAL": "0"})
        cv.validate_control_config({**BASE, "PAL": "0"})
    assert validated["PAL"] == 0
    notes = [r.getMessage() for r in caplog.records if "PAL=0" in r.getMessage()]
    assert len(notes) == 1
    # it says where 0 is replaced, and that it is not replaced elsewhere
    assert "only when it detects available CPUs" in notes[0]
    assert "otherwise PAL stays 0" in notes[0]


def test_a_positive_pal_is_read_as_before():
    assert cv.validate_control_config({**BASE, "PAL": "12"})["PAL"] == 12


# --- ri_jkx ------------------------------------------------------------------------

@pytest.mark.parametrize("spelling", ["sri", "RIs", "rijks", "sRIJCOSX", "nosri"])
def test_ri_jkx_does_not_read_a_stray_s_away(spelling):
    with pytest.raises(ValueError):
        cv._as_ri_jkx(spelling)


@pytest.mark.parametrize("spelling", ["rijcosx", "RIJCOSX", "RI-JK", "Split-RI-J",
                                      "nosfitting", "NoSplitRIJ", "ri", "RIJK"])
def test_ri_jkx_keywords_are_still_read(spelling):
    assert cv._as_ri_jkx(spelling) == spelling


# --- "both" -----------------------------------------------------------------------

@pytest.mark.parametrize("raw", ["both", "BOTH", "Both"])
def test_properties_of_interest_both_means_ip_and_ea(raw):
    assert cv._as_properties_of_interest(raw) == ["IP", "EA"]


@pytest.mark.parametrize("raw", ["both", "BOTH"])
def test_reorganisation_energy_both_means_lambda_p_and_m(raw):
    assert cv._as_reorganisation_energy(raw) == ["LAMBDA_P", "LAMBDA_M"]


def test_both_reaches_the_validated_configuration():
    validated = cv.validate_control_config({**BASE, "properties_of_interest": "both"})
    assert validated["properties_of_interest"] == ["IP", "EA"]


def test_properties_of_interest_still_refuses_other_words():
    with pytest.raises(ValueError):
        cv._as_properties_of_interest("S1")


def test_the_allowed_value_table_names_ip_and_ea():
    text = ALLOWED_BY_KEY["properties_of_interest"]
    assert "IP" in text and "EA" in text and "S0" not in text


# --- PRESET help ---------------------------------------------------------------------

def _preset_help() -> str:
    return next(s.help for s in cv.CONTROL_FIELD_SPECS if s.name == "PRESET")


def test_the_preset_help_does_not_promise_goat_the_preset_switches_off():
    assert cv.FUNNEL_PRESETS["STANDARD"]["global_optimizer"] == "none"
    text = _preset_help()
    assert "GOAT on the best" not in text
    assert "no GOAT" in text


def test_the_preset_help_does_not_promise_spin_states_the_preset_does_not_try():
    assert cv.FUNNEL_PRESETS["STANDARD"]["MANTA_MULTIPLICITIES"] == "auto"
    assert "3 spin states" not in _preset_help()


# --- MANTA_OPT=none advisory -----------------------------------------------------------

def _notes(**manta):
    return cv._manta_funnel_notes(cv.validate_control_config({**BASE, **manta}))


def test_fast_preset_does_not_warn_about_a_refinement_that_does_not_run():
    assert not any("unoptimised builder geometries" in n
                   for n in _notes(PRESET="FAST"))


def test_no_opt_with_a_real_refinement_still_warns():
    notes = _notes(MANTA_SCREEN="gfn2", MANTA_OPT="none",
                   MANTA_REFINE="goat", MANTA_REFINE_TOPK="3")
    assert any("unoptimised builder geometries" in n for n in notes)
