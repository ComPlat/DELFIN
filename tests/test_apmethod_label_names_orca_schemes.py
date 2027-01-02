"""The CONTROL help names ORCA's APMethod schemes as ORCA numbers them.

ORCA manual 7.0 (section 5.28.1, "%scf BrokenSym NA,NB APMethod 3  # 1 = Noodleman
# 2 = Ruiz  # 3 = Yamaguchi"): value 2 is Ruiz, value 3 is Yamaguchi, and the
default APMethod 0 is a plain broken-symmetry calculation without projection.
The allowed-values text and the validator help called 2 "Yamaguchi/Ruiz-style",
and neither mentioned 3, although the validator accepts it. A user who wanted
Yamaguchi's scheme therefore kept the default 2 (Ruiz), whose alpha for
BS(M,N) with M != N puts the energy between E_BS and E_HS.

The report module already names the schemes correctly (AP_SCHEMES); the help
texts must agree with it.
"""
from __future__ import annotations

import pytest

from delfin.common import control_validator as cv
from delfin.common.control_allowed_values import ALLOWED_BY_KEY
from delfin.reporting.occupier_reports import AP_SCHEMES

KEY = "approximate_spin_projection_APMethod"
BASE = {"charge": "0", "method": "classic", "PAL": "8"}


def _help_text() -> str:
    spec = next(f for f in cv.CONTROL_FIELD_SPECS if f.name == KEY)
    return spec.help


@pytest.mark.parametrize("text", [ALLOWED_BY_KEY[KEY], None])
def test_every_scheme_is_named_with_its_orca_number(text):
    text = _help_text() if text is None else text
    for number, name in AP_SCHEMES.items():
        assert f"{number} ({name})" in text, (number, name, text)


@pytest.mark.parametrize("text", [ALLOWED_BY_KEY[KEY], None])
def test_no_text_calls_value_2_yamaguchi(text):
    text = _help_text() if text is None else text
    assert "Yamaguchi/Ruiz" not in text
    assert "Noodlemann" not in text


@pytest.mark.parametrize("value,expected", [("1", 1), ("2", 2), ("3", 3), ("none", None), ("0", None)])
def test_the_values_the_help_names_are_the_values_the_validator_reads(value, expected):
    assert cv.validate_control_config({**BASE, KEY: value})[KEY] == expected


def test_a_value_outside_the_schemes_is_refused_with_the_right_message():
    with pytest.raises(ValueError, match="1, 2, 3, or none"):
        cv.validate_control_config({**BASE, KEY: "4"})
    with pytest.raises(ValueError, match="1, 2, 3, or none"):
        cv.validate_control_config({**BASE, KEY: "yamaguchi"})


def test_the_default_is_unchanged():
    # this PR only corrects labels; the default stays 2 until the reference
    # measurement (OCCUPIER projection study) and the user decide otherwise
    assert cv.validate_control_config(dict(BASE))[KEY] == 2
