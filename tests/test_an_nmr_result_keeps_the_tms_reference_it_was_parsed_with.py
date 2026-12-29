"""A parsed NMR result must keep the TMS reference it was parsed with.

``parse_nmr_orca(tms_ref=...)`` used to write its reference into the module
global ``TMS_SHIELDING_1H``, and ``NMRShielding.chemical_shift`` read that
global at ACCESS time. A second parse with a different reference therefore
retroactively changed the chemical shifts of every result a caller was
already holding — the numbers in an open report silently moved.

The fixture is a trimmed copy of the synthetic ORCA EPRNMR output in
tests/test_opi_orca_eprnmr.py (block layout of ORCA 5.21's
``CHEMICAL SHIELDING SUMMARY``; the H shielding 56.015 is that fixture's).
"""
from __future__ import annotations

import pytest

import delfin.nmr_spectrum as nmr_mod
from delfin.nmr_spectrum import parse_nmr_orca

_OUT = """\
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O    0.000000    0.000000    0.117300
  H    0.000000    0.755453   -0.469200
  H    0.000000   -0.755453   -0.469200

CHEMICAL SHIELDING SUMMARY (ppm)
--------------------------------
  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       O          334.125        110.616
      1       H           56.015         12.469
      2       H           47.337         27.101

ORCA TERMINATED NORMALLY
"""

SIGMA_H1 = 56.015


@pytest.fixture
def orca_out(tmp_path):
    path = tmp_path / "mol_eprnmr.out"
    path.write_text(_OUT, encoding="utf-8")
    return path


def test_a_second_parse_with_another_reference_does_not_move_the_first_result(orca_out):
    """The defect: result A's shift changed after an unrelated parse B."""
    result_a = parse_nmr_orca(orca_out)  # default reference 31.4
    first_reading = result_a.h_shieldings[0].chemical_shift
    assert first_reading == pytest.approx(31.4 - SIGMA_H1)

    parse_nmr_orca(orca_out, tms_ref=25.0)

    assert result_a.h_shieldings[0].chemical_shift == pytest.approx(31.4 - SIGMA_H1), (
        "a later parse with a different TMS reference retroactively changed "
        f"an already-returned result: {first_reading} -> "
        f"{result_a.h_shieldings[0].chemical_shift}"
    )


def test_parsing_does_not_write_the_module_reference(orca_out, monkeypatch):
    """The module default stays what it was; the reference lives on the result.

    The starting value is pinned (not just read) so the assertion cannot be
    satisfied by global state another test leaked into the module.
    """
    monkeypatch.setattr(nmr_mod, "TMS_SHIELDING_1H", 31.4)
    result = parse_nmr_orca(orca_out, tms_ref=25.0)
    assert nmr_mod.TMS_SHIELDING_1H == 31.4, (
        "parse_nmr_orca mutated the module global TMS_SHIELDING_1H; a "
        "result parsed later with the default silently uses this call's reference"
    )
    # the reference the result was parsed with is readable on the result
    assert result.h_shieldings[0].chemical_shift == pytest.approx(25.0 - SIGMA_H1)


def test_two_results_parsed_with_different_references_keep_their_own_shifts(orca_out):
    """Each result keeps its own reference — the point of the fix."""
    with_default = parse_nmr_orca(orca_out)
    with_custom = parse_nmr_orca(orca_out, tms_ref=25.0)

    assert with_default.h_shieldings[0].chemical_shift == pytest.approx(31.4 - SIGMA_H1)
    assert with_custom.h_shieldings[0].chemical_shift == pytest.approx(25.0 - SIGMA_H1)
    # and stable when read a second time, in either order
    assert with_custom.h_shieldings[0].chemical_shift == pytest.approx(25.0 - SIGMA_H1)
    assert with_default.h_shieldings[0].chemical_shift == pytest.approx(31.4 - SIGMA_H1)


def test_control_explicit_reference_applies_at_once(orca_out):
    """Control (green on main and on the branch): an explicit ref is honoured
    by the result it was passed to."""
    result = parse_nmr_orca(orca_out, tms_ref=40.0)
    assert result.h_shieldings[0].chemical_shift == pytest.approx(40.0 - SIGMA_H1)
