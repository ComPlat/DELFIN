"""An NMR result keeps the TMS reference it was parsed with.

`parse_nmr_orca(path, tms_ref=...)` builds ``NMRShielding`` objects whose
``chemical_shift`` is ``delta = sigma_ref - sigma_iso`` (the usual
referencing against the TMS proton shielding; see ORCA manual 6.1.1
section 5.21.1 "NMR Chemical Shifts" for the shielding definition and the
``CHEMICAL SHIELDING SUMMARY`` table this parser reads). The reference is a
property of the parse, not of the process: a second parse with another
``tms_ref`` used to overwrite the module global ``TMS_SHIELDING_1H`` and
``chemical_shift`` read that global at access time, so every ``NMRShielding``
already handed to a caller silently changed its shift.

The fixture is a hand-written ORCA-6.1.1-format excerpt, marked SYNTHETIC on
its first line (LICENSE_GUARD.md rule family 2: ORCA output may not be
committed). Its two 1H shieldings and the 17O shielding are the values a real
PBE0/def2-SVP ORCA 6.1.1 NMR run on water printed on 2026-12-27:
O 345.455, H 31.655, H 31.655 ppm.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.nmr_spectrum import parse_nmr_orca

_SYNTHETIC_OUT = """# SYNTHETIC test fixture written for DELFIN -- not ORCA output

CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.000000
  H      0.000000    0.757000    0.587000
  H      0.000000   -0.757000    0.587000

--------------------------------
CHEMICAL SHIELDING SUMMARY (ppm)
--------------------------------


  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       O          345.455         33.365 
      1       H           31.655         18.985 
      2       H           31.655         18.985 

ORCA TERMINATED NORMALLY
"""

_H_SHIELDING = 31.655


@pytest.fixture
def orca_out(tmp_path: Path) -> Path:
    path = tmp_path / "h2o_nmr.out"
    path.write_text(_SYNTHETIC_OUT, encoding="utf-8")
    return path


def test_a_later_parse_with_another_tms_reference_does_not_change_returned_shifts(orca_out):
    """Red on main: the first result's shifts follow the module global."""
    first = parse_nmr_orca(orca_out)
    before = [s.chemical_shift for s in first.h_shieldings]
    assert before == pytest.approx([31.4 - _H_SHIELDING] * 2, abs=1e-9)

    second = parse_nmr_orca(orca_out, tms_ref=25.0)
    assert [s.chemical_shift for s in second.h_shieldings] == pytest.approx(
        [25.0 - _H_SHIELDING] * 2, abs=1e-9
    )

    after = [s.chemical_shift for s in first.h_shieldings]
    assert after == pytest.approx(before, abs=1e-9), (
        "a later parse with another tms_ref rewrote the chemical shifts of "
        f"an NMRShielding already returned to the caller: {before} -> {after}"
    )


def test_the_nmr_report_cli_does_not_retroactively_change_a_parsed_result(
    orca_out, tmp_path, monkeypatch
):
    """The product caller `delfin_NMR --tms-ref` is the second parse.

    cli_nmr_report.main() calls parse_nmr_orca(..., tms_ref=args.tms_ref); a
    result parsed before that CLI run must keep its own reference.
    """
    from delfin import cli_nmr_report

    held = parse_nmr_orca(orca_out)
    before = [s.chemical_shift for s in held.h_shieldings]

    monkeypatch.setattr(
        "sys.argv",
        [
            "delfin_NMR", str(orca_out),
            "--tms-ref", "25.0",
            "--table",
            "--output", str(tmp_path / "nmr.png"),
            "--dpi", "40",
        ],
    )
    cli_nmr_report.main()

    assert [s.chemical_shift for s in held.h_shieldings] == pytest.approx(
        before, abs=1e-9
    ), (
        "`delfin_NMR --tms-ref 25.0` rewrote the shifts of an NMRShielding "
        "parsed earlier in the same process"
    )


def test_a_parse_uses_the_tms_reference_it_was_given(orca_out):
    """Control (green on main and on the branch): the reference passed in is used."""
    result = parse_nmr_orca(orca_out, tms_ref=25.0)
    assert [s.chemical_shift for s in result.h_shieldings] == pytest.approx(
        [25.0 - _H_SHIELDING] * 2, abs=1e-9
    )
    oxygen = [s for s in result.shieldings if s.element == "O"][0]
    assert oxygen.isotropic_ppm == pytest.approx(345.455)
