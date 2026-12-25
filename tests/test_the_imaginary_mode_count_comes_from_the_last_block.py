"""Imaginary modes come from the LAST frequency block, in every reader.

An ORCA output that runs a frequency job twice ($new_job, a Smart-Recalc
that repeats Freq) prints one ``VIBRATIONAL FREQUENCIES`` block per pass.
Reading the whole output, or its first block, counts a TS's single mode
once per pass and turns a first-order saddle into a second-order one.
``delfin/agent/energy_profile.py:135 last_frequency_block`` is the one
owner of "the last block"; these tests pin the three product readers that
used to bypass it:

* ``delfin.imag.collect_imaginary_modes`` -> its registered text reader
  ``_collect_imaginary_modes_text`` (called by ``delfin/orca_read.py:347``
  for ``Quantity.IMAGINARY_MODES``; reached by the agent tool
  ``orca_read`` and the benchmark verifiers);
* ``delfin.api.extract_imaginary_frequencies`` (MCP tool and the
  dashboard run results);
* ``delfin.api.extract_vibrational_modes`` (MCP tool).

Every fixture below is hand-written synthetic ORCA-format text (the
first line carries the synthetic marker the licence guard requires).
"""
from __future__ import annotations

import json

import pytest

from delfin import api, imag, orca_read
from delfin.ops_server import server as ops_server

SYNTHETIC = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output"

#: Two frequency blocks in one output: the earlier pass (a mid-optimisation
#: trace with two spurious modes from an imperfect geometry) and the final
#: pass (a clean first-order saddle, exactly one imaginary mode at -450.7).
TWO_BLOCKS = SYNTHETIC + """
|  1> ! PBE0 def2-SVP OptTS Freq
------------------------
VIBRATIONAL FREQUENCIES
------------------------
   0:    -812.00 cm**-1  ***imaginary mode***
   1:    -120.00 cm**-1  ***imaginary mode***
   2:      45.00 cm**-1

NORMAL MODES
------------

***********************HURRAY********************
***        THE OPTIMIZATION HAS CONVERGED     ***
*************************************************

$new_job
! PBE0 def2-SVP Freq
------------------------
VIBRATIONAL FREQUENCIES
------------------------
   0:    -450.70 cm**-1  ***imaginary mode***
   1:      80.00 cm**-1
   2:     250.50 cm**-1

NORMAL MODES
------------

****ORCA TERMINATED NORMALLY****
"""

#: One Opt+Freq output: exactly one frequency block. The workflow result
#: must be the same before and after the change (control).
ONE_BLOCK = SYNTHETIC + """
|  1> ! PBE0 def2-SVP Opt Freq
------------------------
VIBRATIONAL FREQUENCIES
------------------------
   0:    -450.70 cm**-1  ***imaginary mode***
   1:      80.00 cm**-1
   2:     250.50 cm**-1

NORMAL MODES
------------

IR SPECTRUM
-----------
Mode    freq       eps       Int      T**2          TX         TY         TZ
   1:    80.00    0.0100      4.2    0.0012        ...
   2:   250.50    0.0345     12.3    0.0023        ...

The first frequency considered is 0
****ORCA TERMINATED NORMALLY****
"""


def _folder(tmp_path, name, text):
    d = tmp_path / name
    d.mkdir(parents=True, exist_ok=True)
    out = d / f"{name}.out"
    out.write_text(text, encoding="utf-8")
    return d, out


# --------------------------------------------------------- imag (orca_read)


def test_collect_imaginary_modes_counts_the_last_block_only(tmp_path):
    """The orca_read IMAGINARY_MODES text reader reads the last block."""
    _, out = _folder(tmp_path, "ts", TWO_BLOCKS)
    assert imag.collect_imaginary_modes(str(out)) == [(0, -450.7)]


def test_orca_read_reports_the_last_block_modes(tmp_path):
    """The live path: orca_read.read(..., IMAGINARY_MODES) delegates to the
    text reader and answers the last block's single mode."""
    d, _ = _folder(tmp_path, "ts", TWO_BLOCKS)
    reading = orca_read.read(str(d), "ts", orca_read.Quantity.IMAGINARY_MODES)
    assert reading.value == [(0, -450.7)]
    assert reading.source == "text"


def test_a_single_block_output_is_unchanged(tmp_path):
    """Control: a single Opt+Freq output answers what it answered before."""
    _, out = _folder(tmp_path, "sp", ONE_BLOCK)
    assert imag.collect_imaginary_modes(str(out)) == [(0, -450.7)]


def test_output_without_a_frequency_header_keeps_the_old_scan(tmp_path):
    """A fragment carrying only an imaginary-mode line (no header) still
    answers from the line; the header is not required."""
    p = tmp_path / "frag.out"
    p.write_text(SYNTHETIC + "\n  4:  -31.50 cm**-1  ***imaginary mode***\n",
                 encoding="utf-8")
    assert imag.collect_imaginary_modes(str(p)) == [(4, -31.5)]


# --------------------------------------------- api.extract_imaginary_frequencies


def test_imaginary_frequencies_read_the_last_block_only(tmp_path):
    """Two blocks: one mode in the last one, a TS, not a 2nd-order saddle."""
    d, _ = _folder(tmp_path, "ts", TWO_BLOCKS)
    res = api.extract_imaginary_frequencies(str(d))
    assert res.n_imag == 1
    assert res.is_ts is True
    assert res.is_minimum is False
    assert res.most_negative == pytest.approx(-450.7)


def test_imaginary_frequencies_line_is_the_last_block_line(tmp_path):
    """The cited line number points into the LAST block, not the first."""
    d, out = _folder(tmp_path, "ts", TWO_BLOCKS)
    res = api.extract_imaginary_frequencies(str(d))
    lines = out.read_text(encoding="utf-8").splitlines()
    assert "-450.70 cm**-1" in lines[res.most_negative_line - 1]


def test_imaginary_frequencies_single_block_is_unchanged(tmp_path):
    d, _ = _folder(tmp_path, "sp", ONE_BLOCK)
    res = api.extract_imaginary_frequencies(str(d))
    assert res.n_imag == 1 and res.is_ts is True
    assert res.most_negative == pytest.approx(-450.7)


def test_imaginary_frequencies_fallback_without_marker_is_last_block_only(tmp_path):
    """The deliberate fallback (a negative line without the marker) is
    still limited to the last block."""
    text = SYNTHETIC + """
------------------------
VIBRATIONAL FREQUENCIES
------------------------
   0:    -812.00 cm**-1
   1:    -120.00 cm**-1
NORMAL MODES
------------
$new_job
------------------------
VIBRATIONAL FREQUENCIES
------------------------
   0:    -450.70 cm**-1
   1:      80.00 cm**-1
NORMAL MODES
------------
"""
    d, _ = _folder(tmp_path, "nomark", text)
    res = api.extract_imaginary_frequencies(str(d))
    assert res.n_imag == 1
    assert res.most_negative == pytest.approx(-450.7)


# ------------------------------------------------- api.extract_vibrational_modes


def test_vibrational_modes_read_the_last_block_only(tmp_path):
    """Old code split at the FIRST block and reported its -812 MHz."""
    d, _ = _folder(tmp_path, "ts", TWO_BLOCKS)
    res = api.extract_vibrational_modes(str(d))
    assert res.error is None
    freqs = sorted(round(m.frequency_cm, 2) for m in res.modes)
    assert freqs == [-450.7, 80.0, 250.5]
    assert res.n_modes == 3
    assert res.n_imag == 1
    assert res.n_real == 2


def test_vibrational_modes_single_block_is_unchanged(tmp_path):
    d, _ = _folder(tmp_path, "sp", ONE_BLOCK)
    res = api.extract_vibrational_modes(str(d))
    assert res.error is None
    assert res.n_modes == 3 and res.n_imag == 1
    by_idx = {m.mode_index: m for m in res.modes}
    assert by_idx[2].ir_intensity == pytest.approx(12.3)


# --------------------------------------------------- the MCP tool entry points


def test_mcp_tools_report_the_last_block(tmp_path):
    """The real product entry point the agent calls: ops_server tools."""
    d, _ = _folder(tmp_path, "ts", TWO_BLOCKS)
    imag_data = json.loads(
        ops_server.tool_extract_imaginary_frequencies(str(d)))
    assert imag_data["n_imag"] == 1 and imag_data["is_ts"] is True
    vib_data = json.loads(
        ops_server.tool_extract_vibrational_modes(str(d)))
    assert vib_data["n_modes"] == 3 and vib_data["n_imag"] == 1
