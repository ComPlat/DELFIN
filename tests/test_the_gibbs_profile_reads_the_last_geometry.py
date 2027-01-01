"""gibbs_profile reads the LAST ``CARTESIAN COORDINATES`` block.

An optimisation prints one block per cycle; the first is the input
geometry. ``_last_geometry_xyz`` took the first (``text.find`` and the
section index's default first occurrence), so a state's exported and
displayed geometry was the start structure, not the optimised one.
"""
from __future__ import annotations

from delfin.gibbs_profile.discover import _last_geometry_xyz
from delfin.tools.orca_out_index import orca_out_section


def _block(x: str) -> str:
    return ("---------------------------------\n"
            "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "---------------------------------\n"
            "  H      0.000000    0.000000    0.000000\n"
            f"  H      {x}    0.000000    0.000000\n\n")


def test_the_last_of_several_blocks_is_returned(tmp_path):
    text = ("O   R   C   A\n" + _block("1.000000") + "cycle 2\n"
            + _block("0.800000") + "cycle 3\n" + _block("0.741000")
            + "****ORCA TERMINATED NORMALLY****\n")
    out = tmp_path / "opt.out"
    out.write_text(text, encoding="utf-8")
    xyz = _last_geometry_xyz(out, text)
    lines = xyz.splitlines()
    assert lines[0] == "2"
    assert lines[3] == "H 0.74100000 0.00000000 0.00000000"


def test_one_block_is_still_read(tmp_path):
    text = "O   R   C   A\n" + _block("0.741000")
    out = tmp_path / "sp.out"
    out.write_text(text, encoding="utf-8")
    assert _last_geometry_xyz(out, text).splitlines()[3].startswith("H 0.741")


def test_the_section_index_counts_from_the_end(tmp_path):
    out = tmp_path / "e.out"
    out.write_text("FINAL SINGLE POINT ENERGY      -1.0\nx\n"
                   "FINAL SINGLE POINT ENERGY      -2.0\ny\n"
                   "FINAL SINGLE POINT ENERGY      -3.0\nz\n",
                   encoding="utf-8")
    assert "-3.0" in orca_out_section(out, "FINAL SINGLE POINT ENERGY", n=-1)[0]
    assert "-2.0" in orca_out_section(out, "FINAL SINGLE POINT ENERGY", n=-2)[0]
    assert "-1.0" in orca_out_section(out, "FINAL SINGLE POINT ENERGY")[0]
