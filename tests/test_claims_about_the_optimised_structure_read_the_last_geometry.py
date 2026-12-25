"""Claims about the optimised structure are checked against the LAST geometry.

An ORCA optimisation prints one ``CARTESIAN COORDINATES (ANGSTROEM)`` block
per cycle and the FIRST is the input geometry the run started from. Four
readers took the first block (claim_locator's distance check, nmr_spectrum
and the composition reader's ``lines[2:]`` slice), so a distance claim about
the optimised structure was checked against the start structure and answered
``mismatch``; a geometry list lost its first atom; a NMR parse stopped at
the first cycle's block.

Every fixture is hand-written ORCA-shaped text, not ORCA output
(``tests/fixtures`` licence rule: first line says SYNTHETIC).
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import claim_locator
from delfin.agent.claim_locator import verify_claim
from delfin.dashboard import run_results
from delfin.gibbs_profile.discover import _last_geometry_xyz
from delfin.nmr_spectrum import parse_nmr_orca

SYN = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"

# The input block: two atoms 0.80 A apart. The optimised block: 0.74 A.
_START = ("CARTESIAN COORDINATES (ANGSTROEM)\n"
          "---------------------------------\n"
          "  H      0.000000    0.000000    0.000000\n"
          "  H      0.800000    0.000000    0.000000\n"
          "\n")
_OPT = ("CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  H      0.000000    0.000000    0.000000\n"
        "  H      0.740000    0.000000    0.000000\n"
        "\n")

_OPT_OUT = (SYN
            + "****  GEOMETRY OPTIMIZATION CYCLE   1 ****\n" + _START
            + "****  GEOMETRY OPTIMIZATION CYCLE   2 ****\n" + _OPT
            + "****ORCA TERMINATED NORMALLY****\n")


def _folder(tmp_path: Path, text: str) -> Path:
    folder = tmp_path / "opt"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "opt.out").write_text(text, encoding="utf-8")
    return folder


# --- the real bug: a claim about the optimised structure --------------------

def test_a_distance_claim_about_the_optimised_structure_is_verified(
        tmp_path: Path) -> None:
    """H-H 0.74 A is the optimised separation: supported, not mismatch."""
    rec = verify_claim(0.740, "Angstrom", _folder(tmp_path, _OPT_OUT))
    assert rec.verdict == "verified"
    assert rec.quantity == "distance"
    assert rec.parsed_value == pytest.approx(0.740)


def test_a_distance_claim_equal_to_the_start_geometry_is_a_mismatch(
        tmp_path: Path) -> None:
    """0.80 A is the geometry the run started from, not the result."""
    rec = verify_claim(0.800, "Angstrom", _folder(tmp_path, _OPT_OUT))
    assert rec.verdict == "mismatch"
    assert rec.parsed_value == pytest.approx(0.740)


def test_the_verified_distance_cites_a_row_of_the_last_block(
        tmp_path: Path) -> None:
    """The reported line is where the optimised rows are in the output."""
    out = _folder(tmp_path, _OPT_OUT) / "opt.out"
    lines = out.read_text(encoding="utf-8").splitlines()
    rec = verify_claim(0.740, "Angstrom", _folder(tmp_path, _OPT_OUT))
    assert lines[rec.line - 1].split()[0] == "H"
    # the last block's rows sit after the second header, not the first
    assert rec.line > lines.index("CARTESIAN COORDINATES (ANGSTROEM)") + 1


def test_the_geometry_rows_read_are_the_last_blocks(tmp_path: Path) -> None:
    """claim_locator's row reader returns the last block, with line numbers."""
    out = _folder(tmp_path, _OPT_OUT) / "opt.out"
    rows = claim_locator._geometry_rows(out)
    assert [r[0] for r in rows] == ["H", "H"]
    assert rows[1][1] == pytest.approx(0.740)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[rows[1][4] - 1].strip().startswith("H")


# --- a SINGLE block is still read (control: passes on main too) -------------


def test_one_block_is_still_read(tmp_path: Path) -> None:
    """Control: an output with one geometry block answers the same."""
    rec = verify_claim(0.740, "Angstrom", _folder(tmp_path, SYN + _OPT))
    assert rec.verdict == "verified"
    assert rec.parsed_value == pytest.approx(0.740)


# --- the bohr copy of the final geometry is never an Angstrom candidate ----


def test_bohr_block_rows_are_never_angstrom_candidates(tmp_path: Path) -> None:
    """The (A.U.) copy of the final geometry prints rows that would parse
    as atoms; the block ends at its dashes, so its separation is never
    offered as an Angstrom candidate: a claim equal to the bohr
    separation stays a mismatch. (Carried from arm a1's matrix, which
    first pinned it; the owner's scan ends at the dashes.)"""
    text = (SYN + _START + "\n"
            + "CARTESIAN COORDINATES (A.U.)\n"
            + "---------------------------------\n"
            + "  H      0.000000    0.000000   -0.756300\n"
            + "  H      0.756300    0.000000   -0.756300\n"
            + "---------------------------------\n\n"
            + "CARTESIAN COORDINATES (ANGSTROEM)\n"
            + "---------------------------------\n"
            + "  H      0.000000    0.000000    0.000000\n"
            + "  H      0.740000    0.000000    0.000000\n\n")
    rec = verify_claim(1.5126, "Angstrom", _folder(tmp_path, text))
    assert rec.verdict == "mismatch", rec.to_dict()


# --- the composition reader lost the first atom ----------------------------

def test_composition_of_a_block_without_a_dashes_row_counts_every_atom():
    """The composition reader read ``lines[2:]`` of the block, so the first
    atom row was dropped whenever no dashes row followed the header (the
    layout ``orca_text.orca_output`` writes and real outputs use)."""
    from delfin.agent.energy_profile import composition

    # no dashes row between the header and the atom rows
    text = (SYN + "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "  O      0.000000    0.000000    0.117300\n"
            "  H      0.000000    0.757200   -0.469200\n"
            "  H      0.000000   -0.757200   -0.469200\n")
    counts = composition(text)
    assert counts is not None
    assert counts["O"] == 1 and counts["H"] == 2


def test_composition_reads_the_last_block(tmp_path: Path) -> None:
    """A geometry that changed species (a decomposition) reports the last."""
    from delfin.agent.energy_profile import composition

    text = (SYN + "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "---------------------------------\n"
            "  O      0.000000    0.000000    0.117300\n"
            "  H      0.000000    0.757200   -0.469200\n"
            "  H      0.000000   -0.757200   -0.469200\n\n"
            "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "---------------------------------\n"
            "  O      0.000000    0.000000    0.000000\n"
            "  O      1.200000    0.000000    0.000000\n\n")
    counts = composition(text)
    assert counts == {"O": 2}


# --- the NMR parser read the FIRST block ------------------------------------

def _nmr_output(first_xyz: float) -> str:
    return (SYN
            + "CARTESIAN COORDINATES (ANGSTROEM)\n"
              "---------------------------------\n"
            "  H      0.000000    0.000000    0.000000\n"
            f"  H      {first_xyz:.6f}    0.000000    0.000000\n\n"
            + "CHEMICAL SHIELDING SUMMARY (ppm)\n"
              "--------------------------------\n"
              "  Nucleus  Element    Isotropic     Anisotropy\n"
              "  -------  -------  ------------   ------------\n"
              "      0       H           31.0          1.0\n"
              "      1       H           29.0          1.0\n\n"
            + "CARTESIAN COORDINATES (ANGSTROEM)\n"
              "---------------------------------\n"
            "  H      0.000000    0.000000    0.000000\n"
            "  H      0.740000    0.000000    0.000000\n\n")


def test_nmr_coordinates_are_the_last_block(tmp_path: Path) -> None:
    """The shieldings belong to the geometry NMR was computed on, the last."""
    out = tmp_path / "nmr.out"
    out.write_text(_nmr_output(0.80), encoding="utf-8")
    result = parse_nmr_orca(out)
    assert len(result.atoms) == 2
    assert result.atoms[1].x == pytest.approx(0.740)


# --- the geometry list keeps its first atom ---------------------------------

def test_the_gibbs_profile_geometry_keeps_every_atom(tmp_path: Path) -> None:
    """A block without a dashes row kept only the atoms after the first."""
    text = (SYN + "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "  H      0.000000    0.000000    0.000000\n"
            "  H      0.740000    0.000000    0.000000\n\n")
    out = tmp_path / "opt.out"
    out.write_text(text, encoding="utf-8")
    xyz = _last_geometry_xyz(out, text)
    lines = xyz.splitlines()
    assert lines[0] == "2"
    assert len(lines) == 4


# --- the beside-xyz reader: one place ---------------------------------------

def test_the_beside_xyz_is_read_through_the_owner(tmp_path: Path) -> None:
    """run_results and the Fukui helper hand the beside-xyz on as text."""
    from delfin.cli_fukui import _extract_optimized_xyz
    from delfin.orca_read import _beside_xyz_text

    folder = tmp_path / "run"
    folder.mkdir()
    out = folder / "run.out"
    out.write_text(SYN + _OPT + "****ORCA TERMINATED NORMALLY****\n",
                   encoding="utf-8")
    xyz = "2\ncomment\nH 0 0 0\nH 0.74 0 0\n"
    (folder / "run.xyz").write_text(xyz, encoding="utf-8")

    assert _beside_xyz_text(out) == xyz
    assert _extract_optimized_xyz(out) == xyz
    said = run_results.what_a_run_says(folder)
    assert said["xyz"] == xyz


def test_a_run_without_a_beside_xyz_answers_none_everywhere(tmp_path: Path) -> None:
    """Missing file: None from every caller, on both sides of the move."""
    from delfin.cli_fukui import _extract_optimized_xyz
    from delfin.orca_read import _beside_xyz_text

    folder = tmp_path / "sp"
    folder.mkdir()
    out = folder / "sp.out"
    out.write_text(SYN + "FINAL SINGLE POINT ENERGY  -1.0\n", encoding="utf-8")
    assert _beside_xyz_text(out) is None
    assert _extract_optimized_xyz(out) is None
    assert run_results._geometry_beside(out) is None


def test_an_empty_beside_xyz_is_text_to_the_owner_and_none_to_the_run_record(
        tmp_path: Path) -> None:
    """The owner hands an empty file on as ``""``; the run record keeps its
    rule that an empty xyz is no geometry (as it did before the move)."""
    from delfin.orca_read import _beside_xyz_text

    folder = tmp_path / "empty"
    folder.mkdir()
    out = folder / "empty.out"
    out.write_text(SYN + _OPT, encoding="utf-8")
    (folder / "empty.xyz").write_text("  \n", encoding="utf-8")
    assert _beside_xyz_text(out) == "  \n"
    assert run_results._geometry_beside(out) is None


def test_the_beside_xyz_is_parsed_when_it_is_there(tmp_path: Path) -> None:
    """`_final_geometry_text` reads the xyz rows it finds and answers None
    when the file is missing -- the two branches of its guard."""
    from delfin.orca_read import _final_geometry_text

    folder = tmp_path / "opt"
    folder.mkdir()
    out = folder / "opt.out"
    out.write_text(SYN + _OPT, encoding="utf-8")
    (folder / "opt.xyz").write_text(
        "2\nCoordinates from ORCA-job opt\nH 0 0 0\nH 0.74 0 0\n",
        encoding="utf-8")

    atoms = _final_geometry_text(out)
    assert atoms == [("H", 0.0, 0.0, 0.0), ("H", 0.74, 0.0, 0.0)]

    other = folder / "missing.out"
    other.write_text(SYN + _OPT, encoding="utf-8")
    assert _final_geometry_text(other) is None
