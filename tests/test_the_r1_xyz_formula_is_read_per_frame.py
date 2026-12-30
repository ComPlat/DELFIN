"""R1: the XYZ formula is per frame, not the sum of a trajectory.

r1.xyz_formula counted every ``<element> x y z`` line of the file with no
frame awareness, so a correct multi-frame XYZ (count line, comment line,
n atom lines, repeated) summed to k times the molecule's formula and
check() refused it with "no XYZ with formula ...". DELFIN itself writes
such files (trajectory movie exports), so the acceptance check failed the
product's own output. Driven through r1.check, the acceptance evaluator.
"""
from __future__ import annotations

from scripts.docs_measure import r1


def _xyz(frames: list[list[str]]) -> str:
    return "".join(f"{len(f)}\nframe\n" + "\n".join(f) + "\n" for f in frames)


_WATER = ["O 0 0 0", "H 0 0 1", "H 0 1 0"]
_WATER2 = ["O 0 0 0", "H 0 0 2", "H 0 2 0"]
_METHANE = ["C 0 0 0", "H 0 0 1", "H 0 1 0", "H 0 1 1", "H 1 0 0"]


def test_a_multi_frame_trajectory_of_one_molecule_keeps_its_formula(tmp_path):
    # Red: two H2O frames summed to {O: 2, H: 4} and the check failed.
    (tmp_path / "traj.xyz").write_text(_xyz([_WATER, _WATER2]), encoding="utf-8")
    ok, hit = r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O"})
    assert ok, hit


def test_a_cut_off_final_frame_does_not_undo_the_molecule(tmp_path):
    # Red: the killed job's partial frame added a stray O to the sum.
    (tmp_path / "cut.xyz").write_text(
        "3\nframe\n" + "\n".join(_WATER) + "\n3\nframe\nO 0 0 0\n", encoding="utf-8")
    ok, hit = r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O"})
    assert ok, hit


def test_frames_of_different_molecules_have_no_single_formula(tmp_path):
    # Green control: water + methane is an ensemble, not "the H2O result".
    (tmp_path / "mix.xyz").write_text(_xyz([_WATER, _METHANE]), encoding="utf-8")
    assert not r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O"})[0]


def test_a_single_frame_file_still_reads_its_formula(tmp_path):
    # Green control: the shape the shipped test and every dev-bank task uses.
    (tmp_path / "w.xyz").write_text("3\nwater\n" + "\n".join(_WATER) + "\n",
                                    encoding="utf-8")
    assert r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O"})[0]
    assert not r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O2"})[0]
