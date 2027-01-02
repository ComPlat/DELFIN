"""Headerless xyz keeps all atoms through the SOLVATOR input copy.

Package a-chem-crest-termination, point B. RED on origin/main: main's
``_strip_xyz_header`` strips ``lines[2:]`` unconditionally, so a headerless
xyz (bare coordinates, no atom-count line) loses its first two atoms —
main answers 1 atom where 3 are expected. The control case (a headed xyz)
passes on both base and branch.
"""
from pathlib import Path

from delfin.xtb_crest import _strip_xyz_header


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_headerless_xyz_reaches_solvent_input_with_all_atoms(tmp_path):
    # 3 bare coordinate lines, no atom-count header: main drops 2 atoms
    src = _write(tmp_path / "headerless.xyz",
                 "O  0.0 0.0 0.0\nH  0.9 0.0 0.0\nH -0.9 0.0 0.0\n")
    dst = tmp_path / "XTB_SOLVATOR.inp"
    _strip_xyz_header(src, dst)
    atoms = [l for l in dst.read_text().splitlines() if l.strip()]
    assert len(atoms) == 3


def test_headed_xyz_is_stripped_control(tmp_path):
    """Control + refusal in one node. The headed xyz loses only the 2
    header lines (passes on main too); the headerless refusal in the same
    node is RED on main, which strips unconditionally and answers 1 atom."""
    src = _write(tmp_path / "headed.xyz",
                 "3\nwater\nO  0.0 0.0 0.0\nH  0.9 0.0 0.0\nH -0.9 0.0 0.0\n")
    dst = tmp_path / "XTB_SOLVATOR.inp"
    _strip_xyz_header(src, dst)
    atoms = [l for l in dst.read_text().splitlines() if l.strip()]
    assert len(atoms) == 3

    # refusal direction, same node: RED on main (main answers 1 atom)
    bare = _write(tmp_path / "bare.xyz",
                  "O  0.0 0.0 0.0\nH  0.9 0.0 0.0\nH -0.9 0.0 0.0\n")
    dst2 = tmp_path / "XTB_SOLVATOR_bare.inp"
    _strip_xyz_header(bare, dst2)
    bare_atoms = [l for l in dst2.read_text().splitlines() if l.strip()]
    assert len(bare_atoms) == 3, (
        "a headerless xyz must keep every atom"
    )
