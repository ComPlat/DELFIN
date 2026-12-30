"""An inline ``--xyz`` text with an empty comment line is a valid XYZ.

The XYZ format is three record kinds per frame: a line holding the atom
count, a free comment line (which may be empty), then that many atom lines
(see ORCA manual 6.1.1 section 6.1 "Geometry Input", the ``* xyzfile``
format; the same record is what ``parse_xyz_frames`` in
delfin/dashboard/xyz_frames.py reads). ``_write_xyz_text_inputs`` dropped
every blank line before applying the header, so the empty comment line made
a legal single-frame text fail with "XYZ input text is incomplete" and a
legal two-frame text lose its comment and go one record short, writing a
corrupt <label>.xyz / start.txt — while the file twin _write_xyz_inputs
accepted the same content unchanged.

Driven through ``run_single_tadf_xtb`` (the function both ``run_cli`` and
the pipeline's tadf_xtb phase call), with the external stage runners
replaced, exactly as the sibling multiframe test does.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin import tadf_xtb
from delfin.tadf_xtb import WorkflowEntry, run_single_tadf_xtb

_EMPTY_COMMENT_SINGLE = "2\n\nC 0 0 0\nH 1 0 0\n"
_EMPTY_COMMENT_TWO_FRAMES = "2\n\nC 0 0 0\nH 1 0 0\n2\n\nC 0 0 1\nH 1 0 1\n"
_NAMED_COMMENT_SINGLE = "2\nwater\nC 0 0 0\nH 1 0 0\n"


def _fake_runners(monkeypatch):
    """Replace every external step with a no-op that writes its output file."""
    def _xtb4stda(geometry_xyz, wd, *, charge, multiplicity, cores):
        out = wd / "xtb4stda.out"
        out.write_text("", encoding="utf-8")
        (wd / "wfn.xtb").write_text("", encoding="utf-8")
        (wd / "screened_geometry.txt").write_text(
            geometry_xyz.read_text(encoding="utf-8"), encoding="utf-8"
        )
        return out

    def _excited(wd, *, method, triplet, energy_window, cores, use_bfw):
        out = wd / f"{method}_{'triplet' if triplet else 'singlet'}.out"
        out.write_text("", encoding="utf-8")
        return out, None

    monkeypatch.setattr(tadf_xtb, "_run_xtb4stda", _xtb4stda)
    monkeypatch.setattr(tadf_xtb, "_run_excited_method", _excited)


def _run(entry: WorkflowEntry, workdir: Path) -> None:
    run_single_tadf_xtb(
        entry,
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False,
    )


def test_inline_xyz_with_empty_comment_line_is_screened(tmp_path, monkeypatch):
    """Red on main: RuntimeError 'XYZ input text is incomplete'."""
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch)

    _run(WorkflowEntry(label="mol", xyz_text=_EMPTY_COMMENT_SINGLE), workdir)

    assert (workdir / "mol.xyz").read_text(encoding="utf-8") == _EMPTY_COMMENT_SINGLE
    assert (workdir / "start.txt").read_text(encoding="utf-8") == "C 0 0 0\nH 1 0 0\n"
    screened = (workdir / "screened_geometry.txt").read_text(encoding="utf-8")
    assert screened == _EMPTY_COMMENT_SINGLE, (
        f"the geometry handed to the screening stage is {screened!r}"
    )


def test_inline_multiframe_xyz_with_empty_comment_line_keeps_the_first_frame(
    tmp_path, monkeypatch
):
    """Red on main: the comment line was dropped and the frame cut one record short."""
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch)

    _run(WorkflowEntry(label="mol", xyz_text=_EMPTY_COMMENT_TWO_FRAMES), workdir)

    written = (workdir / "mol.xyz").read_text(encoding="utf-8")
    assert written == _EMPTY_COMMENT_SINGLE, (
        "the written frame must be header + empty comment + the 2 atoms of frame 1; "
        f"got {written!r}"
    )
    assert (workdir / "start.txt").read_text(encoding="utf-8") == "C 0 0 0\nH 1 0 0\n"
    screened = (workdir / "screened_geometry.txt").read_text(encoding="utf-8")
    assert screened == _EMPTY_COMMENT_SINGLE, (
        f"the first frame's atoms must reach the screening, got {screened!r}"
    )


def test_inline_xyz_with_empty_comment_matches_the_file_twin(tmp_path, monkeypatch):
    """The two input routes write the same files for the same content."""
    src = tmp_path / "in.xyz"
    src.write_text(_EMPTY_COMMENT_TWO_FRAMES, encoding="utf-8")

    from_text = tmp_path / "from_text"
    from_file = tmp_path / "from_file"
    from_text.mkdir()
    from_file.mkdir()
    _fake_runners(monkeypatch)
    _run(WorkflowEntry(label="mol", xyz_text=_EMPTY_COMMENT_TWO_FRAMES), from_text)
    _run(WorkflowEntry(label="mol", xyz_path=str(src)), from_file)

    for name in ("mol.xyz", "start.txt"):
        assert (from_text / name).read_text(encoding="utf-8") == (
            from_file / name
        ).read_text(encoding="utf-8"), f"the text and file routes disagree on {name}"


def test_inline_xyz_with_named_comment_line_is_unchanged(tmp_path, monkeypatch):
    """Control (green on main and on the branch): a normal comment still passes through."""
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch)

    _run(WorkflowEntry(label="mol", xyz_text=_NAMED_COMMENT_SINGLE), workdir)

    assert (workdir / "mol.xyz").read_text(encoding="utf-8") == _NAMED_COMMENT_SINGLE
    assert (workdir / "start.txt").read_text(encoding="utf-8") == "C 0 0 0\nH 1 0 0\n"


def test_an_inline_xyz_short_of_its_atom_count_still_raises(tmp_path, monkeypatch):
    """Control (green on both): the incomplete-text guard stays honest."""
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch)

    with pytest.raises(RuntimeError, match="XYZ input text is incomplete"):
        _run(WorkflowEntry(label="mol", xyz_text="2\n\nC 0 0 0\n"), workdir)
