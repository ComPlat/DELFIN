"""The inline ``--xyz`` text reader must accept an empty comment line.

The XYZ format (the one xTB, CREST and ORCA all read): line 1 is the atom
count, line 2 a free-form comment which may be EMPTY, then one line per atom.
The file path (``--xyz-file`` -> ``_write_xyz_inputs``) always accepted that;
the inline path (``--xyz`` text -> ``_write_xyz_text_inputs``) filtered blank
lines BEFORE counting them against the header, so the same legal content was
either rejected as "XYZ input text is incomplete" (single frame) or silently
rewritten with every later frame shifted up one line (multi-frame). The two
twins must not disagree — this pins the inline path to the file twin.

Driven through ``run_single_tadf_xtb`` with the external tools replaced, as
tests/test_a_multiframe_xyz_entry_screening_is_truncated_honestly.py does.
"""
from __future__ import annotations

from pathlib import Path

from delfin import tadf_xtb
from delfin.tadf_xtb import WorkflowEntry, run_single_tadf_xtb

# Legal XYZ with an EMPTY comment line (line 2 is blank).
_EMPTY_COMMENT = "2\n\nC 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"
# Same, twice: a two-frame ensemble whose comments are both empty.
_TWO_FRAMES_EMPTY = (
    "2\n\nC 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"
    "2\n\nC 0.0 0.0 1.0\nH 1.0 0.0 1.0\n"
)


def _fake_runners(monkeypatch, workdir: Path) -> None:
    """Replace every external-tool stage; no xTB/CREST/ORCA on this host."""

    def _xtb4stda(geometry_xyz, wd, **kwargs):
        (wd / "xtb4stda.out").write_text("", encoding="utf-8")
        return wd / "xtb4stda.out"

    def _excited(wd, *, method, triplet, **kwargs):
        out = wd / f"{method}_{'triplet' if triplet else 'singlet'}.out"
        out.write_text("", encoding="utf-8")
        return out, None

    monkeypatch.setattr(tadf_xtb, "_run_xtb4stda", _xtb4stda)
    monkeypatch.setattr(tadf_xtb, "_run_excited_method", _excited)


def _run_text(monkeypatch, workdir: Path, xyz_text: str):
    _fake_runners(monkeypatch, workdir)
    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_text=xyz_text),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)


def test_single_frame_with_empty_comment_line_is_accepted(tmp_path, monkeypatch):
    """`--xyz` text with an empty comment line runs; it used to raise
    'XYZ input text is incomplete' because the blank line was dropped before
    the line count was checked against the header."""
    workdir = tmp_path / "run"
    _run_text(monkeypatch, workdir, _EMPTY_COMMENT)

    written = (workdir / "mol.xyz").read_text()
    assert written == _EMPTY_COMMENT, (
        "the empty comment line was rewritten away or the frame mis-sliced: "
        f"got {written!r}"
    )
    assert (workdir / "start.txt").read_text() == "C 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"


def test_multiframe_text_with_empty_comment_lines_is_truncated_to_frame_one(
    tmp_path, monkeypatch
):
    """Two frames whose comments are empty used to come out as
    '2\\nC 0 0 0\\nH 1 0 0\\n2\\n' (xyz) and 'H 1 0 0\\n2\\n' (start.txt):
    dropping the blanks shifted every record one line up, corrupting the
    geometry the whole screening then ran on."""
    workdir = tmp_path / "run"
    _run_text(monkeypatch, workdir, _TWO_FRAMES_EMPTY)

    written = (workdir / "mol.xyz").read_text()
    assert written == "2\n\nC 0.0 0.0 0.0\nH 1.0 0.0 0.0\n", (
        f"frame 1 was not sliced out intact: {written!r}"
    )
    assert (workdir / "start.txt").read_text() == "C 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"


def test_inline_text_and_file_path_agree_on_the_same_xyz_bytes(tmp_path, monkeypatch):
    """The twins must accept and normalise identical content identically."""
    source = tmp_path / "in.xyz"
    source.write_text(_EMPTY_COMMENT, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "byfile").mkdir()
    (tmp_path / "bytext").mkdir()
    file_start, file_xyz = tadf_xtb._write_xyz_inputs(
        "in.xyz", "m", tmp_path / "byfile")

    text_start, text_xyz = tadf_xtb._write_xyz_text_inputs(
        _EMPTY_COMMENT, "m", tmp_path / "bytext")

    assert text_xyz.read_text() == file_xyz.read_text(), (
        "inline text and file inputs disagree on <label>.xyz")
    assert text_start.read_text() == file_start.read_text(), (
        "inline text and file inputs disagree on start.txt")


def test_control_nonempty_comment_line_passes_through(tmp_path, monkeypatch):
    """Control (green on main and on the branch): an ordinary comment line is
    untouched by either twin."""
    text = "2\ncomment line\nC 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"
    workdir = tmp_path / "run"
    _run_text(monkeypatch, workdir, text)
    assert (workdir / "mol.xyz").read_text() == text
