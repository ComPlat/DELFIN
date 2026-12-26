"""A multi-frame ``--xyz-file`` is truncated to its first frame — honestly.

The S1/T1 screening runs on ONE geometry: xTB reads only the first frame of
a multi-frame XYZ, and every downstream stage (s0 opt, stda) is driven from
the single-frame file IMAG... here from ``<label>.xyz`` written into the run
directory. The inline-text path (``--xyz`` text, e.g. a pipeline entry)
already truncated to the first frame; the file path (``--xyz-file``, the
CREST ensemble a user hands over) copied ALL frames verbatim, so the run
looked like it described the whole file while it described one geometry,
with nothing in the report saying so.

Fix: the file path truncates to the first frame, exactly like the twin —
``<label>.xyz`` now says on its header line what the run actually screened.
Driven through ``run_single_tadf_xtb`` with the external tools replaced.
"""
from __future__ import annotations

from pathlib import Path

from delfin import tadf_xtb
from delfin.tadf_xtb import WorkflowEntry, run_single_tadf_xtb

# A 3-frame CREST-style ensemble of methane; frame k shifts C by k*0.1 Å.
_FRAMES = [
    ("C", 0.0 + 0.1 * k, 0.0, 0.0) for k in range(3)
]
_H = (("H", 0.63, 0.63, 0.63), ("H", -0.63, -0.63, 0.63),
      ("H", -0.63, 0.63, -0.63), ("H", 0.63, -0.63, -0.63))


def _ensemble_text() -> str:
    blocks = []
    for k in range(3):
        atoms = [("C", _FRAMES[k][1], 0.0, 0.0)] + list(_H)
        body = "\n".join(f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, x, y, z in atoms)
        blocks.append(f"5\nframe {k}\n{body}\n")
    return "".join(blocks)


def _fake_runners(monkeypatch, workdir: Path):
    """Replace every external step with a no-op that writes its output file.

    Only the geometry hand-off matters here: s0 opt is switched off, so the
    first (and only) geometry the fake chain ever sees is the written xyz.
    """
    def _xtb4stda(geometry_xyz, wd, *, charge, multiplicity, cores):
        out = wd / "xtb4stda.out"
        out.write_text("", encoding="utf-8")
        (wd / "wfn.xtb").write_text("", encoding="utf-8")
        # The whole downstream chain screens THIS file; record what it holds.
        (wd / "screened_geometry.txt").write_text(
            geometry_xyz.read_text(encoding="utf-8"), encoding="utf-8")
        return out

    def _excited(wd, *, method, triplet, energy_window, cores, use_bfw):
        out = wd / f"{method}_{'triplet' if triplet else 'singlet'}.out"
        out.write_text("", encoding="utf-8")
        return out, None

    monkeypatch.setattr(tadf_xtb, "_run_xtb4stda", _xtb4stda)
    monkeypatch.setattr(tadf_xtb, "_run_excited_method", _excited)


def test_a_multiframe_xyz_file_is_truncated_to_one_frame(tmp_path, monkeypatch):
    ensemble = tmp_path / "all_frames.xyz"
    ensemble.write_text(_ensemble_text(), encoding="utf-8")
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)

    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_path=str(ensemble)),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)

    written = (workdir / "mol.xyz").read_text().splitlines()
    assert written[0].strip() == "5", (
        "the run directory still carries a multi-frame file: the header "
        "says what was screened, and it must say 5 atoms, one frame")
    assert len(written) == 7, (
        f"expected header+comment+5 atoms, got {len(written)} lines — the "
        "ensemble was copied verbatim and xTB silently reads only frame 1")
    # the geometry the chain screens is the FIRST frame
    screened = (workdir / "screened_geometry.txt").read_text().splitlines()
    assert screened[2].split()[1] == "0.000000"


def test_a_single_frame_xyz_file_keeps_every_atom(tmp_path, monkeypatch):
    """Control (green on main and on the branch): an ordinary single-frame
    input passes through unchanged."""
    single = tmp_path / "one.xyz"
    single.write_text(
        "5\nsingle frame\n" + "\n".join(
            f"{e} {x:.6f} {y:.6f} {z:.6f}"
            for e, x, y, z in [("C", 0.0, 0.0, 0.0)] + list(_H)) + "\n",
        encoding="utf-8")
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)

    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_path=str(single)),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)

    written = (workdir / "mol.xyz").read_text().splitlines()
    assert written[0].strip() == "5" and len(written) == 7


def test_a_multiframe_text_entry_was_already_truncated(tmp_path, monkeypatch):
    """The inline-text twin truncated correctly before this change — pin it
    so the two paths cannot drift apart again. (Green on both trees.)"""
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)
    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_text=_ensemble_text()),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)
    written = (workdir / "mol.xyz").read_text().splitlines()
    assert written[0].strip() == "5" and len(written) == 7


def test_a_two_line_xyz_file_raises_incomplete(tmp_path, monkeypatch):
    """Mutation kill for the incomplete-file guard (delfin/tadf_xtb.py:205-206).

    A header plus a comment and NO atoms is degenerate: the branch refuses it
    with ``XYZ file is incomplete``. Swapping the guard's comparison
    (``<`` -> ``<=``) or dropping the raise changes which input dies — the
    test pins the exact boundary so both mutants fail.
    """
    import pytest

    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)
    degenerate = tmp_path / "one_line.xyz"
    degenerate.write_text("5\n", encoding="utf-8")

    entry = WorkflowEntry(label="mol", xyz_path=str(degenerate))
    with pytest.raises(RuntimeError, match="XYZ file is incomplete"):
        run_single_tadf_xtb(
            entry,
            charge=0, multiplicity=1, xtb_method="GFN2-xTB",
            excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
            workdir=workdir, use_crest=False, use_goat=False,
            run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)


def test_a_one_atom_frame_is_still_truncated(tmp_path, monkeypatch):
    """Mutation kill for the truncation gate (delfin/tadf_xtb.py:216).

    ``count >= 1`` is the boundary a mutant flips to ``count > 1``: a
    single-atom frame would then be copied verbatim (all frames), which is
    exactly the defect this fix removes. A one-atom ensemble must come back
    truncated to one frame — header 1, comment, 1 atom: 3 lines.
    """
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)
    ensemble = tmp_path / "one_atom_frames.xyz"
    ensemble.write_text(
        "1\nframe 0\nH 0.000000 0.000000 0.000000\n"
        "1\nframe 1\nH 0.100000 0.000000 0.000000\n"
        "1\nframe 2\nH 0.200000 0.000000 0.000000\n",
        encoding="utf-8")

    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_path=str(ensemble)),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)

    written = (workdir / "mol.xyz").read_text().splitlines()
    assert written[0].strip() == "1", "header must name one atom"
    assert len(written) == 3, (
        "a one-atom ensemble must truncate to header+comment+atom — the "
        "mutant copies all three frames verbatim (9 lines)")


def test_an_extra_frame_outside_the_header_count_is_dropped(tmp_path, monkeypatch):
    """Mutation kill for the truncation comparison (delfin/tadf_xtb.py:216).

    A file whose header claims 5 atoms but carries MORE lines than
    ``count + 2`` still gets truncated at exactly ``count + 2``: the
    ``>=`` guard fires and the extra frame is gone. Swapping the comparison
    (``>=`` -> ``<=``) skips the truncation for this input, so the mutant
    leaks the uncounted frame — this pin tells them apart.
    """
    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)
    sneaky = tmp_path / "sneaky.xyz"
    sneaky.write_text(
        "5\nframe 0\nC 0.000000 0.000000 0.000000\n"
        "H 0.63 0.63 0.63\nH -0.63 -0.63 0.63\nH -0.63 0.63 -0.63\nH 0.63 -0.63 -0.63\n"
        "1\nframe 1 (the frame the header never counted)\nH 9.9 9.9 9.9\n",
        encoding="utf-8")

    run_single_tadf_xtb(
        WorkflowEntry(label="mol", xyz_path=str(sneaky)),
        charge=0, multiplicity=1, xtb_method="GFN2-xTB",
        excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
        workdir=workdir, use_crest=False, use_goat=False,
        run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)

    written = (workdir / "mol.xyz").read_text().splitlines()
    assert len(written) == 7, (
        "header 5 + comment + 5 atoms is the whole screened file; the "
        "uncounted frame must be truncated away")
    assert "9.9" not in (workdir / "mol.xyz").read_text(), (
        "the uncounted frame's geometry leaked into the screened input")

def test_a_two_line_xyz_file_raises_no_coordinates(tmp_path, monkeypatch):
    """Mutation kill for the guard comparison (delfin/tadf_xtb.py:205).

    A header plus a comment and no atoms passes the ``len < 2`` guard and
    dies on the COORDINATES message. A swapped comparison (``<= 2``) kills
    it earlier with the incomplete message — this pin tells them apart.
    """
    import pytest

    workdir = tmp_path / "run"
    _fake_runners(monkeypatch, workdir)
    degenerate = tmp_path / "two_lines.xyz"
    degenerate.write_text("5\nno atoms follow\n", encoding="utf-8")

    with pytest.raises(RuntimeError, match="XYZ file contains no coordinates"):
        run_single_tadf_xtb(
            WorkflowEntry(label="mol", xyz_path=str(degenerate)),
            charge=0, multiplicity=1, xtb_method="GFN2-xTB",
            excited_method="stda", energy_window=10.0, cores=1, maxcore=1000,
            workdir=workdir, use_crest=False, use_goat=False,
            run_t1_opt=False, t1_multiplicity=3, optimize_s0=False)
