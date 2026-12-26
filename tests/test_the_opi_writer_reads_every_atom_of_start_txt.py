"""The OPI ESD writer reads every atom of start.txt.

start.txt holds bare coordinate lines (build_up_complex writes it without
the xyz count/comment header) and the classic writer reads it with skip 0.
``_inline_atoms`` skipped two lines for both start.txt and initial.xyz, so
an S0 job that fell back to start.txt lost its first two atoms -- typically
the metal.
"""

from __future__ import annotations

from pathlib import Path

from delfin.tools.esd_opi import _inline_atoms


class _Atom:
    def __init__(self, symbol, coordinates=None, append_str=None):
        self.symbol = symbol
        self.coordinates = coordinates


_OPI = {"Atom": _Atom}


def test_start_txt_has_no_header_to_skip(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("start.txt").write_text(
        "Fe 0.0 0.0 0.0\nN 1.1 0.0 0.0\nN 2.2 0.0 0.0\nN 3.3 0.0 0.0\n",
        encoding="utf-8")
    atoms = _inline_atoms(_OPI, tmp_path / "ESD", "start.txt", [], None, {})
    assert [a.symbol for a in atoms] == ["Fe", "N", "N", "N"]


def test_an_xyz_file_still_skips_its_header(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("initial.xyz").write_text(
        "2\ncomment\nFe 0.0 0.0 0.0\nN 1.1 0.0 0.0\n", encoding="utf-8")
    atoms = _inline_atoms(_OPI, tmp_path / "ESD", "initial.xyz", [], None, {})
    assert [a.symbol for a in atoms] == ["Fe", "N"]


def test_an_orca_written_xyz_comment_is_not_read_as_an_atom(tmp_path: Path):
    # ORCA's own comment line has more than three tokens; read as an atom
    # line it would not parse.  The header of an .xyz is skipped, not filtered.
    esd = tmp_path / "ESD"
    esd.mkdir()
    (esd / "S0.xyz").write_text(
        "2\nCoordinates from ORCA-job S0 E -1234.567890\n"
        "Fe 0.0 0.0 0.0\nN 1.1 0.0 0.0\n", encoding="utf-8")
    atoms = _inline_atoms(_OPI, esd, "S0.xyz", [], None, {})
    assert [a.symbol for a in atoms] == ["Fe", "N"]
