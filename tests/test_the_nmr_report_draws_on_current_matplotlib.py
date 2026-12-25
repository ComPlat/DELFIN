"""The NMR report renders on every matplotlib the package admits.

pyplot.cm.get_cmap was removed in matplotlib 3.9 while pyproject admits
matplotlib < 4; the report must not depend on it.
"""

import pytest

pytest.importorskip("matplotlib")

from delfin.nmr_spectrum import Atom, NMRResult, NMRShielding
from delfin.reporting import nmr_report


def _methanol() -> NMRResult:
    atoms = [
        Atom(0, "C", 0.000, 0.000, 0.000),
        Atom(1, "O", 1.420, 0.000, 0.000),
        Atom(2, "H", -0.360, 1.030, 0.000),
        Atom(3, "H", -0.360, -0.515, 0.890),
        Atom(4, "H", -0.360, -0.515, -0.890),
        Atom(5, "H", 1.740, 0.000, 0.900),
    ]
    shieldings = [
        NMRShielding(i, i, "H", sigma, 5.0)
        for i, sigma in ((2, 28.1), (3, 28.1), (4, 28.1), (5, 30.2))
    ]
    return NMRResult(atoms=atoms, shieldings=shieldings)


def test_colors_are_distinct_hex_strings():
    colors = nmr_report._get_colors(5)
    assert len(colors) == 5
    assert len(set(colors)) == 5
    assert all(c.startswith("#") and len(c) == 7 for c in colors)


def test_the_report_png_is_written(tmp_path):
    out = tmp_path / "nmr.png"
    nmr_report.create_nmr_report(_methanol(), out, dpi=40)
    assert out.is_file()
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_old_matplotlib_without_colormaps_uses_cm_get_cmap(monkeypatch):
    import matplotlib

    current = nmr_report._get_colors(4)
    registry = matplotlib.colormaps
    calls = []

    def old_get_cmap(name, lut):
        calls.append((name, lut))
        return registry[name].resampled(lut)

    monkeypatch.delattr(matplotlib, "colormaps")
    monkeypatch.setattr(matplotlib.cm, "get_cmap", old_get_cmap, raising=False)
    assert nmr_report._get_colors(4) == current
    assert calls == [("tab20", 4)]
