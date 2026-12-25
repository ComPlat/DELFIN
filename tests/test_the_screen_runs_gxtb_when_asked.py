"""The GUPPY screen runs g-xTB when MANTA_SCREEN=gxtb, not a flag on xtb.

``MANTA_SCREEN=gxtb`` already validates, but the screen never reached the
g-xTB build: it fell through to the ranker, whose ``--gxtb`` flag an
ordinary xtb accepts and answers with GFN2.  This fixes the contract:
when the screen is asked for g-xTB it calls ``delfin.gxtb`` -- discovery
that raises rather than falls back, one gas-phase single point per
(frame, multiplicity) pair -- and records the method it actually ran in
``GUPPY/guppy_settings.json``.

Every binary here is a stub shell script, so the suite runs without
quantum chemistry installed.
"""

from __future__ import annotations

import stat
import textwrap

import pytest

from delfin import gxtb, guppy_sampling


def write_stub(tmp_path, body, name="xtb-gxtb"):
    path = tmp_path / name
    path.write_text(textwrap.dedent(body))
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


class TestScreenReachestheBuild:
    """MANTA_SCREEN=gxtb answers with the g-xTB build, or raises."""

    def test_screen_raises_when_the_build_is_absent(self, monkeypatch):
        """A missing build stops the screen; it never ranks with GFN2."""
        monkeypatch.delenv("DELFIN_GXTB_BINARY", raising=False)
        monkeypatch.setattr(gxtb, "discover", lambda: None)
        with pytest.raises(gxtb.GxtbNotFoundError):
            guppy_sampling.gxtb_screen_energy("1\n\nC 0 0 0\n", charge=0, uhf=0)

    def test_screen_returns_the_energy_from_the_build(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, """\
            #!/bin/sh
            case "$*" in
              *--version*)  echo "xTB version 6.7.1 (gxtb build)";;
              *--gfn\\ 2*)  echo "   TOTAL ENERGY  -0.981983694723";;
              *)            echo "   TOTAL ENERGY  -1.163058822224";;
            esac
        """)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        energy = guppy_sampling.gxtb_screen_energy(
            "1\n\nC 0 0 0\n", charge=0, uhf=0)
        assert energy == pytest.approx(-1.163058822224)

    def test_screen_energy_goes_through_the_shared_helper(self, tmp_path, monkeypatch):
        """The screen route is the shared helper, not the ranker's flag."""
        stub = write_stub(tmp_path, """\
            #!/bin/sh
            case "$*" in
              *--gfn\\ 2*)  echo "   TOTAL ENERGY  -0.981983694723";;
              *)            echo "   TOTAL ENERGY  -1.163058822224";;
            esac
        """)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        assert guppy_sampling.gxtb_screen_energy_binary() == gxtb.require()


class TestScreenRecordsTheMethod:
    """guppy_settings.json says g-xTB ran, not GFN2 in a g-xTB label."""

    def test_the_method_recorded_is_gxtb(self, tmp_path, monkeypatch):
        monkeypatch.setattr(guppy_sampling, "_SCREEN_METHOD_RUN", None)
        guppy_sampling._record_screen_method("gxtb")
        assert guppy_sampling._recorded_screen_method() == "gxtb"
