"""The shared g-xTB helper: one discovery, one verification, one parser.

``delfin/gxtb.py`` is the single place the funnel finds and talks to the
g-xTB build.  Three contracts, each one a behaviour that was missing when the
screen, the optimisation stage and ``global_opt_method`` each had to be
wired by hand:

1. **Discovery that never silently falls back.**  ``require()`` raises a
   clear error when the g-xTB build is absent.  An ordinary ``xtb`` accepts
   ``--gxtb`` and runs GFN2 (measured in ``tests/test_a_gxtb_ranking_does_
   not_silently_run_gfn2.py``), so a flag is never enough and a missing
   binary must never be quietly served by the xtb beside it.
2. **Verification.**  ``verify_binary()`` asks the same binary both
   questions -- ``--gxtb`` and ``--gfn 2`` -- and refuses it when the
   answers match, because the real build gives two different energies on
   the two-atom probe.
3. **Parsing.**  ``parse_energy_gradient()`` reads the energy and gradient
   out of what ``xtb --grad`` leaves behind (the Turbomole-style engrad
   file), counting the body rather than trusting the header.

Tests here use stub binaries -- shell scripts -- so the suite runs without
quantum chemistry installed; the tests that need the real build live in
``tests/test_the_saddle_reaches_g_xtb.py`` and are marked slow and skipped
when the binary is absent.
"""

from __future__ import annotations

import stat
import textwrap

import pytest

from delfin import gxtb


def write_stub(tmp_path, body, name="xtb-gxtb"):
    """A stub binary: a shell script that answers like xtb is asked to."""
    path = tmp_path / name
    path.write_text(textwrap.dedent(body))
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


class TestDiscoveryNeverFallsBack:
    """A missing g-xTB build is an error, not a GFN2 answer in disguise."""

    def test_require_raises_when_absent(self, tmp_path, monkeypatch):
        monkeypatch.setenv("DELFIN_GXTB_BINARY", str(tmp_path / "xtb-gxtb"))
        with pytest.raises(RuntimeError, match="g-xTB"):
            gxtb.require()

    def test_require_returns_the_binary_when_present(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, """\
            #!/bin/sh
            case "$*" in
              *--gfn\\ 2*) echo "   TOTAL ENERGY  -0.981983694723";;
              *--gxtb*)   echo "   TOTAL ENERGY  -1.163058822224";;
            esac
        """)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        assert gxtb.require() == stub

    def test_require_error_names_the_env_override(self, tmp_path, monkeypatch):
        """The error tells the user how to point DELFIN at the build."""
        monkeypatch.delenv("DELFIN_GXTB_BINARY", raising=False)
        monkeypatch.setattr(gxtb, "discover", lambda: None)
        with pytest.raises(RuntimeError, match="DELFIN_GXTB_BINARY"):
            gxtb.require()


class TestVerification:
    """An ordinary xtb accepts --gxtb and silently runs GFN2: refuse it."""

    def test_an_ordinary_xtb_is_refused(self, tmp_path, monkeypatch):
        same = "-0.981983694723"
        stub = write_stub(tmp_path, f"""\
            #!/bin/sh
            echo "   TOTAL ENERGY  {same}"
            echo "$TOTAL_ENERGY  {same}"
        """)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        assert gxtb.verify_binary(gxtb.discover()) is False

    def test_a_real_gxtb_build_is_accepted(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, """\
            #!/bin/sh
            case "$*" in
              *--gfn\\ 2*) echo "   TOTAL ENERGY  -0.981983694723";;
              *--gxtb*)   echo "   TOTAL ENERGY  -1.163058822224";;
            esac
        """)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        assert gxtb.verify_binary(gxtb.discover()) is True

    def test_verification_refuses_without_asking_twice(self, tmp_path, monkeypatch):
        """The probe compares two runs of the same binary: both flags are asked."""
        stub = write_stub(tmp_path, "#!/bin/sh\nexit 0\n")
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        assert gxtb.verify_binary(gxtb.discover()) is False


class TestParsing:
    """Energy and gradient out of what ``xtb --grad`` leaves behind."""

    # The Turbomole-style layout ``xtb --grad`` leaves behind, read by
    # counting the body: ``count`` coordinate rows then ``count`` gradient
    # rows, energy from the ``energy =`` line -- the same arithmetic
    # ``_read_turbomole_gradient`` applies (delfin/dashboard/gxtb_engrad.py),
    # measured against a real run in tests/test_the_saddle_reaches_g_xtb.py.
    # Body rows: energy, 2 coordinates, 2 gradient rows; body[1+2 : 1+4].
    ENGRAD = textwrap.dedent("""\
        energy = -1.163058822224

          0.0000000000    0.0000000000    0.0000000000
          0.1000000000    0.0000000000    0.0000000000

                         -0.1000000000    0.2000000000   -0.3000000000
                                 -0.1000000000    0.4000000000   -0.5000000000
    """)

    def test_energy_is_read_from_the_energy_line(self, tmp_path):
        path = tmp_path / "gradient"
        path.write_text(self.ENGRAD)
        energy, grad = gxtb.parse_energy_gradient(path, natoms=2)
        assert energy == pytest.approx(-1.163058822224)
        assert len(grad) == 2
        assert grad[0][0] == pytest.approx(-0.1)
        assert grad[1][2] == pytest.approx(-0.5)

    def test_a_file_without_energy_raises(self, tmp_path):
        path = tmp_path / "gradient"
        path.write_text("0.0 0.0 0.0\n0.0 0.0 0.0\n")
        with pytest.raises(RuntimeError, match="gradient"):
            gxtb.parse_energy_gradient(path, natoms=1)
