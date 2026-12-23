"""MANTA_OPT_METHOD=gxtb reaches the g-xTB build, free and held shell.

The optimisation stage writes ``!{method} OPT`` and hands it to ORCA --
which has no g-xTB keyword, so a ``gxtb`` method silently never runs.
The shared helper now drives the build through its CLI directly:
``--gxtb --opt`` for a free optimisation, and the same ``$constrain`` /
``$fix`` block ``constraint_input`` already writes for the held shell, so
the metal and its donor atoms keep their positions exactly as
``MANTA_OPT=xtb_held_shell`` holds them today.

The binary here is a stub shell script: it pretends to optimise by
copying the input to ``xtbopt.xyz``, which is where a real build leaves
the relaxed geometry.  No quantum chemistry in CI.
"""

from __future__ import annotations

import stat
import textwrap

import pytest

from delfin import gxtb, gxtb_optimise


def write_stub(tmp_path, body, name="xtb-gxtb"):
    path = tmp_path / name
    path.write_text(textwrap.dedent(body))
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)

OPT_STUB = """\
    #!/bin/sh
    case "$*" in
      *--version*)  echo "xTB version 6.7.1 (gxtb build)";;
      *--gfn\\ 2*)  echo "   TOTAL ENERGY  -0.981983694723";;
      *)            echo "   TOTAL ENERGY  -1.163058822224";;
    esac
"""


class TestOptimiseFree:
    """MANTA_OPT_METHOD=gxtb runs a free optimisation through the build."""

    def test_optimise_returns_energy(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, OPT_STUB)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        frame = tmp_path / "frame.xyz"
        frame.write_text(
                                "2\nrun_00\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n",
            encoding="utf-8")
        result = gxtb_optimise.optimise(str(frame), charge=0, uhf=0)
        assert result["ok"] is True
        assert result["energy"] == pytest.approx(-1.163058822224)

    def test_optimise_raises_when_the_build_is_absent(self, monkeypatch):
        monkeypatch.delenv("DELFIN_GXTB_BINARY", raising=False)
        monkeypatch.setattr(gxtb, "discover", lambda: None)
        with pytest.raises(gxtb.GxtbNotFoundError):
            gxtb_optimise.optimise("no.xyz", charge=0, uhf=0)


class TestOptimiseHeldShell:
    """The held shell holds atoms with the same constraints as xtb_held_shell."""

    def test_held_atoms_become_a_constrain_block(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, OPT_STUB)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        frame = tmp_path / "frame.xyz"
        frame.write_text(
            "2\nrun_00\nZn 0.0 0.0 0.0\nH 0.0 0.0 1.2\n", encoding="utf-8")
        result = gxtb_optimise.optimise(
            str(frame), charge=0, uhf=0, held_atoms=[0, 1])
        assert result["ok"] is True
        assert result["constraints"]
        assert "$constrain" in result["constraints"]
        assert "distance:" in result["constraints"]
        assert "$fix" not in result["constraints"]

    def test_no_held_atoms_writes_no_constraint_block(self, tmp_path, monkeypatch):
        stub = write_stub(tmp_path, OPT_STUB)
        monkeypatch.setenv("DELFIN_GXTB_BINARY", stub)
        result = gxtb_optimise.optimise(str(tmp_path / "frame.xyz"), charge=0, uhf=0)

        assert result["constraints"] in ("", None)
