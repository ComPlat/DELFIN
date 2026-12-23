"""The held shell holds metal-donor DISTANCES, not atom positions.

``MANTA_OPT=xtb_held_shell`` holds metal-donor distances through ORCA's
``%geom`` ``{ C i C }`` constraints (guppy_sampling.py:860-865).  The
g-xTB route must hold the same physical quantity -- internal
coordinates -- because xtb 6.7.1 cannot hold atoms at their positions:
``$constrain atoms:`` on one atom changes nothing and ``$fix atoms:``
is worse than nothing (gfn_optimize.py:1744-1750, measured).

``constraint_input`` in ``delfin/dashboard/gfn_optimize.py`` is the
proven writer for xtb ``$constrain`` blocks; ``optimise`` should use
the same mechanism, driven by the distance list the ORCA route would
have held.
"""

from pathlib import Path

import pytest

from delfin import gxtb_optimise


STUB = """\
#!/bin/sh
case "$*" in
  *--grad*)  printf 'energy = -1.163058822224\\n$GRAD\\n2\\n1.0 0.0 0.0\\n0.0 1.0 0.0\\n0.0 0.0 1.0\\n-0.1 0.2 -0.3\\n-0.1 0.4 -0.5\\n$END\\n';;
  *)         echo "   TOTAL ENERGY  -1.163058822224";;
esac
"""

H2 = """2
run_00
H 0.0 0.0 0.0
Zn 0.0 0.0 1.2
"""


def _frame(tmp_path: Path) -> str:
    xyz = tmp_path / "frame.xyz"
    xyz.write_text(H2, encoding="utf-8")
    return str(xyz)


@pytest.fixture()
def stub_binary(tmp_path, monkeypatch):
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text(STUB, encoding="utf-8")
    stub.chmod(0o755)
    monkeypatch.setattr(
        "delfin.gxtb.discover", lambda: str(stub))
    monkeypatch.setattr(
        "delfin.gxtb.verify_binary", lambda _binary, timeout=60.0: True)
    return stub


def test_held_shell_writes_constrain_distances(tmp_path, stub_binary):
    """Held metal-donor pairs become $constrain distance lines, not $fix."""
    frame = _frame(tmp_path)
    result = gxtb_optimise.optimise(
                                frame, charge=0, uhf=0, held_atoms=[0, 1])
    assert result["ok"]
    assert "$constrain" in result["constraints"], result["constraints"]
    assert "distance:" in result["constraints"]
    assert "$fix" not in result["constraints"]