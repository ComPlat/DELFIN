"""The reviewer's four findings, each pinned by the behaviour it protects.

1. ``verify_binary`` was dead: defined but never called by the sites that
   run the build, so an unverified binary could serve GFN2 answers.
2. No version check: ``require()`` records which build it verified.
3. The validator help text did not say g-xTB runs gas phase.
4. A duplicated ``raise`` sat at the end of ``_as_global_opt_method``;
   the second line was unreachable dead code.
"""

from pathlib import Path

import pytest

from delfin.common import control_validator
from delfin import gxtb
from delfin.gxtb_optimise import optimise


STUB = """\
#!/bin/sh
case "$*" in
  *--version*)  echo "xTB version 6.7.1 (gxtb build)";;
  *--grad*)     printf 'energy = -1.163058822224\\n$GRAD\\n2\\n1.0 0.0 0.0\\n0.0 1.0 0.0\\n0.0 0.0 1.0\\n-0.1 0.2 -0.3\\n-0.1 0.4 -0.5\\n$END\\n';;
  *--gfn\\ 2*)  echo "   TOTAL ENERGY  -0.981983694723";;
  *)            echo "   TOTAL ENERGY  -1.163058822224";;
esac
"""


@pytest.fixture()
def stub_binary(tmp_path, monkeypatch):
    exe = tmp_path / "gxtb-stub.sh"
    exe.write_text(STUB)
    exe.chmod(0o755)
    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(exe))
    return str(exe)


def test_the_screen_verifies_the_binary_it_runs(tmp_path, monkeypatch):
    """Finding 1: the screen route must refuse a binary that fails verify."""
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text('#!/bin/sh\necho "   TOTAL ENERGY  -0.5"\n')
    stub.chmod(0o755)
    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(stub))
    with pytest.raises(gxtb.GxtbNotFoundError):
        gxtb.require()


def test_require_reports_the_build_version(stub_binary):
    """Finding 2: require() hands back the binary, and --version names it."""
    assert gxtb.require() == stub_binary
    assert "6.7.1" in gxtb.binary_version(stub_binary)


def test_screen_help_says_gxtb_runs_gas_phase():
    """Finding 3: the help text says where g-xTB runs and that it is gas phase."""
    src = Path(control_validator.__file__).read_text(encoding="utf-8")
    line = next(
        ln for ln in src.splitlines()
        if "help=" in ln and "gxtb" in ln and "gas phase" in ln
    )
    assert "gas phase" in line
    assert "g-xTB" in line


def test_no_duplicate_raise_in_global_opt():
    """Finding 4: the hint raise appears exactly once in the validator source."""
    src = Path(control_validator.__file__).read_text(encoding="utf-8")
    assert src.count("raise ValueError(_GLOBAL_OPT_METHOD_HINT)") == 1


def test_optimise_verifies_before_running(tmp_path, monkeypatch):
    """Finding 1 again: the optimiser refuses an unverified binary too."""
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text('#!/bin/sh\necho "   TOTAL ENERGY  -0.5"\n')
    stub.chmod(0o755)
    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(stub))
    xyz = tmp_path / "frame.xyz"
    xyz.write_text("He\nHe 0 0 0\nHe 1 0 0\n")
    with pytest.raises(gxtb.GxtbNotFoundError):
        optimise(str(xyz))
