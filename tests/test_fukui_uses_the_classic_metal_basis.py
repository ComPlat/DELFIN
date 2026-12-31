"""The Fukui single-points put the metal basis on the same atoms as initial.inp.

The three Fukui single-points (N, N+1, N-1) used to be written with the
main basis on every atom: the per-atom ``NewGTO "<metal_basisset>" end``
that the classic ``initial.inp`` gives each metal (and, when CONTROL asks
for it, the first coordination sphere) was never attached. A Fukui index
of a metal complex was then computed in a different basis than the
calculation it is meant to describe.

These tests hold the Fukui geometry block against the classic writer's
geometry block, for the same CONTROL and the same coordinates, and keep
the input of a purely organic molecule byte-identical. ORCA is never run.
"""

from __future__ import annotations

from pathlib import Path
from unittest import mock

import pytest

from delfin import cli_fukui
from delfin.utils import resolve_level_of_theory, search_transition_metals
from delfin.xyz_io import read_and_modify_file_1


# [Cu(NH3)4]2+, square planar, Cu-N 2.03 A.
_CU_AMMINE = """\
Cu   0.000000   0.000000   0.000000
N    2.030000   0.000000   0.000000
H    2.400000   0.470000   0.820000
H    2.400000   0.470000  -0.820000
H    2.400000  -0.950000   0.000000
N    0.000000   2.030000   0.000000
H   -0.470000   2.400000   0.820000
H   -0.470000   2.400000  -0.820000
H    0.950000   2.400000   0.000000
N   -2.030000   0.000000   0.000000
H   -2.400000  -0.470000   0.820000
H   -2.400000  -0.470000  -0.820000
H   -2.400000   0.950000   0.000000
N    0.000000  -2.030000   0.000000
H    0.470000  -2.400000   0.820000
H    0.470000  -2.400000  -0.820000
H   -0.950000  -2.400000   0.000000"""

# [Ru(NH3)6]2+ reduced to two ammines is enough for the relativistic branch.
_RU_AMMINE = """\
Ru   0.000000   0.000000   0.000000
N    2.140000   0.000000   0.000000
H    2.510000   0.470000   0.820000
H    2.510000   0.470000  -0.820000
H    2.510000  -0.950000   0.000000
N   -2.140000   0.000000   0.000000
H   -2.510000  -0.470000   0.820000
H   -2.510000  -0.470000  -0.820000
H   -2.510000   0.950000   0.000000"""

_FORMALDEHYDE = """\
C    0.000000   0.000000   0.000000
O    1.210000   0.000000   0.000000
H   -0.550000   0.940000   0.000000
H   -0.550000  -0.940000   0.000000"""

_SETTINGS = {
    "functional": "B3LYP",
    "basis": "def2-SVP",
    "dispersion": "D3BJ",
    "solvation": "",
    "solvent": "",
    "pal": "2",
    "maxcore": "1000",
}


def _ok_orca(inp_path, out_path, *args, **kwargs):
    Path(out_path).write_text("no charges block\n", encoding="utf-8")
    return True


def _run_fukui(workdir: Path, control: str, coords: str) -> dict:
    (workdir / "CONTROL.txt").write_text(control, encoding="utf-8")
    n_atoms = len(coords.strip().splitlines())
    geom = workdir / "fukui_geom.xyz"
    geom.write_text(f"{n_atoms}\nfukui\n{coords}\n", encoding="utf-8")
    with mock.patch("delfin.orca.run_orca", side_effect=_ok_orca):
        cli_fukui._run_three_singlepoints(
            workdir, geom, settings=dict(_SETTINGS), request_cubes=False,
        )
    return {
        name: (workdir / name / f"{name}.inp").read_text(encoding="utf-8")
        for name in ("neutral", "anion", "cation")
    }


def _classic_initial(workdir: Path, control: str, coords: str) -> str:
    """initial.inp as the classic pipeline writes it for the same input.

    The CONTROL is read as a run reads it: a missing relativity line (and
    *_rel key) is the template's, as read_control_file fills it.
    """
    from delfin.config import parse_control_text, with_template_relativity

    classic = workdir / "classic"
    classic.mkdir()
    (classic / "CONTROL.txt").write_text(control, encoding="utf-8")
    start = classic / "start.txt"
    start.write_text(coords + "\n", encoding="utf-8")
    config = with_template_relativity(parse_control_text(control, keep_steps_literal=True))
    config.setdefault("maxcore", 1000)
    config.setdefault("PAL", 2)
    metals = search_transition_metals(str(start))
    main, metal, _rel, _aux = resolve_level_of_theory(metals, config)
    out = classic / "initial.inp"
    read_and_modify_file_1(
        str(start), str(out), 0, 1, "", metals, metal, main, config, "",
    )
    return out.read_text(encoding="utf-8")


def _geometry_block(inp: str) -> list:
    lines = inp.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("* xyz"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "*")
    return lines[start + 1:end]


_CU_CONTROL = (
    "functional=B3LYP\nmain_basisset=def2-SVP\nmetal_basisset=def2-TZVP\n"
    "disp_corr=D3BJ\nPAL=2\nmaxcore=1000\ncharge=2\nmultiplicity_0=2\n"
)


def test_metal_gets_the_control_metal_basis_in_every_state(tmp_path):
    inputs = _run_fukui(tmp_path, _CU_CONTROL, _CU_AMMINE)
    for name, inp in inputs.items():
        geom = _geometry_block(inp)
        assert geom[0].startswith("Cu") and geom[0].endswith('NewGTO "def2-TZVP" end'), name
        # first sphere off by default: the ligands keep the main basis
        assert all("NewGTO" not in ln for ln in geom[1:]), name


def test_fukui_geometry_block_is_the_classic_one(tmp_path):
    inputs = _run_fukui(tmp_path, _CU_CONTROL, _CU_AMMINE)
    classic = _geometry_block(_classic_initial(tmp_path, _CU_CONTROL, _CU_AMMINE))
    for name, inp in inputs.items():
        assert _geometry_block(inp) == classic, name


def test_first_sphere_follows_control_like_classic(tmp_path):
    control = _CU_CONTROL + "first_coordination_sphere_metal_basisset=yes\n"
    inputs = _run_fukui(tmp_path, control, _CU_AMMINE)
    classic = _geometry_block(_classic_initial(tmp_path, control, _CU_AMMINE))
    tagged = [ln.split()[0] for ln in classic if "NewGTO" in ln]
    assert tagged == ["Cu", "N", "N", "N", "N"]
    for name, inp in inputs.items():
        assert _geometry_block(inp) == classic, name


@pytest.mark.parametrize("relativity", ["", "relativity=ZORA\n", "relativity=DKH\n", "relativity=none\n"])
def test_the_first_sphere_of_a_3d_metal_does_not_depend_on_relativity(tmp_path, relativity):
    # a 3d-only system is written without a Hamiltonian whatever relativity
    # says, so its first sphere follows CONTROL in classic and in Fukui alike
    control = _CU_CONTROL + relativity + "first_coordination_sphere_metal_basisset=yes\n"
    inputs = _run_fukui(tmp_path, control, _CU_AMMINE)
    classic = _geometry_block(_classic_initial(tmp_path, control, _CU_AMMINE))
    assert [ln.split()[0] for ln in classic if "NewGTO" in ln] == ["Cu", "N", "N", "N", "N"]
    assert all(ln.endswith('NewGTO "def2-TZVP" end') for ln in classic if "NewGTO" in ln)
    for name, inp in inputs.items():
        assert _geometry_block(inp) == classic, name


def test_relativistic_metal_takes_metal_basisset_rel_like_classic(tmp_path):
    control = (
        "functional=B3LYP\nmain_basisset=def2-SVP\nmetal_basisset=def2-TZVP\n"
        "main_basisset_rel=ZORA-def2-SVP\nmetal_basisset_rel=SARC-ZORA-TZVP\n"
        "relativity=ZORA\nfirst_coordination_sphere_metal_basisset=yes\n"
        "disp_corr=D3BJ\nPAL=2\nmaxcore=1000\ncharge=2\nmultiplicity_0=1\n"
    )
    inputs = _run_fukui(tmp_path, control, _RU_AMMINE)
    classic = _geometry_block(_classic_initial(tmp_path, control, _RU_AMMINE))
    assert classic[0].endswith('NewGTO "SARC-ZORA-TZVP" end')
    # relativistic: SARC only on the metal, never on the light donors
    assert all("NewGTO" not in ln for ln in classic[1:])
    for name, inp in inputs.items():
        assert _geometry_block(inp) == classic, name


def test_no_metal_basisset_in_control_writes_no_newgto(tmp_path):
    control = (
        "functional=B3LYP\nmain_basisset=def2-SVP\ndisp_corr=D3BJ\n"
        "PAL=2\nmaxcore=1000\ncharge=2\nmultiplicity_0=2\n"
    )
    inputs = _run_fukui(tmp_path, control, _CU_AMMINE)
    for name, inp in inputs.items():
        assert "NewGTO" not in inp, name
        assert "None" not in inp, name


def test_organic_input_is_byte_identical(tmp_path):
    control = (
        "functional=B3LYP\nmain_basisset=def2-SVP\nmetal_basisset=def2-TZVP\n"
        "first_coordination_sphere_metal_basisset=yes\n"
        "disp_corr=D3BJ\nPAL=2\nmaxcore=1000\ncharge=0\n"
    )
    inputs = _run_fukui(tmp_path, control, _FORMALDEHYDE)
    for name, inp in inputs.items():
        head, _, tail = inp.partition("* xyz")
        assert "NewGTO" not in inp, name
        # the geometry is written exactly as before: the coordinates, one
        # newline, the closing star
        assert tail.split("\n", 1)[1] == _FORMALDEHYDE + "\n*\n", name
