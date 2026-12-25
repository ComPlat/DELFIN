"""The Fukui inputs carry the main basis the classic initial.inp would get.

For a 4d/5d/4f metal the classic policy writes ``main_basisset_rel``
(e.g. ZORA-def2-SVP) as the main basis, next to the relativity token and
``aux_jk_rel``. The Fukui pre-OPT and the three single-points (N, N+1,
N-1) used to pass ``main_basisset`` explicitly, so a Ru or Pt complex
under ZORA ran ``ZORA ... def2-SVP ... SARC/J`` instead of
``ZORA ... ZORA-def2-SVP ... SARC/J``. Only an explicit ``--basis`` may
override the classic choice.

The tests drive ``cli_fukui.main`` with ORCA mocked and hold the bang
line of every Fukui input against the classic ``initial.inp`` written for
the same CONTROL and coordinates.
"""

from __future__ import annotations

from pathlib import Path
from unittest import mock

import pytest

from delfin import cli_fukui
from delfin.utils import resolve_level_of_theory, search_transition_metals
from delfin.xyz_io import read_and_modify_file_1


# [Cu(NH3)4]2+, square planar: a 3d metal (no relativity by policy).
_CU = """\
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

# [Ru(NH3)2]2+: a 4d metal.
_RU = """\
Ru   0.000000   0.000000   0.000000
N    2.140000   0.000000   0.000000
H    2.510000   0.470000   0.820000
H    2.510000   0.470000  -0.820000
H    2.510000  -0.950000   0.000000
N   -2.140000   0.000000   0.000000
H   -2.510000  -0.470000   0.820000
H   -2.510000  -0.470000  -0.820000
H   -2.510000   0.950000   0.000000"""

# cis-[PtCl2(NH3)2]: a 5d metal.
_PT = """\
Pt   0.000000   0.000000   0.000000
Cl   2.300000   0.000000   0.000000
Cl   0.000000   2.300000   0.000000
N   -2.050000   0.000000   0.000000
H   -2.420000   0.470000   0.820000
H   -2.420000   0.470000  -0.820000
H   -2.420000  -0.950000   0.000000
N    0.000000  -2.050000   0.000000
H    0.470000  -2.420000   0.820000
H    0.470000  -2.420000  -0.820000
H   -0.950000  -2.420000   0.000000"""

_FORMALDEHYDE = """\
C    0.000000   0.000000   0.000000
O    1.210000   0.000000   0.000000
H   -0.550000   0.940000   0.000000
H   -0.550000  -0.940000   0.000000"""

# symbol -> (coordinates, charge, multiplicity of the reference state)
_SYSTEMS = {
    "Cu": (_CU, 2, 2),
    "Ru": (_RU, 2, 1),
    "Pt": (_PT, 0, 1),
}

_REL_KEYS = {
    "ZORA": (
        "relativity=ZORA\nmain_basisset_rel=ZORA-def2-SVP\n"
        "metal_basisset_rel=SARC-ZORA-TZVP\n"
    ),
    "DKH": (
        "relativity=DKH\nmain_basisset_rel=DKH-def2-SVP\n"
        "metal_basisset_rel=SARC-DKH-TZVP\n"
    ),
    "none": (
        "relativity=none\nmain_basisset_rel=ZORA-def2-SVP\n"
        "metal_basisset_rel=SARC-ZORA-TZVP\n"
    ),
}

# What the classic initial.inp must carry, per (metal, relativity):
# (relativity token, main basis, aux basis). Pins the expectation so the
# comparison below cannot pass because both sides went wrong together.
_EXPECTED = {
    ("Cu", "ZORA"): ("", "def2-SVP", "def2/J"),
    ("Cu", "DKH"): ("", "def2-SVP", "def2/J"),
    ("Cu", "none"): ("", "def2-SVP", "def2/J"),
    ("Ru", "ZORA"): ("ZORA", "ZORA-def2-SVP", "SARC/J"),
    ("Ru", "DKH"): ("DKH", "DKH-def2-SVP", "SARC/J"),
    ("Ru", "none"): ("", "ZORA-def2-SVP", "SARC/J"),
    ("Pt", "ZORA"): ("ZORA", "ZORA-def2-SVP", "SARC/J"),
    ("Pt", "DKH"): ("DKH", "DKH-def2-SVP", "SARC/J"),
    ("Pt", "none"): ("", "ZORA-def2-SVP", "SARC/J"),
}

_STATES = ("neutral", "anion", "cation")


def _control(charge: int, mult: int, rel: str, extra: str = "") -> str:
    return (
        "functional=B3LYP\nmain_basisset=def2-SVP\nmetal_basisset=def2-TZVP\n"
        "aux_jk=def2/J\naux_jk_rel=SARC/J\nri_jkx=RIJCOSX\ndisp_corr=D3BJ\n"
        "implicit_solvation_model=CPCM\nsolvent=water\n"
        + _REL_KEYS[rel]
        + "geom_opt=OPT\nfreq_type=FREQ\ninitial_guess=PModel\n"
        "method=classic\nsmiles_converter=QUICK\ncalc_initial=yes\n"
        f"PAL=2\nmaxcore=1000\ncharge={charge}\nmultiplicity_global_opt={mult}\n"
        f"multiplicity_0={mult}\n"
        + extra
    )


def _geometry(inp_text: str) -> list:
    lines = inp_text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("* xyz"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "*")
    return [ln.split("NewGTO")[0].rstrip() for ln in lines[start + 1:end]]


def _fake_run_orca(inp_path, out_path, *args, **kwargs):
    """ORCA stand-in: an optimised initial.xyz for the pre-OPT, charges for SPs."""
    inp = Path(inp_path)
    geom = _geometry(inp.read_text(encoding="utf-8"))
    atoms = [ln.split() for ln in geom]
    if inp.stem == "initial":
        body = "".join(ln + "\n" for ln in geom)
        inp.with_suffix(".xyz").write_text(f"{len(atoms)}\nopt\n{body}", encoding="utf-8")
        Path(out_path).write_text("ORCA TERMINATED NORMALLY\n", encoding="utf-8")
        return True
    rows = "".join(f"{i:4d} {a[0]:<2s}   :    0.000000\n" for i, a in enumerate(atoms))
    Path(out_path).write_text(
        "-----------------------\nMULLIKEN ATOMIC CHARGES\n-----------------------\n"
        f"{rows}Sum of atomic charges:    0.0000000\n",
        encoding="utf-8",
    )
    return True


def _run_main(workdir: Path, control: str, coords: str, extra_args=()) -> dict:
    """Run delfin-fukui with --pre-opt; return the four ORCA inputs it wrote."""
    workdir.mkdir(parents=True)
    (workdir / "CONTROL.txt").write_text(control, encoding="utf-8")
    (workdir / "input.txt").write_text(coords + "\n", encoding="utf-8")
    with mock.patch("delfin.orca.run_orca", side_effect=_fake_run_orca):
        rc = cli_fukui.main([
            "--workdir", str(workdir), "--pre-opt", "--skip-cubes", *extra_args,
        ])
    assert rc == 0
    inputs = {"pre-OPT": (workdir / "initial.inp").read_text(encoding="utf-8")}
    for name in _STATES:
        inputs[name] = (workdir / name / f"{name}.inp").read_text(encoding="utf-8")
    return inputs


def _classic_initial(workdir: Path, control: str, coords: str) -> str:
    """initial.inp as the classic pipeline writes it (delfin.cli main path)."""
    from delfin.config import read_control_file

    workdir.mkdir(parents=True)
    (workdir / "CONTROL.txt").write_text(control, encoding="utf-8")
    start = workdir / "start.txt"
    start.write_text(coords + "\n", encoding="utf-8")
    config = read_control_file(str(workdir / "CONTROL.txt"))
    metals = search_transition_metals(str(start))
    main, metal, _rel, _aux = resolve_level_of_theory(metals, config)
    out = workdir / "initial.inp"
    read_and_modify_file_1(
        str(start), str(out), int(config["charge"]), 1, str(config["solvent"]), metals, metal, main, config, "",
    )
    return out.read_text(encoding="utf-8")


def _bang(inp_text: str) -> str:
    return next(ln for ln in inp_text.splitlines() if ln.startswith("!"))


def _level_tokens(bang: str) -> list:
    """The bang line without the job-type tokens a single-point drops or adds."""
    return [t for t in bang.split() if t not in ("UKS", "OPT", "FREQ", "NUMFREQ")]


def _bang_level(bang: str) -> tuple:
    """(relativity token, main basis, aux basis) of a bang line."""
    toks = bang.split()
    rel = next((t for t in toks if t in ("ZORA", "DKH", "X2C")), "")
    main = next(t for t in toks if "def2-" in t and "/" not in t)
    aux = next(t for t in toks if "/J" in t)
    return rel, main, aux


@pytest.mark.parametrize("rel", ["ZORA", "DKH", "none"])
@pytest.mark.parametrize("metal", ["Cu", "Ru", "Pt"])
def test_every_fukui_input_has_the_classic_level_of_theory(tmp_path, metal, rel):
    coords, charge, mult = _SYSTEMS[metal]
    control = _control(charge, mult, rel)
    classic = _bang(_classic_initial(tmp_path / "classic", control, coords))
    assert _bang_level(classic) == _EXPECTED[(metal, rel)]

    inputs = _run_main(tmp_path / "fukui", control, coords)
    # the pre-OPT is an initial.inp: the whole bang line is the classic one
    assert _bang(inputs["pre-OPT"]) == classic
    for name in _STATES:
        bang = _bang(inputs[name])
        assert _bang_level(bang) == _EXPECTED[(metal, rel)], name
        assert _level_tokens(bang) == _level_tokens(classic), name


@pytest.mark.parametrize("metal", ["Ru", "Pt"])
def test_explicit_basis_wins_over_the_classic_choice(tmp_path, metal):
    coords, charge, mult = _SYSTEMS[metal]
    control = _control(charge, mult, "ZORA")
    inputs = _run_main(tmp_path / "fukui", control, coords, ["--basis", "def2-TZVP"])
    for name, inp in inputs.items():
        # the explicit basis replaces only the main basis; relativity and
        # the auxiliary basis still follow the classic policy
        assert _bang_level(_bang(inp)) == ("ZORA", "def2-TZVP", "SARC/J"), name


def test_pre_opt_with_empty_metal_basisset_writes_no_newgto(tmp_path):
    coords, charge, mult = _SYSTEMS["Cu"]
    control = _control(charge, mult, "none").replace(
        "metal_basisset=def2-TZVP\n", "metal_basisset=\n",
    )
    classic = _classic_initial(tmp_path / "classic", control, coords)
    assert "NewGTO" not in classic
    inputs = _run_main(tmp_path / "fukui", control, coords)
    assert _geometry(inputs["pre-OPT"]) == _geometry(classic)
    for name, inp in inputs.items():
        assert "NewGTO" not in inp, name
        assert "None" not in inp, name


def test_pre_opt_without_metal_basisset_key_writes_no_newgto(tmp_path):
    # No metal_basisset and no solvent: read_control_file refuses the
    # CONTROL and delfin-fukui falls back to the lenient parse, where the
    # key is absent (the case of the review of the metal-basis change).
    coords, charge, mult = _SYSTEMS["Cu"]
    control = (
        _control(charge, mult, "none")
        .replace("metal_basisset=def2-TZVP\n", "")
        .replace("implicit_solvation_model=CPCM\nsolvent=water\n", "")
    )
    inputs = _run_main(tmp_path / "fukui", control, coords)
    for name, inp in inputs.items():
        assert "NewGTO" not in inp, name
        assert "None" not in inp, name


# The organic inputs as the code before this change wrote them.
_ORGANIC_SP = {
    "neutral": "! B3LYP def2-SVP D3BJ RIJCOSX def2/J CPCM(water) PModel\n",
    "anion": "! UKS B3LYP def2-SVP D3BJ RIJCOSX def2/J CPCM(water) PModel\n",
    "cation": "! UKS B3LYP def2-SVP D3BJ RIJCOSX def2/J CPCM(water) PModel\n",
}


def test_organic_inputs_are_byte_identical(tmp_path):
    control = _control(0, 1, "ZORA")
    inputs = _run_main(tmp_path / "fukui", control, _FORMALDEHYDE)
    classic = _classic_initial(tmp_path / "classic", control, _FORMALDEHYDE)
    assert inputs["pre-OPT"] == classic
    for name in _STATES:
        inp = inputs[name]
        assert inp.startswith(_ORGANIC_SP[name]), name
        assert "NewGTO" not in inp, name
        assert inp.split("* xyz", 1)[1].split("\n", 1)[1] == _FORMALDEHYDE + "\n*\n", name
