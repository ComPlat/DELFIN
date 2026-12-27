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

import logging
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

# [Eu(H2O)3]3+: a 4f metal, f6 septet.
_EU = """\
Eu   0.000000   0.000000   0.000000
O    2.400000   0.000000   0.000000
H    2.980000   0.770000   0.000000
H    2.980000  -0.770000   0.000000
O   -1.200000   2.078461   0.000000
H   -2.156836   2.195563   0.000000
H   -0.823164   2.966563   0.000000
O   -1.200000  -2.078461   0.000000
H   -0.823164  -2.966563   0.000000
H   -2.156836  -2.195563   0.000000"""

# [(NH3)Fe...Ru(NH3)]2+: a 3d and a 4d metal together (class 'mixed').
_FE_RU = """\
Fe   0.000000   0.000000   0.000000
N   -2.000000   0.000000   0.000000
H   -2.370000   0.470000   0.820000
H   -2.370000   0.470000  -0.820000
H   -2.370000  -0.950000   0.000000
Ru   3.000000   0.000000   0.000000
N    5.140000   0.000000   0.000000
H    5.510000   0.470000   0.820000
H    5.510000   0.470000  -0.820000
H    5.510000  -0.950000   0.000000"""

# name -> (coordinates, charge, multiplicity of the reference state)
_SYSTEMS = {
    "Cu": (_CU, 2, 2),
    "Ru": (_RU, 2, 1),
    "Pt": (_PT, 0, 1),
    "Eu": (_EU, 3, 7),
    "FeRu": (_FE_RU, 2, 1),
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
# A 3d-only system stays non-relativistic whatever CONTROL says; a 4d/5d/4f
# metal (alone or next to a 3d one) takes the *_rel keys under ZORA/DKH.
# With relativity=none it takes main_basisset, metal_basisset and aux_jk,
# with the def2-ECP on its atom line (utils.relativity_none_uses_def2_ecp).
_HEAVY_LEVEL = {
    "ZORA": ("ZORA", "ZORA-def2-SVP", "SARC/J"),
    "DKH": ("DKH", "DKH-def2-SVP", "SARC/J"),
    "none": ("", "def2-SVP", "def2/J"),
}

# The tag each metal's atom line carries under relativity=none: def2-TZVP,
# and the def2-ECP only on a metal that has one (Ru, Pt, Eu; not Fe or Cu).
_ECP = 'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'
_NONE_METAL_TAGS = {
    "Cu": {"Cu": 'NewGTO "def2-TZVP" end'},
    "Ru": {"Ru": _ECP},
    "Pt": {"Pt": _ECP},
    "Eu": {"Eu": _ECP},
    "FeRu": {"Fe": 'NewGTO "def2-TZVP" end', "Ru": _ECP},
}
_EXPECTED = {
    (name, rel): ("", "def2-SVP", "def2/J") if name == "Cu" else _HEAVY_LEVEL[rel]
    for name in _SYSTEMS for rel in _HEAVY_LEVEL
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
@pytest.mark.parametrize("metal", ["Cu", "Ru", "Pt", "Eu", "FeRu"])
def test_every_fukui_input_has_the_classic_level_of_theory(tmp_path, metal, rel):
    coords, charge, mult = _SYSTEMS[metal]
    control = _control(charge, mult, rel)
    classic = _bang(_classic_initial(tmp_path / "classic", control, coords))
    assert _bang_level(classic) == _EXPECTED[(metal, rel)]

    classic_tags = _atom_tags(_classic_initial(tmp_path / "classic_tags", control, coords))
    if rel == "none":
        assert {el: tag for el, tag in classic_tags if tag} == _NONE_METAL_TAGS[metal]

    inputs = _run_main(tmp_path / "fukui", control, coords)
    # the pre-OPT is an initial.inp: the whole bang line is the classic one
    assert _bang(inputs["pre-OPT"]) == classic
    for name in ("pre-OPT", *_STATES):
        # every atom carries the classic per-atom basis, def2-ECP included
        assert _atom_tags(inputs[name]) == classic_tags, name
    for name in _STATES:
        bang = _bang(inputs[name])
        assert _bang_level(bang) == _EXPECTED[(metal, rel)], name
        assert _level_tokens(bang) == _level_tokens(classic), name


def _atom_tags(inp_text: str) -> list:
    """(element, per-atom basis tag) of every atom line of the geometry."""
    lines = inp_text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("* xyz"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "*")
    return [(ln.split()[0], ("NewGTO" + ln.split("NewGTO", 1)[1]).strip() if "NewGTO" in ln else "")
            for ln in lines[start + 1:end]]


def test_fukui_under_none_on_pd_writes_def2_with_the_ecp_and_the_note(tmp_path, caplog):
    from delfin import utils

    utils._RELATIVITY_NOTES_LOGGED.clear()
    caplog.set_level(logging.INFO)
    pd = _RU.replace("Ru ", "Pd ")
    inputs = _run_main(tmp_path / "fukui", _control(2, 1, "none"), pd)
    for name, inp in inputs.items():
        assert _bang_level(_bang(inp)) == ("", "def2-SVP", "def2/J"), name
        assert _atom_tags(inp)[0] == ("Pd", _ECP), name
        assert "ZORA" not in inp and "SARC" not in inp, name
    notes = [r.getMessage() for r in caplog.records if "relativity=none" in r.getMessage()]
    assert any("def2-ECP" in n and "Pd" in n for n in notes), notes
    settings = _result(tmp_path / "fukui")["orca_settings"]
    assert (settings["basis"], settings["metal_basis"], settings["relativity"]) == \
        ("def2-SVP", "def2-TZVP", "")


@pytest.mark.parametrize("metal", ["Ru", "Pt", "Eu", "FeRu"])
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


# ---------------------------------------------------------------------------
# Provenance: fukui_result.json, the log and the dashboard panel name the
# level of theory the inputs were actually written with.
# ---------------------------------------------------------------------------

def _result(workdir: Path) -> dict:
    import json

    return json.loads((workdir / "fukui_result.json").read_text(encoding="utf-8"))


def _level_records(caplog) -> list:
    return [r.getMessage() for r in caplog.records
            if r.name == "delfin.cli_fukui" and r.getMessage().startswith("Fukui level of theory")]


def test_result_records_the_resolved_level_of_theory(tmp_path, caplog):
    from delfin.dashboard import molecule_viewer as mv

    caplog.set_level(logging.INFO, logger="delfin.cli_fukui")
    coords, charge, mult = _SYSTEMS["Ru"]
    _run_main(tmp_path / "fukui", _control(charge, mult, "ZORA"), coords)
    settings = _result(tmp_path / "fukui")["orca_settings"]
    assert settings["basis"] == "ZORA-def2-SVP"
    assert settings["relativity"] == "ZORA"
    assert settings["aux_basis"] == "SARC/J"
    assert settings["metal_basis"] == "SARC-ZORA-TZVP"
    assert settings["metal_basis_on"] == "Ru"
    assert settings["functional"] == "B3LYP"
    # the log names the same level of theory
    (line,) = _level_records(caplog)
    assert "ZORA-def2-SVP" in line and "SARC-ZORA-TZVP on Ru" in line and "ZORA" in line
    # the dashboard panel shows it
    html = mv._build_fukui_table_html(_result(tmp_path / "fukui"))
    for shown in ("basis=ZORA-def2-SVP", "relativity=ZORA", "aux_basis=SARC/J",
                  "metal_basis=SARC-ZORA-TZVP", "metal_basis_on=Ru"):
        assert shown in html, shown
    assert "basis=def2-SVP" not in html


def test_result_records_the_typed_basis(tmp_path):
    coords, charge, mult = _SYSTEMS["Ru"]
    _run_main(tmp_path / "fukui", _control(charge, mult, "ZORA"), coords,
              ["--basis", "def2-TZVP"])
    settings = _result(tmp_path / "fukui")["orca_settings"]
    assert settings["basis"] == "def2-TZVP"
    assert settings["relativity"] == "ZORA"
    assert settings["metal_basis"] == "SARC-ZORA-TZVP"


def test_organic_result_records_no_metal_basis(tmp_path):
    from delfin.dashboard import molecule_viewer as mv

    _run_main(tmp_path / "fukui", _control(0, 1, "ZORA"), _FORMALDEHYDE)
    settings = _result(tmp_path / "fukui")["orca_settings"]
    assert settings["basis"] == "def2-SVP"
    assert settings["relativity"] == ""
    assert settings["aux_basis"] == "def2/J"
    assert settings["metal_basis"] == "" and settings["metal_basis_on"] == ""
    html = mv._build_fukui_table_html(_result(tmp_path / "fukui"))
    assert "metal_basis" not in html and "relativity=" not in html


# ---------------------------------------------------------------------------
# An explicit non-relativistic main basis next to a heavy metal is warned
# about once; the behaviour does not change.
# ---------------------------------------------------------------------------

def _basis_warnings(caplog) -> list:
    return [r.getMessage() for r in caplog.records
            if r.name == "delfin.cli_fukui" and r.levelno == logging.WARNING
            and "main basis" in r.getMessage()]


def test_explicit_basis_on_a_heavy_metal_is_warned_once(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger="delfin.cli_fukui")
    coords, charge, mult = _SYSTEMS["Ru"]
    _run_main(tmp_path / "fukui", _control(charge, mult, "ZORA"), coords,
              ["--basis", "def2-TZVP"])
    (msg,) = _basis_warnings(caplog)
    assert "def2-TZVP" in msg and "ZORA-def2-SVP" in msg


@pytest.mark.parametrize("metal,args", [("Ru", ()), ("Cu", ("--basis", "def2-TZVP"))])
def test_no_basis_warning_without_explicit_heavy_mismatch(tmp_path, caplog, metal, args):
    caplog.set_level(logging.INFO, logger="delfin.cli_fukui")
    coords, charge, mult = _SYSTEMS[metal]
    _run_main(tmp_path / "fukui", _control(charge, mult, "ZORA"), coords, list(args))
    assert _basis_warnings(caplog) == []


# ---------------------------------------------------------------------------
# The dashboard path gives no --basis unless the user set one.
# ---------------------------------------------------------------------------

def test_dashboard_without_fukui_basis_passes_no_basis(monkeypatch, tmp_path):
    from delfin.dashboard import local_runner

    monkeypatch.setenv("DELFIN_PAL", "4")
    monkeypatch.setenv("DELFIN_MAXCORE", "3000")
    for key in ("DELFIN_FUKUI_INPUT", "DELFIN_FUKUI_SCHEME", "DELFIN_FUKUI_PRE_OPT",
                "DELFIN_FUKUI_SKIP_CUBES", "DELFIN_FUKUI_FUNCTIONAL", "DELFIN_FUKUI_BASIS",
                "DELFIN_FUKUI_DISPERSION", "DELFIN_FUKUI_SOLVATION", "DELFIN_FUKUI_SOLVENT"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "input.txt").write_text(_RU + "\n", encoding="utf-8")
    with mock.patch("delfin.cli_fukui.main", return_value=0) as fukui_main:
        assert local_runner._run_mode("fukui") == 0
    args = fukui_main.call_args[0][0]
    assert "--basis" not in args
    assert cli_fukui._build_parser().parse_args(args).basis is None


@pytest.mark.parametrize("metal", ["Pt", "FeRu"])
def test_a_control_without_metal_basisset_rel_gives_one_metal_basis_in_every_input(tmp_path, metal):
    # The pre-OPT and the three single points read the CONTROL the same way
    # (read_control_file, as classic): a key the file lacks comes from the
    # template in every input, not only in the pre-OPT.
    coords, charge, mult = _SYSTEMS[metal]
    control = _control(charge, mult, "ZORA").replace("metal_basisset_rel=SARC-ZORA-TZVP\n", "")
    assert "metal_basisset_rel" not in control
    classic_tags = _atom_tags(_classic_initial(tmp_path / "classic", control, coords))
    heavy = [tag for el, tag in classic_tags if el in ("Pt", "Ru")]
    assert heavy and all(tag == 'NewGTO "SARC-ZORA-TZVP" end' for tag in heavy), classic_tags
    inputs = _run_main(tmp_path / "fukui", control, coords)
    for name, inp in inputs.items():
        assert _atom_tags(inp) == classic_tags, name
