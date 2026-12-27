"""The first coordination sphere is tagged by one rule in every input writer.

``first_coordination_sphere_metal_basisset=yes`` gives the donors of a metal
the per-atom metal basis. The one exception: a job that carries ZORA, X2C or
DKH, whose metal basis is a SARC-type set defined for heavy elements only
(ORCA stops on a light donor). Such a job needs a 4d/5d/4f metal under a
relativistic relativity line (utils.first_sphere_takes_the_metal_basis).

Before, the classic initial and ESD writers left the sphere out whenever
CONTROL said ZORA, also for a 3d metal written without any Hamiltonian,
while the OCCUPIER writers (classic and OPI) never left it out, also giving
SARC to the donors of Pd under ZORA. The CO2 coordinator writes the
relativity value on its own "!" line, for a 3d metal too, and reads that
line: its Cu job under ZORA runs ZORA and keeps its sphere out.

Here a Cu ammine under ZORA, under none and with no relativity line (the
template's ZORA, as a run reads it) gets the same tags from every writer,
and a Pd ammine under ZORA gets its metal basis on Pd and nothing on any
donor from all of them. The writers are the classic initial, the OCCUPIER
writer at module level and the one run_OCCUPIER defines for itself, the
OPI OCCUPIER decision, the ESD writer, the ESD OPI atoms, the CO2
coordinator and the three Fukui single points.

Every writer gets the CONTROL read the way a run reads it and the bases its
own run hands it: resolve_level_of_theory for the classic, OCCUPIER
(run_OCCUPIER) and ESD writers, metal_basisset as given for the CO2
coordinator, the raw keys for the OPI OCCUPIER adapter. The metal's basis
value is checked, not only that it has one. The OPI OCCUPIER writer itself
needs OPI (the CI "OPI tests" job); its pure tagging decision is checked
everywhere.
"""

from __future__ import annotations

import re
from pathlib import Path
from unittest import mock

import pytest

from delfin import cli_fukui, utils
from delfin.config import _load_template_defaults, parse_control_text, with_template_relativity

# [M(NH3)4]n+, square planar, built from ideal distances (no crystal data).
_AMMINE = """\
{M}   0.000000   0.000000   0.000000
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

# the ground-state multiplicity of [M(NH3)4]2+
_MULT = {"Cu": 2, "Pd": 1}

_RELATIVITY_LINES = {"ZORA": "relativity=ZORA\n", "none": "relativity=none\n", "no line": ""}


def _sphere_control_text(relativity: str, mult: int = 2) -> str:
    return (
        "functional=PBE0\nmain_basisset=def2-SVP\nmetal_basisset=def2-TZVP\n"
        "aux_jk=def2/J\nri_jkx=RIJCOSX\ndisp_corr=D4\n"
        # the *_rel keys every CONTROL from the template carries
        "main_basisset_rel=ZORA-def2-SVP\nmetal_basisset_rel=SARC-ZORA-TZVP\naux_jk_rel=SARC/J\n"
        "implicit_solvation_model=\nsolvent=\ninitial_guess=PModel\n"
        "first_coordination_sphere_metal_basisset=yes\n"
        "method=classic\nPAL=2\nmaxcore=1000\ncharge=2\n"
        f"multiplicity_0={mult}\n"
        + _RELATIVITY_LINES[relativity]
    )


def _sphere_config(relativity: str) -> dict:
    """The CONTROL as a run reads it: template keys, then the file, relativity filled."""
    template = {k: v for k, v in _load_template_defaults().items()
                if k != "relativity"}
    return with_template_relativity({**template, **parse_control_text(_sphere_control_text(relativity))})


def _sphere_tags(lines) -> list:
    """(element, per-atom basis or '') of every atom line."""
    out = []
    for line in lines:
        parts = line.split()
        if len(parts) < 4 or not re.match(r"^[A-Z][a-z]?$", parts[0]):
            continue
        basis = re.search(r'NewGTO\s+"([^"]+)"', line)
        out.append((parts[0], basis.group(1) if basis else ""))
    return out


def _sphere_geometry_lines(inp_text: str) -> list:
    lines = inp_text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.lstrip().lower().startswith("* xyz"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "*")
    return lines[start + 1:end]


def _ammine_atoms(metal: str):
    return [(ln.split()[0], tuple(float(v) for v in ln.split()[1:4]))
            for ln in _AMMINE.format(M=metal).splitlines()]


# ---- the writers ------------------------------------------------------------

def _sphere_classic_initial(tmp_path: Path, metal: str, config: dict) -> list:
    from delfin.xyz_io import read_and_modify_file_1

    start = tmp_path / "start.txt"
    start.write_text(_AMMINE.format(M=metal) + "\n", encoding="utf-8")
    out = tmp_path / "initial.inp"
    main, metal_basis, _rel, _aux = utils.resolve_level_of_theory([metal], config)
    read_and_modify_file_1(str(start), str(out), 2, 2, "", [metal], metal_basis, main, dict(config), "")
    return _sphere_tags(_sphere_geometry_lines(out.read_text(encoding="utf-8")))


def _sphere_occupier(tmp_path: Path, metal: str, config: dict) -> list:
    from delfin.occupier import read_and_modify_file_OCCUPIER

    stage = tmp_path / "occupier"
    stage.mkdir(exist_ok=True)
    body = _AMMINE.format(M=metal)
    (stage / "input0.xyz").write_text(f"{len(body.splitlines())}\n\n{body}\n", encoding="utf-8")
    # the bases run_OCCUPIER resolves and hands its writer (occupier.py, resolve_level_of_theory)
    main, metal_basis, _rel, _aux = utils.resolve_level_of_theory([metal], config)
    read_and_modify_file_OCCUPIER(0, "input.inp", 2, 2, "", [metal], metal_basis, main,
                                  dict(config), "", work_dir=stage)
    return _sphere_tags(_sphere_geometry_lines((stage / "input.inp").read_text(encoding="utf-8")))


def _run_occupier_nested_writer():
    """The writer run_OCCUPIER defines for itself and runs every FoB through.

    It is a nested function, so it is lifted from run_OCCUPIER's source with
    the helpers and constants defined next to it (functions and UPPER_CASE
    assignments of run_OCCUPIER's body) and run against the module's globals.
    """
    import ast
    import inspect
    import textwrap

    import delfin.occupier as occupier

    body = ast.parse(textwrap.dedent(inspect.getsource(occupier.run_OCCUPIER))).body[0].body

    def _upper_target(node) -> bool:
        targets = node.targets if isinstance(node, ast.Assign) else [node.target]
        return all(isinstance(t, ast.Name) and t.id.isupper() for t in targets)

    keep = [node for node in body
            if isinstance(node, ast.FunctionDef)
            or (isinstance(node, (ast.Assign, ast.AnnAssign)) and _upper_target(node))]
    namespace = dict(vars(occupier))
    exec(compile(ast.Module(body=keep, type_ignores=[]), occupier.__file__, "exec"), namespace)
    return namespace["read_and_modify_file_OCCUPIER"]


def _sphere_run_occupier(tmp_path: Path, metal: str, config: dict, monkeypatch) -> list:
    stage = tmp_path / "run_occupier"
    stage.mkdir()
    body = _AMMINE.format(M=metal)
    (stage / "input0.xyz").write_text(f"{len(body.splitlines())}\n\n{body}\n", encoding="utf-8")
    monkeypatch.chdir(stage)   # this writer reads and writes in the stage's cwd
    main, metal_basis, _rel, _aux = utils.resolve_level_of_theory([metal], config)
    _run_occupier_nested_writer()(0, "input.inp", 2, 2, "", [metal], metal_basis, main,
                                  dict(config), "")
    return _sphere_tags(_sphere_geometry_lines((stage / "input.inp").read_text(encoding="utf-8")))


def _sphere_occupier_opi_decision(metal: str, config: dict) -> list:
    from delfin.tools.occupier_opi import _atom_appends, _fob_newgto_from_control

    atoms = _ammine_atoms(metal)
    _main, metal_basis, _rel, _aux = utils.resolve_level_of_theory(
        [metal], config, config.get("main_basisset"), config.get("metal_basisset"))
    newgto = _fob_newgto_from_control(atoms, [metal], metal_basis, dict(config))
    appends = _atom_appends(atoms, newgto, [metal], dict(config))
    return _sphere_tags(f"{el} 0 0 0 {append or ''}" for (el, _c), append in zip(atoms, appends))


def _sphere_esd(metal: str, config: dict) -> list:
    from delfin.esd_input_generator import _apply_esd_newgto

    _main, metal_basis, _rel, _aux = utils.resolve_level_of_theory([metal], config)
    lines = [ln + "\n" for ln in _AMMINE.format(M=metal).splitlines()]
    return _sphere_tags(_apply_esd_newgto(lines, found_metals=[metal], metal_basisset=metal_basis,
                                          config=dict(config)))


def _sphere_esd_opi(tmp_path: Path, metal: str, config: dict) -> list:
    from delfin.tools.esd_opi import _inline_atoms

    esd = tmp_path / "ESD"
    esd.mkdir()
    body = _AMMINE.format(M=metal)
    (esd / "S0.xyz").write_text(f"{len(body.splitlines())}\n\n{body}\n", encoding="utf-8")
    fake_opi = {"Atom": lambda sym, coordinates, append_str: (sym, append_str)}
    _main, metal_basis, _rel, _aux = utils.resolve_level_of_theory([metal], config)
    atoms = _inline_atoms(fake_opi, esd, "S0.xyz", [metal], metal_basis, dict(config))
    return _sphere_tags(f"{el} 0 0 0 {append or ''}" for el, append in atoms)


def _sphere_co2_keywords(config: dict) -> str:
    from delfin.co2.CO2_Coordinator6 import build_orca_keywords

    return build_orca_keywords(config, "SP")


def _sphere_co2(metal: str, config: dict) -> list:
    from ase import Atoms

    from delfin.co2.CO2_Coordinator6 import _format_geometry_lines

    atoms = _ammine_atoms(metal)
    ase_atoms = Atoms([el for el, _c in atoms], positions=[c for _el, c in atoms])
    # its own keyword line: the CO2 coordinator writes relativity as given
    keywords = _sphere_co2_keywords(config)
    # the CO2 coordinator passes its CONTROL's metal_basisset as given
    return _sphere_tags(_format_geometry_lines(ase_atoms, keywords, config.get("metal_basisset"),
                                               dict(config), None))


def _sphere_fake_run_orca(inp_path, out_path, *args, **kwargs):
    atoms = [ln.split() for ln in _sphere_geometry_lines(Path(inp_path).read_text(encoding="utf-8"))]
    rows = "".join(f"{i:4d} {a[0]:<2s}   :    0.000000\n" for i, a in enumerate(atoms))
    Path(out_path).write_text(
        "-----------------------\nMULLIKEN ATOMIC CHARGES\n-----------------------\n"
        f"{rows}Sum of atomic charges:    0.0000000\n", encoding="utf-8")
    return True


def _sphere_fukui(tmp_path: Path, metal: str, relativity: str) -> dict:
    work = tmp_path / "fukui"
    work.mkdir()
    (work / "CONTROL.txt").write_text(_sphere_control_text(relativity, _MULT[metal]), encoding="utf-8")
    (work / "input.txt").write_text(_AMMINE.format(M=metal) + "\n", encoding="utf-8")
    with mock.patch("delfin.orca.run_orca", side_effect=_sphere_fake_run_orca):
        assert cli_fukui.main(["--workdir", str(work), "--skip-cubes"]) == 0
    return {name: _sphere_tags(_sphere_geometry_lines(
                (work / name / f"{name}.inp").read_text(encoding="utf-8")))
            for name in ("neutral", "anion", "cation")}


def _sphere_every_writer(tmp_path: Path, metal: str, relativity: str, monkeypatch) -> dict:
    config = _sphere_config(relativity)
    found = {
        "classic initial": _sphere_classic_initial(tmp_path, metal, config),
        "OCCUPIER": _sphere_occupier(tmp_path, metal, config),
        "OCCUPIER in run_OCCUPIER": _sphere_run_occupier(tmp_path, metal, config, monkeypatch),
        "OCCUPIER OPI": _sphere_occupier_opi_decision(metal, config),
        "ESD": _sphere_esd(metal, config),
        "ESD OPI": _sphere_esd_opi(tmp_path, metal, config),
        "CO2": _sphere_co2(metal, config),
    }
    found.update({f"Fukui {k}": v for k, v in _sphere_fukui(tmp_path, metal, relativity).items()})
    return found


# ---- the rule ---------------------------------------------------------------

@pytest.mark.parametrize("relativity", ["ZORA", "none", "no line"])
def test_a_3d_metal_and_its_donors_get_the_metal_basis_in_every_writer(tmp_path, relativity, monkeypatch):
    expected = [(el, "def2-TZVP" if el in ("Cu", "N") else "") for el, _c in _ammine_atoms("Cu")]
    metal_only = [(el, "def2-TZVP" if el == "Cu" else "") for el, _c in _ammine_atoms("Cu")]
    # The CO2 coordinator writes the relativity value on its own "!" line,
    # for a 3d metal too: under ZORA (or the template's ZORA) its Cu job
    # carries ZORA, so the same rule leaves its sphere out.
    co2_runs_zora = "ZORA" in _sphere_co2_keywords(_sphere_config(relativity)).split()
    assert co2_runs_zora is (relativity != "none")
    for writer, tags in _sphere_every_writer(tmp_path, "Cu", relativity, monkeypatch).items():
        if writer == "CO2" and co2_runs_zora:
            assert tags == metal_only, writer
        else:
            assert tags == expected, writer


def test_the_donors_of_a_heavy_metal_under_zora_get_no_sarc_in_any_writer(tmp_path, monkeypatch):
    # The metal keeps the basis its writer resolves: metal_basisset_rel in
    # every DELFIN writer. Two writers take metal_basisset as given: the CO2
    # coordinator (its own CONTROL keys) and, so far, the OPI OCCUPIER adapter
    # (resolved from the raw keys; pr/mixed-metal-zora-basis-2612 moves it to
    # resolve_level_of_theory like run_OCCUPIER).
    as_given = {"CO2", "OCCUPIER OPI"}
    for writer, tags in _sphere_every_writer(tmp_path, "Pd", "ZORA", monkeypatch).items():
        expected = "def2-TZVP" if writer in as_given else "SARC-ZORA-TZVP"
        assert tags[0] == ("Pd", expected), writer
        assert all(basis == "" for _el, basis in tags[1:]), (writer, tags)


def test_the_rule_needs_a_hamiltonian_in_the_job():
    zora, none = _sphere_config("ZORA"), _sphere_config("none")
    assert utils.first_sphere_takes_the_metal_basis(["Cu"], zora)
    assert utils.first_sphere_takes_the_metal_basis(["Pd"], none)
    assert not utils.first_sphere_takes_the_metal_basis(["Pd"], zora)
    assert not utils.first_sphere_takes_the_metal_basis(["Fe", "Ru"], zora)
    assert utils.first_sphere_takes_the_metal_basis([], zora)


@pytest.mark.parametrize("metal, relativity", [("Cu", "ZORA"), ("Cu", "no line"), ("Pd", "ZORA")])
def test_the_opi_occupier_writer_tags_like_its_decision(tmp_path, metal, relativity):
    pytest.importorskip("opi")
    from delfin.tools.occupier_opi import write_occupier_fob_opi_input

    config = _sphere_config(relativity)
    path = write_occupier_fob_opi_input(
        work_dir=tmp_path / "opi", config=config, charge=2, multiplicity=2, PAL=2, maxcore=1000,
        solvent="", found_metals=[metal], from_index=1, base_name="input", atoms=_ammine_atoms(metal),
    )
    written = _sphere_tags(_sphere_geometry_lines(Path(path).read_text(encoding="utf-8")))
    assert written == _sphere_occupier_opi_decision(metal, config)
    if metal == "Pd":
        # The OPI OCCUPIER adapter still takes metal_basisset as given (see
        # the as_given set above); pr/mixed-metal-zora-basis-2612 moves it to
        # resolve_level_of_theory, and only then does it match run_OCCUPIER.
        assert written[0] == ("Pd", "def2-TZVP")
        assert all(basis == "" for _el, basis in written[1:])
    else:
        assert written == _sphere_occupier(tmp_path, metal, config)
