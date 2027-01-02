"""The ORCA inputs every DELFIN writer produces under each relativity value.

``tests/fixtures/relativity_golden/`` holds the inputs the writers produced
on the commit that introduced this module (the base the relativity work
started from). ``tests/test_relativity_inputs_match_the_golden_bytes.py``
writes them again with the current code and compares byte for byte, so a
change to the relativity policy cannot alter an existing CONTROL's inputs
without the golden changing in the same pull request; the intended changes
are listed with their reason in ``EXPECTED_CHANGES.md`` next to the files.

The matrix: the relativity values a CONTROL could hold before the work
(none, ZORA, X2C, DKH, DKH2) x eight small systems (metal-free, 3d, 4d,
5d, 3d+4d, 4f, 5f, a 4d metal with an iodide) x the writers (classic
initial/OPT/FREQ, OCCUPIER, OCCUPIER OPI, ESD states and rates, ESD OPI,
Fukui, thermodynamics, the CO2 hand-over and its single point), with the
template CONTROL; two more CONTROL variants (first coordination sphere on,
*_rel bases set to non-template values) on the classic, OCCUPIER and ESD
S0 writers for the 4d and the 3d+4d systems.

Regenerate (by hand only, never in CI)::

    python -m tests.support.relativity_golden --write

No ORCA is run; the OPI writers need the ``opi`` package.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path
from typing import Callable, Dict, List, Tuple

REPO = Path(__file__).resolve().parents[2]
GOLDEN_DIR = REPO / "tests" / "fixtures" / "relativity_golden"

RELATIVITIES = ("none", "ZORA", "X2C", "DKH", "DKH2")

# [M(NH3)4]n+ and friends from ideal distances (no crystal data); the
# writers read only element and position.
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
{X}"""

_LAST_AMMINE = """\
N    0.000000  -2.030000   0.000000
H    0.470000  -2.400000   0.820000
H    0.470000  -2.400000  -0.820000
H   -0.950000  -2.400000   0.000000"""

# name -> (coordinates, charge, multiplicity, metals)
SYSTEMS: Dict[str, Tuple[str, int, int, List[str]]] = {
    "organic": ("""\
C    0.000000   0.000000   0.000000
O    0.000000   0.000000   1.210000
H    0.000000   0.940000  -0.580000
H    0.000000  -0.940000  -0.580000""", 0, 1, []),
    "Fe": (_AMMINE.format(M="Fe", X=_LAST_AMMINE), 2, 1, ["Fe"]),
    "Ru": (_AMMINE.format(M="Ru", X=_LAST_AMMINE), 2, 1, ["Ru"]),
    "Pt": (_AMMINE.format(M="Pt", X=_LAST_AMMINE), 2, 1, ["Pt"]),
    "FeRu": ("""\
Fe   0.000000   0.000000   0.000000
Ru   2.800000   0.000000   0.000000
Cl   1.400000   1.600000   0.000000
Cl   1.400000  -1.600000   0.000000
Cl  -2.200000   0.000000   0.000000
Cl   5.050000   0.000000   0.000000""", 0, 1, ["Fe", "Ru"]),
    "Gd": ("""\
Gd   0.000000   0.000000   0.000000
Cl   2.500000   0.000000   0.000000
Cl  -1.250000   2.165000   0.000000
Cl  -1.250000  -2.165000   0.000000""", 0, 8, ["Gd"]),
    "U": ("""\
U    0.000000   0.000000   0.000000
F    2.000000   0.000000   0.000000
F   -2.000000   0.000000   0.000000
F    0.000000   2.000000   0.000000
F    0.000000  -2.000000   0.000000
F    0.000000   0.000000   2.000000
F    0.000000   0.000000  -2.000000""", 0, 1, ["U"]),
    "RuI": (_AMMINE.format(M="Ru", X="I    0.000000  -2.700000   0.000000"), 1, 1, ["Ru"]),
}

# name -> CONTROL values on top of the template
VARIANTS: Dict[str, Dict[str, str]] = {
    "template": {},
    "first_sphere": {"first_coordination_sphere_metal_basisset": "yes"},
    "rel_set": {"main_basisset_rel": "ZORA-def2-TZVP", "metal_basisset_rel": "SARC-ZORA-TZVPP",
                "aux_jk_rel": "AutoAux"},
}
VARIANT_SYSTEMS = ("Ru", "FeRu")
VARIANT_WRITERS = ("classic_opt", "occupier", "esd_S0")


def control(relativity: str, variant: str = "template") -> dict:
    """The shipped template's values, as a run reads them, with ``relativity``."""
    from delfin.config import _load_template_defaults

    config = {
        **_load_template_defaults(),
        "PAL": 4,
        "maxcore": 1000,
        "maxiter": 125,
        "solvent": "",
        "implicit_solvation_model": "",
        "relativity": relativity,
    }
    config.update(VARIANTS[variant])
    return config


def _xyz_file(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"{len(body.splitlines())}\n\n{body}\n", encoding="utf-8")
    return path


def _bases(metals, config):
    """What the pipeline hands a writer (cli.py: resolve_level_of_theory)."""
    from delfin import utils

    main, metal, _rel, _aux = utils.resolve_level_of_theory(list(metals), config)
    return main, metal


# ---- the writers: each (work dir, system, config) -> {file name: text} ------

def _classic(kind: str):
    def write(work: Path, system: str, config: dict) -> Dict[str, str]:
        from delfin import xyz_io

        body, charge, mult, metals = SYSTEMS[system]
        main, metal = _bases(metals, config)
        out = work / f"{kind}.inp"
        if kind == "freq":
            src = _xyz_file(work / "start.xyz", body)
            xyz_io.read_xyz_and_create_input3(str(src), str(out), charge, mult, "", metals,
                                              metal, main, dict(config), "")
        else:
            src = work / "start.txt"
            src.write_text(body + "\n", encoding="utf-8")
            fn = xyz_io.read_and_modify_file if kind == "opt" else xyz_io.read_and_modify_file_1
            fn(str(src), str(out), charge, mult, "", metals, metal, main, dict(config), "")
        return {out.name: out.read_text(encoding="utf-8")}
    return write


def _occupier(work: Path, system: str, config: dict) -> Dict[str, str]:
    from delfin.occupier import read_and_modify_file_OCCUPIER

    body, charge, mult, metals = SYSTEMS[system]
    _xyz_file(work / "input0.xyz", body)
    main, metal = _bases(metals, config)
    read_and_modify_file_OCCUPIER(0, "input.inp", charge, mult, "", metals, metal, main,
                                  dict(config), "", work_dir=work)
    return {"occupier.inp": (work / "input.inp").read_text(encoding="utf-8")}


def _occupier_opi(work: Path, system: str, config: dict) -> Dict[str, str]:
    from delfin.tools.occupier_opi import write_occupier_fob_opi_input

    body, charge, mult, metals = SYSTEMS[system]
    atoms = [(ln.split()[0], tuple(float(v) for v in ln.split()[1:4])) for ln in body.splitlines()]
    path = write_occupier_fob_opi_input(
        work_dir=work / "opi", config=dict(config), charge=charge, multiplicity=mult, PAL=4,
        maxcore=1000, solvent="", found_metals=metals, from_index=1, base_name="input",
        atoms=atoms)
    return {"occupier_opi.inp": Path(path).read_text(encoding="utf-8")}


def _esd_dir(work: Path, system: str) -> Path:
    body = SYSTEMS[system][0]
    esd = work / "ESD"
    for name in ("S0.xyz", "S1.xyz", "T1.xyz"):
        _xyz_file(esd / name, body)
    # the S0 state reads the run's start geometry from the working directory
    (work / "start.txt").write_text(body + "\n", encoding="utf-8")
    return esd


def _esd(job: str):
    def write(work: Path, system: str, config: dict) -> Dict[str, str]:
        from delfin import esd_input_generator as esd_gen

        _body, charge, _mult, metals = SYSTEMS[system]
        esd = _esd_dir(work, system)
        main, metal = _bases(metals, config)
        args = (esd, charge, "", metals, main, metal, dict(config))
        if job in ("S0", "S1", "T1"):
            path = esd_gen.create_state_input(job, *args)
        elif job == "isc":
            path = esd_gen.create_isc_input("S1>T1", *args, trootssl=0)
        elif job == "ic":
            path = esd_gen.create_ic_input("S1>S0", *args)
        elif job == "fluor":
            path = esd_gen.create_fluor_input(*args)
        else:
            path = esd_gen.create_phosp_input(*args)
        return {f"esd_{job}.inp": (work / Path(path)).read_text(encoding="utf-8")}
    return write


def _esd_opi(job: str):
    def write(work: Path, system: str, config: dict) -> Dict[str, str]:
        from delfin.tools import esd_opi

        _body, charge, _mult, metals = SYSTEMS[system]
        esd = _esd_dir(work, system)
        main, metal = _bases(metals, config)
        common = dict(out_dir=work / "opi_out", charge=charge, solvent="", metals=metals,
                      main_basisset=main, metal_basisset=metal, config=dict(config))
        if job == "isc":
            path = esd_opi.write_esd_rate_opi_input(esd, kind="isc", pair="S1>T1", trootssl=0,
                                                    **common)
        else:
            path = esd_opi.write_esd_state_opi_input(esd, state=job, **common)
        return {f"esd_opi_{job}.inp": (work / Path(path)).read_text(encoding="utf-8")}
    return write


def _fukui(work: Path, system: str, config: dict) -> Dict[str, str]:
    from delfin import cli_fukui

    body, charge, mult, metals = SYSTEMS[system]
    out = {}
    for job in ("SP", "OPT"):
        out[f"fukui_{job.lower()}.inp"] = cli_fukui._build_orca_input(
            job_type=job, charge=charge, mult=mult, coords=body + "\n", config=dict(config),
            found_metals=metals)
    return out


def _stability(work: Path, system: str, config: dict) -> Dict[str, str]:
    from delfin.stability_constant import build_orca_input

    body, charge, mult, metals = SYSTEMS[system]
    src = work / "complex.xyz"
    src.write_text(body + "\n", encoding="utf-8")
    out = work / "stability.inp"
    build_orca_input(dict(config), src, out, charge, mult, metals, "")
    return {out.name: out.read_text(encoding="utf-8")}


def _co2(work: Path, system: str, config: dict) -> Dict[str, str]:
    from ase import Atoms

    from delfin.co2 import CO2_Coordinator6 as co2
    from delfin.co2.chain_setup import _build_co2_control

    body, charge, mult, metals = SYSTEMS[system]
    text = _build_co2_control(charge, mult, "", {k: str(v) for k, v in config.items()
                                                 if not k.startswith("_")})
    args = {}
    for line in text.splitlines():
        if "=" in line and not line.startswith("#"):
            key, value = line.split("=", 1)
            args[key.strip()] = value.strip()
    metal = metals[0]
    metal_basis = co2._def2_bases_without_a_hamiltonian(args, metal, args.get("metal_basisset"))
    keywords = co2.build_orca_keywords(args, "SP")
    rows = [ln.split() for ln in body.splitlines()]
    atoms = Atoms([r[0] for r in rows], positions=[tuple(float(v) for v in r[1:4]) for r in rows])
    out = work / "co2"
    out.mkdir()
    co2.write_orca_sp_input(atoms, str(out / "g.xyz"), str(out), orca_keywords=keywords,
                            charge=charge, multiplicity=mult, PAL=4, maxcore=1000, tag="sp",
                            metal_symbol=metal, metal_basis=metal_basis, control_args=args)
    return {"co2_CONTROL.txt": text, "co2_sp.inp": (out / "sp.inp").read_text(encoding="utf-8")}


WRITERS: Dict[str, Callable[[Path, str, dict], Dict[str, str]]] = {
    "classic_opt": _classic("opt"),
    "classic_initial": _classic("initial"),
    "classic_freq": _classic("freq"),
    "occupier": _occupier,
    "occupier_opi": _occupier_opi,
    "esd_S0": _esd("S0"),
    "esd_S1": _esd("S1"),
    "esd_T1": _esd("T1"),
    "esd_isc": _esd("isc"),
    "esd_ic": _esd("ic"),
    "esd_fluor": _esd("fluor"),
    "esd_phosp": _esd("phosp"),
    "esd_opi_S0": _esd_opi("S0"),
    "esd_opi_isc": _esd_opi("isc"),
    "fukui": _fukui,
    "stability": _stability,
    "co2": _co2,
}
OPI_WRITERS = frozenset({"occupier_opi", "esd_opi_S0", "esd_opi_isc"})
# the CO2 hand-over takes one metal; the relativity values of the chain
# (relativity=none and ZORA) are the ones it is checked for
CO2_SYSTEMS = ("Fe", "Ru", "Pt")
CO2_RELATIVITIES = ("none", "ZORA")


def golden_cases():
    """(relative golden path stem, writer, system, relativity, variant)."""
    for relativity in RELATIVITIES:
        for system in SYSTEMS:
            for writer in WRITERS:
                if writer == "co2" and (system not in CO2_SYSTEMS
                                        or relativity not in CO2_RELATIVITIES):
                    continue
                yield f"template/{relativity}/{system}/{writer}", writer, system, relativity, "template"
        for variant in ("first_sphere", "rel_set"):
            for system in VARIANT_SYSTEMS:
                for writer in VARIANT_WRITERS:
                    yield f"{variant}/{relativity}/{system}/{writer}", writer, system, relativity, variant


def _without_the_work_dir(text: str, work: Path) -> str:
    return text.replace(str(work), "<WORK>")


def write_every_golden_case(skip_opi: bool = False, only_opi: bool = False) -> Dict[str, str]:
    """{relative file path: text} for every case (OPI writers left out, or only
    they written, on request)."""
    import logging
    import os

    logging.disable(logging.CRITICAL)
    here = os.getcwd()
    try:
        out: Dict[str, str] = {}
        for stem, writer, system, relativity, variant in golden_cases():
            if skip_opi and writer in OPI_WRITERS:
                continue
            if only_opi and writer not in OPI_WRITERS:
                continue
            with tempfile.TemporaryDirectory(prefix="relgold_") as tmp:
                work = Path(tmp)
                # every writer runs in its own directory, as in a run (the
                # ESD S0 state reads start.txt from the working directory)
                os.chdir(work)
                try:
                    written = WRITERS[writer](work, system, control(relativity, variant))
                finally:
                    os.chdir(here)
                for name, text in written.items():
                    out[f"{stem}/{name}"] = _without_the_work_dir(text, work)
        return out
    finally:
        logging.disable(logging.NOTSET)


def read_goldens() -> Dict[str, str]:
    return {str(p.relative_to(GOLDEN_DIR)): p.read_text(encoding="utf-8")
            for p in sorted(GOLDEN_DIR.rglob("*"))
            if p.is_file() and p.name != "EXPECTED_CHANGES.md"}


def write_goldens(files: Dict[str, str]) -> None:
    for rel, text in files.items():
        path = GOLDEN_DIR / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="rewrite the golden files")
    parser.add_argument("--only", default="", help="write only paths containing this text")
    args = parser.parse_args(argv)
    files = write_every_golden_case()
    if args.only:
        files = {k: v for k, v in files.items() if args.only in k}
    if args.write:
        write_goldens(files)
        print(f"wrote {len(files)} files under {GOLDEN_DIR}")
        return 0
    goldens = read_goldens()
    differ = sorted(k for k in files if goldens.get(k) != files[k])
    for rel in differ:
        print("differs:", rel)
    print(f"{len(files)} files, {len(differ)} differ")
    return 1 if differ else 0


if __name__ == "__main__":
    sys.exit(main())
