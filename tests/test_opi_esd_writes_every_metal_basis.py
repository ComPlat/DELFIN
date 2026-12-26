"""An OPI ESD job with two different metals names both metals' basis.

``esd_opi._new_basis_block`` builds one ``%basis`` block per metal
(an OPI ``BlockBasis`` holds one NewGTO). ``Input.add_blocks`` keeps one
block per type: OPI 2 the first, OPI 3 the last, so an {Fe, Cu} job
named one metal only. The jobs that carry no per-atom NewGTO (the
xyzfile jobs: the TDDFT check job after S0/T1 and the hybrid1 deltaSCF
second job) then ran the other metal with the main basis. Every such
job must name the same metals as the classic writer's ``%basis``.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytest.importorskip("opi")

import delfin.esd_input_generator as classic  # noqa: E402
from delfin.tools.esd_opi import split_jobs, write_esd_state_opi_input  # noqa: E402

_ATOMS = [
    ("Fe", (0.0, 0.0, 0.0)),
    ("N", (2.0, 0.0, 0.0)),
    ("Cu", (-2.6, 0.0, 0.0)),
    ("H", (2.5, 1.0, 0.0)),
    ("H", (2.5, -1.0, 0.0)),
    ("H", (0.0, 2.5, 1.0)),
]

_LOT = {
    "functional": "PBE0",
    "disp_corr": "D4",
    "ri_jkx": "RIJCOSX",
    "aux_jk": "def2/J",
    "main_basisset": "def2-SVP",
    "metal_basisset": "def2-TZVP",
    "first_coordination_sphere_metal_basisset": "no",
    "geom_opt": "OPT",
    "initial_guess": "PModel",
    "implicit_solvation_model": "CPCM",
    "solvent": "water",
    "PAL": 2,
    "maxcore": 1000,
    "ESD_frequency": "no",
    "NROOTS": 4,
    "TDDFT_TDA": "FALSE",
    "TDDFT_SOC": "FALSE",
    "print_MOs": "no",
}


def _basis_metals(job: str) -> list[str]:
    """Elements named by element-level NewGTO lines of %basis blocks."""
    return sorted(m.group(1) for m in re.finditer(
        r"^\s*newgto\s+([A-Za-z]+)\s", job, re.IGNORECASE | re.MULTILINE))


@pytest.fixture
def esd_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    body = "\n".join(f"{el} {x} {y} {z}" for el, (x, y, z) in _ATOMS)
    (tmp_path / "initial.xyz").write_text(f"{len(_ATOMS)}\nstart\n{body}\n")
    d = tmp_path / "esd"
    d.mkdir()
    for st in ("S0", "S1", "T1"):
        (d / f"{st}.xyz").write_text(f"{len(_ATOMS)}\n{st}\n{body}\n")
    return d


@pytest.mark.parametrize("state, modus", [
    ("S0", "TDDFT"),     # S0 job + S0 TDDFT check job
    ("T1", "TDDFT"),     # T1 job + T1 TDDFT check job
    ("S1", "hybrid1"),   # deltaSCF second job on the first job's geometry
])
def test_every_metal_basis_reaches_the_job(esd_dir, tmp_path, state, modus):
    config = {**_LOT, "ESD_modus": modus}
    kwargs = dict(state=state, charge=0, solvent="water", metals=["Fe", "Cu"],
                  main_basisset="def2-SVP", metal_basisset="def2-TZVP",
                  config=config)
    classic_text = Path(classic.create_state_input(esd_dir=esd_dir, **kwargs)).read_text()
    opi_text = Path(write_esd_state_opi_input(
        esd_dir=esd_dir, out_dir=tmp_path / "opi", **kwargs)).read_text()
    classic_jobs, opi_jobs = split_jobs(classic_text), split_jobs(opi_text)
    assert len(classic_jobs) == len(opi_jobs)
    with_basis = 0
    for c_job, o_job in zip(classic_jobs, opi_jobs):
        named = sorted(set(_basis_metals(o_job)))
        if _basis_metals(c_job):
            with_basis += 1
            assert named == ["Cu", "Fe"], o_job
        assert named in ([], ["Cu", "Fe"]), o_job
    assert with_basis, "no job of this case carries a %basis block"


def test_a_rate_job_names_both_metals_on_their_atoms(esd_dir, tmp_path):
    """Rate jobs write the geometry inline with per-atom NewGTO and add no
    %basis block; both metals keep their basis there."""
    from delfin.tools.esd_opi import write_esd_rate_opi_input

    text = Path(write_esd_rate_opi_input(
        esd_dir=esd_dir, out_dir=tmp_path / "opi", kind="isc", pair="S1>T1",
        charge=0, solvent="water", metals=["Fe", "Cu"],
        main_basisset="def2-SVP", metal_basisset="def2-TZVP",
        config={**_LOT, "ESD_modus": "TDDFT"}, trootssl=0)).read_text()
    for job in split_jobs(text):
        tagged = sorted(m.group(1) for m in re.finditer(
            r"^\s*([A-Z][a-z]?)\s+\S+\s+\S+\s+\S+\s+NewGTO\b", job, re.MULTILINE))
        assert tagged == ["Cu", "Fe"], job
        assert _basis_metals(job) == []
