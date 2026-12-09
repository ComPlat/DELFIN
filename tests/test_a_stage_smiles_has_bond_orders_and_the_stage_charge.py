"""A SMILES derived from coordinates has bond orders and the known charge.

Input: atom lists from coordinates -- CO2, benzene, the anonymised neutral
Fe(py)2Cl2 fixture -- and calculation folders whose stages declare their
charge in ``* xyz <charge> <mult>`` (initial.xyz: DELFIN_Data.json
``metadata.charge``).

Output:
* a metal-free molecule gets real bond orders: CO2 is ``O=C=O`` and
  benzene ``c1ccccc1`` (compared canonically), not the connectivity-only
  ``[O][C][O]`` / ``[H][C]1[C]([H])...`` the metal-kept fallback wrote;
  the same holds for ``get_smiles`` when a run has no ``input.smiles``;
* a radical ion (odd electron count) is written at its own charge with one
  unpaired electron;
* the SMILES net formal charge equals the structure's charge: neutral
  Fe(py)2Cl2 is net 0 (it was ``[Cl-]<-[Fe](->[Cl-])...``, net -2), its
  oxidised stage net +1;
* ``state_geometries`` carries each stage's charge and the exported stage
  SMILES uses it.
"""

from __future__ import annotations

import json
import os

import pytest

Chem = pytest.importorskip("rdkit.Chem")

from delfin.analysis import results_overview as ro  # noqa: E402
from delfin.dashboard import tab_results_overview as tab  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures",
                       "results_overview", "fe_bispy_cl2")

CO2 = [("C", 0.0, 0.0, 0.0), ("O", 1.16, 0.0, 0.0), ("O", -1.16, 0.0, 0.0)]


def _benzene():
    import math
    atoms = []
    for k in range(6):
        ang = math.radians(60 * k)
        atoms.append(("C", 1.39 * math.cos(ang), 1.39 * math.sin(ang), 0.0))
    for k in range(6):
        ang = math.radians(60 * k)
        atoms.append(("H", 2.48 * math.cos(ang), 2.48 * math.sin(ang), 0.0))
    return atoms


def _canon(smiles):
    return Chem.CanonSmiles(smiles)


def _read(smiles):
    """The SMILES as a Mol; a dative metal graph is read unsanitised."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        mol.UpdatePropertyCache(strict=False)
    return mol


def _net_and_unpaired(smiles):
    mol = _read(smiles)
    assert mol is not None, smiles
    return (sum(a.GetFormalCharge() for a in mol.GetAtoms()),
            sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()))


def _fe_atoms():
    return ro._parse_xyz(FIXTURE)


def _xyz_text(atoms):
    lines = [str(len(atoms)), "test geometry"]
    lines += [f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, x, y, z in atoms]
    return "\n".join(lines) + "\n"


def _inp_text(atoms, charge, mult):
    lines = ["! PBE0 def2-SVP OPT", f"* xyz {charge} {mult}"]
    lines += [f"  {s} {x:.6f} {y:.6f} {z:.6f}" for s, x, y, z in atoms]
    return "\n".join(lines + ["*"]) + "\n"


def test_co2_and_benzene_get_real_bond_orders():
    co2 = ro._smiles_from_atoms(CO2)
    benzene = ro._smiles_from_atoms(_benzene())
    assert co2 and _canon(co2) == _canon("O=C=O"), co2
    assert benzene and _canon(benzene) == _canon("c1ccccc1"), benzene


def test_get_smiles_falls_back_to_bond_orders_for_a_metal_free_run(tmp_path):
    d = tmp_path / "benzene_run"
    d.mkdir()
    (d / "initial.xyz").write_text(_xyz_text(_benzene()), encoding="utf-8")
    (d / "DELFIN_Data.json").write_text(
        json.dumps({"metadata": {"charge": 0}}), encoding="utf-8")
    smiles = ro.get_smiles(str(d))
    assert smiles and _canon(smiles) == _canon("c1ccccc1"), smiles


@pytest.mark.parametrize("charge", [-1, 1])
def test_a_radical_ion_is_written_at_its_own_charge(charge):
    smiles = ro._smiles_from_atoms(_benzene(), charge=charge)
    assert smiles, "no SMILES for the benzene radical ion"
    assert _net_and_unpaired(smiles) == (charge, 1), smiles


@pytest.mark.parametrize("charge", [0, 1, -1])
def test_the_complex_smiles_carries_the_complex_charge(charge):
    smiles = ro._smiles_from_atoms(_fe_atoms(), charge=charge)
    assert smiles, "no SMILES for Fe(py)2Cl2"
    net, _unpaired = _net_and_unpaired(smiles)
    assert net == charge, smiles
    mol = _read(smiles)
    symbols = sorted(a.GetSymbol() for a in mol.GetAtoms())
    assert symbols.count("Fe") == 1 and symbols.count("Cl") == 2, smiles


def _staged_run(tmp_path):
    d = tmp_path / "fe_run"
    d.mkdir()
    atoms = _fe_atoms()
    (d / "initial.xyz").write_text(_xyz_text(atoms), encoding="utf-8")
    (d / "DELFIN_Data.json").write_text(
        json.dumps({"metadata": {"charge": 0, "multiplicity": 5}}),
        encoding="utf-8")
    (d / "ox_step_1.inp").write_text(_inp_text(atoms, 1, 6), encoding="utf-8")
    # The optimised red_step_1.xyz is the geometry; the charge still comes
    # from the stage's own input.
    (d / "red_step_1.inp").write_text(_inp_text(atoms, -1, 4),
                                      encoding="utf-8")
    (d / "red_step_1.xyz").write_text(_xyz_text(atoms), encoding="utf-8")
    return str(d)


def test_state_geometries_carry_each_stages_charge(tmp_path):
    charges = {e["stage"]: e["charge"]
               for e in ro.state_geometries(_staged_run(tmp_path))}
    assert charges == {"S0": 0, "ox_step_1": 1, "red_step_1": -1}, charges


@pytest.mark.parametrize("stage,charge", [("ox_step_1", 1),
                                          ("red_step_1", -1)])
def test_the_exported_stage_smiles_has_the_stage_charge(tmp_path, stage,
                                                        charge):
    smiles = tab._stage_smiles(_staged_run(tmp_path), "SMILES " + stage)
    assert smiles, f"no SMILES for {stage}"
    assert _net_and_unpaired(smiles)[0] == charge, smiles
