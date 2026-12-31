"""Conformers: several geometries for one molecule, and one number out.

A measurement on one embedded conformer is one sample of a quantity that
depends on the geometry, and for the first hyperpolarisability it is the
sample that moves most: a push-pull chromophore with a rotatable bridge has
conformers whose beta differ by more than many isosteric replacements do.
This module is the smallest honest answer to that -- a deterministic
ensemble of conformers, one directory each, and a stated rule for turning
several numbers into one.

NOT built here: a thermal average. Weighting conformers by a Boltzmann
factor needs the energy of each conformer from the SAME method that
measures the property, and the measurement seam returns the property alone.
The combinations offered here (highest, lowest, mean, median) are each a
statement about the ensemble that a reader can check against the
per-conformer numbers the run record keeps, and none of them claims to be a
population average. The force-field energies used to ORDER the conformers
are not used to weight them for the same reason: MMFF is not the method the
property is measured with.
"""

from __future__ import annotations

import math
from pathlib import Path
from statistics import fmean, median

from rdkit import Chem
from rdkit.Chem import AllChem

from .molecule import mol_from_smiles
from .types import OracleFailure

__all__ = ["COMBINATIONS", "DEFAULT_PRUNE_RMS", "combine",
           "embed_conformers", "xyz_block"]

#: The seed every embedding in this package uses. Fixed, because a search
#: that cannot be repeated measures nothing: the same SMILES must give the
#: same geometry on the same RDKit, in this run and in the one that checks
#: it.
EMBED_SEED = 0xF00D

#: Heavy-atom RMSD (angstrom) under which two embedded conformers count as
#: the same geometry. Pruning happens during embedding, so asking for ten
#: conformers of a rigid molecule yields the few it really has instead of
#: ten copies of one, and the ensemble costs what it is worth.
DEFAULT_PRUNE_RMS = 0.5

#: How an ensemble of numbers becomes one number. Each is a different
#: question: "max" asks what the best accessible conformer can do (the one
#: a selector that keeps the highest is really selecting on), "mean" and
#: "median" ask what a conformer of this molecule typically gives, and
#: "min" is the pessimistic bound.
COMBINATIONS = {"max": max, "min": min, "mean": fmean, "median": median}


def combine(values, how: str) -> float:
    """One number from *values*, by the rule *how*."""
    rule = COMBINATIONS.get(how)
    if rule is None:
        offered = ", ".join(sorted(COMBINATIONS))
        raise ValueError(
            f"unknown conformer combination {how!r}; choose from {offered}")
    numbers = [float(value) for value in values]
    if not numbers:
        raise ValueError(
            "an empty ensemble has no value to combine: every conformer "
            "either failed or was never measured")
    return float(rule(numbers))


def xyz_block(mol, conf_id: int = -1) -> str:
    """The xyz text for *mol*, from conformer *conf_id* (default: its own).

    The one writer both the single geometry and the ensemble use, so an
    ensemble member and a lone conformer are written by the same code.
    """
    conf = mol.GetConformer(conf_id)
    lines = [str(mol.GetNumAtoms()), ""]
    for index, atom in enumerate(mol.GetAtoms()):
        pos = conf.GetAtomPosition(index)
        lines.append(f"{atom.GetSymbol():2s} {pos.x:12.6f} {pos.y:12.6f} "
                     f"{pos.z:12.6f}")
    return "\n".join(lines) + "\n"


def _ordered_by_force_field(mol, ids: list[int]) -> list[int]:
    """*ids* ordered by force-field energy, lowest first.

    The order makes the ensemble READABLE -- the first conformer of a run
    is its relaxed, lowest-energy member -- and nothing more. It does NOT
    make an ensemble of two a prefix of an ensemble of eight: asking for
    more conformers samples more of the surface, and a lower one found
    there takes first place (measured: pentane, and the dibutylamino
    chromophore, give a different first geometry at two and at eight). An
    ensemble is a sample at its own size, and two sizes are two samples.

    MMFF is tried first and UFF second. RDKit reports "no parameters for
    this molecule" as an OUTCOME CODE in each result, not as an exception:
    ``MMFFOptimizeMoleculeConfs`` answers ``(-1, -1.0)`` per conformer for
    a molecule it cannot parameterise. Reading that -1.0 as an energy
    ordered every such molecule by a tie of sentinels and skipped the UFF
    fallback that would have worked (measured on B(O)O, which UFF
    parameterises and relaxes to -0.1616 kcal/mol). So the status code is
    read, and a force field that did not converge for every conformer is
    not used for the order.

    When neither force field answers, the embedding order is kept, which is
    deterministic as well -- it is the seed that decides it.
    """
    attempts = ((AllChem.MMFFHasAllMoleculeParams,
                 AllChem.MMFFOptimizeMoleculeConfs),
                (AllChem.UFFHasAllMoleculeParams,
                 AllChem.UFFOptimizeMoleculeConfs))
    for has_params, optimise in attempts:
        try:
            if not has_params(mol):
                continue
            results = optimise(mol, maxIters=400)
        except (ValueError, RuntimeError):
            continue
        energies = []
        for position, outcome in enumerate(results):
            if position >= len(ids):
                break
            status, energy = int(outcome[0]), float(outcome[1])
            if status != 0 or not math.isfinite(energy):
                energies = []
                break
            energies.append((energy, ids[position]))
        if energies:
            return [conf_id for _, conf_id in sorted(energies)]
    return list(ids)


def embed_conformers(key: str, root: Path, stem: str, *, count: int,
                     prune_rms: float = DEFAULT_PRUNE_RMS) -> list[Path]:
    """Embed up to *count* conformers of canonical *key* under *root*.

    One directory per conformer, for the reason one directory per structure
    exists: xtb and the response programs write their restart and output
    files into the directory they run in, and two conformers of one
    molecule sharing a directory would have the second start from the
    first one's restart file.

    Returns the geometries lowest-force-field-energy first. Fewer than
    *count* paths means the molecule has fewer distinct conformers than
    were asked for at this pruning threshold, which is a fact about the
    molecule and not a failure.
    """
    if int(count) < 1:
        raise ValueError("an ensemble needs at least one conformer")
    mol = mol_from_smiles(key)
    if mol is None:
        raise OracleFailure(f"{key!r} is not a molecule")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = EMBED_SEED
    params.pruneRmsThresh = float(prune_rms)
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=int(count),
                                          params=params))
    if not ids:
        raise OracleFailure(f"{key!r} could not be embedded in 3D")
    paths = []
    for rank, conf_id in enumerate(_ordered_by_force_field(mol, ids), start=1):
        folder = Path(root) / f"conformer_{rank:02d}"
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"{stem}.xyz"
        path.write_text(xyz_block(mol, conf_id), encoding="utf-8")
        paths.append(path)
    return paths
