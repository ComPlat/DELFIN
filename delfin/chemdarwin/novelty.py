"""Novelty and spread: how far a molecule is from what a run has seen.

A run that selects on the property alone walks downhill into one family and
reports the best member of it. Two measurements keep that visible, and a
selector can act on them:

``novelty(smiles, seen, k)``
    the mean Tanimoto DISTANCE to the k nearest molecules already seen --
    the novelty metric of novelty search (Lehman and Stanley 2011), where
    the archive is everything the run has looked at rather than a set of
    behaviours. Nothing seen yet means nothing to be like: novelty is 1.

``spread(smiles)``
    the mean and the smallest pairwise distance in a set, with the number
    of distinct Bemis-Murcko scaffolds (Bemis and Murcko 1996) beside it.

The fingerprint is ECFP4 (Morgan, radius 2, 2048 bits; Rogers and Hahn
2010) and the distance is 1 - Tanimoto, because that is the pair every
published diversity selection in this area is measured with, including the
MaxMin picker (Ashton et al. 2002) that :func:`maxmin_order` calls.

One limit, measured and worth stating: the Bemis-Murcko scaffold of a
donor-bridge-acceptor chromophore is the bare core. 4-dimethylamino-4'-
nitrostilbene and 4-diethylamino-4'-cyanostilbene both reduce to
``C(=C\\c1ccccc1)/c1ccccc1`` -- the scaffold count is blind to exactly the
substitution that moves the hyperpolarisability. It is the coarse number
here; the distance is the fine one.

NOT built here: a chemical-space embedding (UMAP, t-SNE), a scaffold tree,
or a diversity measure over 3D shape. Those are a different kind of claim
and would need their own evidence.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Sequence

from rdkit import DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.SimDivFilters import rdSimDivPickers

from .molecule import canonical, mol_from_smiles

__all__ = [
    "DEFAULT_NEIGHBOURS",
    "FINGERPRINT_BITS",
    "FINGERPRINT_RADIUS",
    "distance",
    "maxmin_order",
    "novelty",
    "scaffold",
    "spread",
]

#: ECFP4: radius 2 over 2048 bits.
FINGERPRINT_RADIUS = 2
FINGERPRINT_BITS = 2048

#: How many nearest neighbours the novelty metric averages over. Fifteen in
#: the original novelty search; five here, because a ChemDarwin population
#: is of that order and averaging over more than the run has seen turns the
#: metric into a mean distance to everything.
DEFAULT_NEIGHBOURS = 5

#: Above this many molecules, spread() samples pairs instead of walking all
#: of them: the pair count grows as the square, and a 2000-molecule space
#: would otherwise spend two million similarity calls on a report.
MAX_EXACT_SPREAD = 200

_GENERATOR = None


def _generator():
    """The one fingerprint generator, built on first use."""
    global _GENERATOR
    if _GENERATOR is None:
        _GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
            radius=FINGERPRINT_RADIUS, fpSize=FINGERPRINT_BITS)
    return _GENERATOR


@lru_cache(maxsize=4096)
def _fingerprint(smiles: str):
    """The ECFP4 bit vector, or None when the string is not a molecule.

    Cached: a run asks for the same molecule once per generation it
    survives, and the fingerprint is a pure function of the string, so the
    cache cannot make two runs differ.
    """
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None
    return _generator().GetFingerprint(mol)


@lru_cache(maxsize=4096)
def _identity(smiles: str) -> str:
    """The canonical form, or the string itself when it is not a molecule."""
    return canonical(smiles) or smiles


def distance(left: str, right: str) -> float:
    """1 - Tanimoto over ECFP4; 1.0 when either string is not a molecule.

    A string that does not parse is as far away as anything can be, which
    keeps it OUT of a diverse pick rather than making it the most novel
    thing in the run by accident.
    """
    a, b = _fingerprint(left), _fingerprint(right)
    if a is None or b is None:
        return 1.0
    return 1.0 - float(DataStructs.TanimotoSimilarity(a, b))


def novelty(smiles: str, seen: Sequence[str],
            k: int = DEFAULT_NEIGHBOURS) -> float:
    """The mean distance to the k nearest of *seen*, excluding *smiles*.

    An empty archive answers 1.0: with nothing to be like, everything is
    new. Fewer than k others average over what there is, because padding
    with the maximum would report a molecule as more novel the earlier in
    the run it appeared.
    """
    if int(k) < 1:
        raise ValueError(f"the neighbour count must be at least 1 (got {k})")
    mine = _fingerprint(smiles)
    if mine is None:
        return 1.0
    # Excluded by IDENTITY, not by spelling: the run hands this function
    # canonical strings, but the function is public and a caller with
    # "OCC" in the archive had ethanol counted as a zero-distance
    # neighbour of itself -- novelty 0.0 where an archive of one molecule
    # must answer 1.0. Identity is the canonical form, not the
    # fingerprint: two stereoisomers share a fingerprint and are not one
    # molecule.
    me = _identity(smiles)
    others = []
    for other in seen:
        if _identity(other) == me:
            continue
        fingerprint = _fingerprint(other)
        if fingerprint is not None:
            others.append(fingerprint)
    if not others:
        return 1.0
    similarities = DataStructs.BulkTanimotoSimilarity(mine, others)
    nearest = sorted(similarities, reverse=True)[:int(k)]
    return float(sum(1.0 - value for value in nearest) / len(nearest))


def scaffold(smiles: str) -> str:
    """The Bemis-Murcko scaffold as canonical SMILES.

    An acyclic molecule has none and answers the empty string; so does a
    string that is not a molecule. The caller counts distinct values, and
    the empty string is one of them -- "has no ring system" is a kind.
    """
    mol = mol_from_smiles(smiles)
    if mol is None:
        return ""
    try:
        core = MurckoScaffold.GetScaffoldForMol(mol)
    except (ValueError, RuntimeError):
        return ""
    if core is None:
        return ""
    from rdkit import Chem

    return Chem.MolToSmiles(core)


def maxmin_order(molecules: Sequence[str], count: int, *,
                 first: int = 0, seed: int = 0) -> list[int]:
    """Indices of *count* molecules picked to be as far apart as possible.

    The MaxMin picker: each further pick is the molecule whose nearest
    already-picked neighbour is furthest away. *first* names the index the
    pick starts from -- a caller that wants quality in the answer seeds it
    with the best-scoring molecule, and the spread is built around that one
    rather than around whatever the picker started with. Molecules that do
    not parse are left out, so the indices returned always name molecules.

    *seed* reaches RDKit's picker, where it decides the FIRST pick only.
    With *first* given, as every caller here gives it, the answer is fully
    determined by the molecules: measured over five seeds on a pool with
    tied distances, all five answered the same four molecules in the same
    order. The parameter is kept because a caller that does not name a
    first pick still needs it; it is not a source of variation for one
    that does.
    """
    usable = [index for index, smiles in enumerate(molecules)
              if _fingerprint(smiles) is not None]
    if not usable or int(count) < 1:
        return []
    fingerprints = [_fingerprint(molecules[index]) for index in usable]
    wanted = min(int(count), len(usable))
    start = first if first in usable else usable[0]
    picker = rdSimDivPickers.MaxMinPicker()
    picked = picker.LazyBitVectorPick(
        fingerprints, len(fingerprints), wanted,
        [usable.index(start)], int(seed))
    return [usable[position] for position in picked]


def spread(molecules: Sequence[str]) -> dict:
    """How far apart a set is: the distances and the scaffold count.

    Keys: ``molecules`` (how many parsed), ``scaffolds`` (distinct
    Bemis-Murcko cores, the empty one included), ``mean_distance`` and
    ``min_distance`` over the pairs, and ``pairs`` (how many were walked).
    One molecule has no pair, and both distances are then None: a set of
    one is not a set of zero spread, and reporting 0.0 said it was.
    """
    usable = [smiles for smiles in molecules
              if _fingerprint(smiles) is not None]
    cores = sorted({scaffold(smiles) for smiles in usable})
    out = {"molecules": len(usable), "scaffolds": len(cores),
           "mean_distance": None, "min_distance": None, "pairs": 0}
    if len(usable) < 2:
        return out
    step = 1 if len(usable) <= MAX_EXACT_SPREAD else (
        len(usable) // MAX_EXACT_SPREAD + 1)
    total = 0.0
    pairs = 0
    smallest = 1.0
    for position in range(0, len(usable) - 1, step):
        mine = _fingerprint(usable[position])
        rest = [_fingerprint(other) for other in usable[position + 1:]]
        for similarity in DataStructs.BulkTanimotoSimilarity(mine, rest):
            gap = 1.0 - float(similarity)
            total += gap
            pairs += 1
            smallest = min(smallest, gap)
    if not pairs:
        return out
    out["mean_distance"] = round(total / pairs, 6)
    out["min_distance"] = round(smallest, 6)
    out["pairs"] = pairs
    return out
