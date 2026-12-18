"""MANTA finishes [Co(NH3)6]3+ in deterministic mode, and nothing else changes.

The hexammine, given as [NH3+][Co-3]([NH3+])([NH3+])([NH3+])([NH3+])[NH3+],
took about four minutes on a loaded 384-core node and more than five on eight
cores (Submit tab, MANTA / Convert / Convert+UFF).  Every random-coordinate ETKDG
attempt on it is rejected at the first minimisation: RDKit's 1-4 bounds from a
donor across the metal to the hydrogens of another donor ([3.10, 3.97] A) fit no
octahedron (cis 2.6 A, trans 4.5 A).  The legacy pool therefore comes back
empty, the single-structure fallback (``single_structure.smiles_to_xyz``) runs
its ETKDG seed sweep, and in deterministic mode that sweep ran its 20 seeds one
after another with no limit: 20 x 10 conformers x the full attempt budget, all
for nothing.

The fix does not touch what the sweep computes: the seeds run side by side on
private copies of the molecule and their conformers are added in seed order,
so every build gives the same bytes as before (shown on an 82-system sample
with tools/split_identity.py).  Only the wall time shrinks to about one seed's.

Fast tests: the side-by-side sweep gives exactly the sequential sweep's
conformers and ids, its seeds really run at the same time, and the deterministic
conversion takes it (the non-deterministic one keeps its timed loop).
Slow tests: the hexammine itself.
"""
from __future__ import annotations

import os
import threading
import time

import numpy as np
import pytest

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from delfin.manta import single_structure as ss  # noqa: E402
from delfin.manta.converter_flags import _TOP_LEVEL_SEEDS  # noqa: E402
from delfin.manta.mol_prep import _prepare_mol_for_embedding  # noqa: E402

HEXAMMINE = "[NH3+][Co-3]([NH3+])([NH3+])([NH3+])([NH3+])[NH3+]"
CISPLATIN = "[NH3+][Pt-2](Cl)(Cl)[NH3+]"


def _sequential_sweep(mol, seeds, num_confs):
    """The sweep as it ran before: one seed after another on the shared molecule."""
    ids = []
    for seed in seeds:
        p = AllChem.ETKDGv3()
        p.randomSeed = seed
        p.useRandomCoords = True
        p.enforceChirality = False
        p.clearConfs = False
        ids.extend(AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=p))
    return list(ids)


def _conformer_positions(mol, ids):
    return [mol.GetConformer(int(i)).GetPositions() for i in ids]


@pytest.mark.parametrize("make", [
    pytest.param(lambda: _prepare_mol_for_embedding(CISPLATIN), id="cisplatin"),
    pytest.param(lambda: Chem.AddHs(Chem.MolFromSmiles("OCC(O)CN1CCOCC1")), id="organic"),
])
def test_the_side_by_side_sweep_gives_the_sequential_conformers(make):
    seeds = list(_TOP_LEVEL_SEEDS)
    sequential, side_by_side = make(), make()
    assert sequential is not None and side_by_side is not None
    ids_seq = _sequential_sweep(sequential, seeds, 3)
    ids_new = ss._etkdg_seed_sweep(side_by_side, seeds, 3)
    assert ids_seq, "the reference sweep embedded nothing; pick a molecule that embeds"
    assert ids_new == ids_seq
    for a, b in zip(_conformer_positions(sequential, ids_seq),
                    _conformer_positions(side_by_side, ids_new)):
        assert np.array_equal(a, b)


def test_the_side_by_side_sweep_adds_after_the_conformers_already_there():
    mol = _prepare_mol_for_embedding(CISPLATIN)
    ref = Chem.Mol(mol)
    _sequential_sweep(ref, [7], 2)            # two conformers already on the molecule
    _sequential_sweep(mol, [7], 2)
    ids_seq = _sequential_sweep(ref, [42, 31], 3)
    ids_new = ss._etkdg_seed_sweep(mol, [42, 31], 3)
    assert ids_new == ids_seq
    assert mol.GetNumConformers() == ref.GetNumConformers()
    for a, b in zip(_conformer_positions(ref, ids_seq), _conformer_positions(mol, ids_new)):
        assert np.array_equal(a, b)


@pytest.mark.skipif((os.cpu_count() or 1) < 2, reason="needs two cores")
def test_the_seeds_of_the_sweep_run_at_the_same_time(monkeypatch):
    # Each embedding waits until a second one is in flight.  Run one after
    # another, the first would wait for ever (here: until the barrier gives up).
    barrier = threading.Barrier(2, timeout=60)
    passed = []

    def embed_waits_for_a_partner(mol, numConfs=1, params=None):
        barrier.wait()
        passed.append(params.randomSeed)
        return []

    monkeypatch.setattr(AllChem, "EmbedMultipleConfs", embed_waits_for_a_partner)
    monkeypatch.setattr(ss, "DELFIN_MAX_THREAD_WORKERS", 64)
    mol = _prepare_mol_for_embedding(CISPLATIN)
    assert ss._etkdg_seed_sweep(mol, [11, 12], 3) == []
    assert sorted(passed) == [11, 12]


@pytest.mark.parametrize("deterministic", ["1", "0"])
def test_only_the_deterministic_conversion_takes_the_side_by_side_sweep(monkeypatch, deterministic):
    calls = []
    original = ss._etkdg_seed_sweep

    def recorded(mol, seeds, num_confs):
        seeds = list(seeds)
        calls.append((len(seeds), num_confs))
        return original(mol, seeds, num_confs)

    monkeypatch.setattr(ss, "_etkdg_seed_sweep", recorded)
    monkeypatch.setenv("DELFIN_DETERMINISTIC", deterministic)
    xyz, err = ss.smiles_to_xyz(CISPLATIN, apply_uff=False)
    assert err is None and xyz
    if deterministic == "1":
        assert len(calls) == 1
    else:
        assert calls == []


# --------------------------------------------------------------------------
# The hexammine itself.  Each test builds the real molecule: slow.
# --------------------------------------------------------------------------

@pytest.mark.slow
@pytest.mark.skipif((os.cpu_count() or 1) < 2, reason="needs two cores")
def test_the_hexammine_conversion_runs_its_seeds_side_by_side(monkeypatch):
    """Convert / Convert+UFF in deterministic mode: the 20 doomed seeds overlap
    instead of queueing (before: one embedding of the 25-atom complex in flight
    at a time, 224 s on a loaded node; after: 12 s there)."""
    in_flight = [0]
    most = [0]
    lock = threading.Lock()
    real = AllChem.EmbedMultipleConfs

    def counted(mol, *args, **kwargs):
        heavy = mol.GetNumAtoms() >= 25
        if heavy:
            with lock:
                in_flight[0] += 1
                most[0] = max(most[0], in_flight[0])
        try:
            return real(mol, *args, **kwargs)
        finally:
            if heavy:
                with lock:
                    in_flight[0] -= 1

    monkeypatch.setattr(AllChem, "EmbedMultipleConfs", counted)
    monkeypatch.setenv("DELFIN_DETERMINISTIC", "1")
    t0 = time.monotonic()
    first, err1 = ss.smiles_to_xyz(HEXAMMINE, apply_uff=True)
    seconds = time.monotonic() - t0
    second, err2 = ss.smiles_to_xyz(HEXAMMINE, apply_uff=True)
    assert err1 is None and err2 is None
    assert first == second
    assert most[0] >= 2, f"the seeds still ran one after another ({seconds:.0f} s)"


@pytest.mark.slow
@pytest.mark.timeout(1800)
def test_manta_builds_the_hexammine_and_twice_the_same():
    """The MANTA button / delfin-manta: the champion build, deterministic, in its
    own subprocess as every entry point runs it.  It finishes within the
    subprocess budget and gives the same frames twice."""
    from delfin.cli_manta import _ALL_ISOMERS, construction_env
    from delfin.common.manta_build import build_isomers_isolated

    kwargs = {"max_isomers": _ALL_ISOMERS, "collapse_label_variants": False,
              "include_binding_mode_isomers": True, "apply_uff": True,
              "deterministic": True, "quality_mode": "extreme"}
    env = construction_env("champion")
    runs = []
    for _ in range(2):
        frames, error = build_isomers_isolated(HEXAMMINE, kwargs, timeout=600, env=env)
        assert error is None, error
        runs.append(frames)
    assert runs[0], "no frames"
    assert runs[0] == runs[1]
    for xyz, _label in runs[0]:
        atoms = [ln for ln in xyz.splitlines() if ln.strip()]
        if atoms[0].strip().isdigit():
            atoms = atoms[2:]
        assert len(atoms) == 25                     # Co + 6 N + 18 H
