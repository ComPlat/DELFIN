"""Second review of the ETKDG builder (H1, M2, L1, L2, L3 and the RDKit log nit).

H1: a salt or any multi-fragment SMILES is built fragment by fragment and the
fragments are placed apart: no atom pair between fragments closer than the
sum of their van der Waals radii, a fixed floor that no builder default can
lower.  A counter-ion sits at contact next to an opposite charge of its own.
M2: the time limit is one budget for the whole build and keeps what was
finished; a partial ensemble says so in its frame labels, as do the energy,
the force field and the stereo drops; ETKDG_CONFORMERS has an upper bound.
L1: the stereo gate drops a frame whose specified stereo changed.
L2: enhanced stereo (CXSMILES AND/OR groups) is refused, not read as absolute.
L3: frames carry their force-field energy, lowest first, and the pruning
keeps the lower-energy frame of a near-duplicate pair.
"""
import threading
import time

import numpy as np
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem, rdBase  # noqa: E402

from delfin.common import etkdg_builder as eb_etkdg  # noqa: E402
from delfin.common import external_builders as eb  # noqa: E402

SALTS = ("C[N+](C)(C)C.[Cl-]",
         "c1cc[nH+]cc1.Cc1ccc(S(=O)(=O)[O-])cc1",
         "CN(C)CCOC(c1ccccc1)c1ccccc1.Cl",
         "[NH4+].CC(=O)[O-]")
EICOSANE = "C" * 20


def _etkdg_xyz_rows_of(body):
    rows = [r.split() for r in body.splitlines() if r.strip()]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows])


def _etkdg_fragment_atoms_of(smiles):
    """Atom index sets of the fragments, in the builder's atom order (the
    canonical SMILES with explicit hydrogens)."""
    mol = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(smiles))))
    return [set(f) for f in Chem.GetMolFrags(mol)]


@pytest.mark.parametrize("smiles", SALTS)
def test_salt_fragments_are_placed_apart(smiles):
    frames, error = eb.build_frames("etkdg", smiles)
    assert error is None, error
    assert frames
    frags = _etkdg_fragment_atoms_of(smiles)
    assert len(frags) >= 2
    table = Chem.GetPeriodicTable()
    # the floor is the bare radii sum, never a builder default
    for body, _n, label in frames:
        symbols, xyz = _etkdg_xyz_rows_of(body)
        radii = np.array([table.GetRvdw(table.GetAtomicNumber(s)) for s in symbols])
        worst = np.inf
        for a in range(len(frags)):
            for b in range(a + 1, len(frags)):
                ia, ib = sorted(frags[a]), sorted(frags[b])
                d = np.linalg.norm(xyz[ia][:, None] - xyz[ib][None], axis=-1)
                need = radii[ia][:, None] + radii[ib][None]
                worst = min(worst, float((d - need).min()))
        assert worst >= -1e-6, (label, worst)


def test_a_salt_keeps_its_intra_fragment_geometry():
    frames, error = eb.build_frames("etkdg", "C[N+](C)(C)C.[Cl-]")
    assert error is None, error
    symbols, xyz = _etkdg_xyz_rows_of(frames[0][0])
    n = symbols.index("N")
    carbons = [i for i, s in enumerate(symbols) if s == "C"]
    d = np.linalg.norm(xyz[carbons] - xyz[n], axis=1)
    assert np.all((d > 1.4) & (d < 1.6)), d


def test_a_partial_ensemble_keeps_what_it_finished_and_says_so():
    frames, error = eb.build_frames("etkdg", EICOSANE, timeout=3)
    assert error is None, error
    assert frames, "a 3 s budget finished no conformer of eicosane"
    assert all("partial" in label for _b, _n, label in frames), frames[0][2]


def test_labels_carry_the_energy_and_the_force_field():
    frames, error = eb.build_frames("etkdg", "CC(=O)Oc1ccccc1C(=O)O")
    assert error is None, error
    assert all("kcal/mol" in label and "MMFF94s" in label for _b, _n, label in frames)
    frames, error = eb.build_frames("etkdg", "OB(O)c1ccccc1")   # no MMFF boron types
    assert error is None, error
    assert all("UFF" in label for _b, _n, label in frames), frames[0][2]


def test_frames_come_lowest_energy_first_and_the_lowest_survives_pruning(tmp_path):
    frames, extra = eb_etkdg.run_etkdg("COCCc1ccc(OCC(O)CNC(C)C)cc1", str(tmp_path))
    energies = [f["energy"] for f in frames]
    assert all(isinstance(e, float) for e in energies), energies[:3]
    assert energies == sorted(energies)
    assert energies[0] == pytest.approx(extra["energy_min"])


def test_the_prune_keeps_the_lower_energy_frame_of_a_duplicate_pair():
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    from rdkit.Chem import AllChem
    AllChem.EmbedMolecule(mol, randomSeed=7)
    twin = Chem.Conformer(mol.GetConformer(0))
    twin.SetId(1)
    mol.AddConformer(twin, assignId=False)
    # energy order hands conformer 1 in first: it must be the one kept
    assert eb_etkdg._prune_rmsd(mol, [1, 0], 0.1) == [1]


def test_the_stereo_gate_drops_a_mirrored_conformer():
    from rdkit.Chem import AllChem
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    reference = Chem.Mol(mol)
    AllChem.EmbedMultipleConfs(mol, numConfs=2, randomSeed=11)
    conf = mol.GetConformer(1)
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (-p.x, p.y, p.z))
    checked, dropped = eb_etkdg._drop_changed_stereo(mol, [0, 1], reference)
    assert checked == [0, 1]
    assert dropped == [1]


def test_a_build_whose_optimiser_mirrors_every_frame_keeps_none(monkeypatch, tmp_path):
    real = eb_etkdg._relax_etkdg_conformer

    def mirroring(mol, conf_id, setup):
        energy = real(mol, conf_id, setup)
        conf = mol.GetConformer(conf_id)
        for i in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-p.x, p.y, p.z))
        return energy

    monkeypatch.setattr(eb_etkdg, "_relax_etkdg_conformer", mirroring)
    frames, extra = eb_etkdg.run_etkdg("C[C@H](N)C(=O)O", str(tmp_path))
    assert frames == []
    assert extra["stereo_dropped"] == extra["n_optimised"] > 0
    assert "stereochemistry" in extra["error"]


def test_enhanced_stereo_is_refused(tmp_path):
    with pytest.raises(eb_etkdg.NotExpressible, match="enhanced stereo"):
        eb_etkdg.run_etkdg("C[C@H](N)C(=O)O |&1:1|", str(tmp_path))


def test_unspecified_stereo_is_sampled_both_ways(tmp_path):
    frames, _extra = eb_etkdg.run_etkdg("CC(N)C(=O)O", str(tmp_path), {"conformers": 40})
    mol = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles("CC(N)C(=O)O"))))
    seen = set()
    for f in frames:
        probe = Chem.Mol(mol)
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, xyz in enumerate(f["coords"]):
            conf.SetAtomPosition(i, xyz)
        probe.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(probe)
        seen.add(Chem.MolToSmiles(Chem.RemoveHs(probe)))
    assert len(seen) == 2, seen


def test_the_build_leaves_rdkit_logging_as_it_found_it(tmp_path):
    rdBase.EnableLog("rdApp.error")
    try:
        eb_etkdg.run_etkdg("CCO", str(tmp_path))
        status = rdBase.LogStatus()
        assert "rdApp.error:enabled" in status, status
    finally:
        rdBase.EnableLog("rdApp.error")


def test_a_cancelled_in_process_build_ends_early():
    from delfin.common import build_registry
    done = {}

    def run():
        with build_registry.owned_by("etkdg-cancel-test"):
            t0 = time.monotonic()
            done["result"] = eb.build_frames("etkdg", EICOSANE,
                                             environ={"ETKDG_CONFORMERS": "2000"})
            done["seconds"] = time.monotonic() - t0

    worker = threading.Thread(target=run)
    worker.start()
    time.sleep(1.5)
    ended = build_registry.cancel("etkdg-cancel-test")
    worker.join(60)
    assert not worker.is_alive()
    assert ended == 1
    frames, error = done["result"]
    assert frames == [] and error and "stopped" in error, error
    assert done["seconds"] < 30


@pytest.mark.parametrize("value, ok", [("2000", True), ("2001", False), ("100000", False)])
def test_etkdg_conformers_has_an_upper_bound(value, ok):
    from delfin.common.control_validator import validate_control_config
    config = {"SMILES": "CC", "charge": 0, "method": "classic", "ETKDG_CONFORMERS": value}
    if ok:
        assert validate_control_config(config)["ETKDG_CONFORMERS"] == int(value)
    else:
        with pytest.raises(ValueError, match="ETKDG_CONFORMERS"):
            validate_control_config(config)


def test_the_editor_asks_etkdg_for_an_organic_smiles():
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import structure_editor as se
    assert "metal-free organic SMILES" in se._external_build_prompt("etkdg", "ETKDG")
    assert "metal-complex SMILES" in se._external_build_prompt("rxembed", "rxembed")


def test_the_organic_route_takes_a_salt_to_the_fragment_placement():
    from delfin.workflows import constructor_funnel as funnel
    plan = funnel.funnel_plan({"AUTO_ORGANIC_ROUTE": "yes"}, "AUTO", SALTS[0])
    assert plan.tools[0] == "etkdg", plan.tools
    frames, error, _cut = funnel._build_one("etkdg", SALTS[0], {}, {}, None)
    assert error is None and frames, error
    # the routed build is the placed one: the ion pair keeps the vdW floor
    frags = [sorted(f) for f in _etkdg_fragment_atoms_of(SALTS[0])]
    table = Chem.GetPeriodicTable()
    # the floor is the bare radii sum, never a builder default
    for rows, label in frames:
        body = "\n".join(rows) if isinstance(rows, list) else rows
        symbols, xyz = _etkdg_xyz_rows_of(body)
        radii = np.array([table.GetRvdw(table.GetAtomicNumber(s)) for s in symbols])
        d = np.linalg.norm(xyz[frags[0]][:, None] - xyz[frags[1]][None], axis=-1)
        need = radii[frags[0]][:, None] + radii[frags[1]][None]
        assert float((d - need).min()) >= -1e-6, label


def _etkdg_charged_atoms_of(smiles):
    """(index, symbol, formal charge) of the charged atoms, builder order."""
    mol = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(smiles))))
    return [(a.GetIdx(), a.GetSymbol(), a.GetFormalCharge())
            for a in mol.GetAtoms() if a.GetFormalCharge()]


@pytest.mark.parametrize("smiles, low, high", [
    ("C[N+](C)(C)C.[Cl-]", 3.5, 5.0),                          # TMA chloride
    ("C[NH+](C)CCOC(c1ccccc1)c1ccccc1.[Cl-]", 3.2, 4.6),       # diphenhydramine HCl
])
def test_a_counter_ion_sits_at_contact_with_its_charge(smiles, low, high):
    frames, error = eb.build_frames("etkdg", smiles)
    assert error is None and frames, error
    charged = _etkdg_charged_atoms_of(smiles)
    n_plus = [i for i, s, q in charged if s == "N" and q > 0]
    cl = [i for i, s, q in charged if s == "Cl"]
    assert len(n_plus) == 1 and len(cl) == 1
    for body, _n, label in frames:
        _symbols, xyz = _etkdg_xyz_rows_of(body)
        d = float(np.linalg.norm(xyz[n_plus[0]] - xyz[cl[0]]))
        assert low <= d <= high, (label, d)


def test_each_chloride_of_a_dication_sits_at_a_nitrogen_of_its_own():
    smiles = "C[N+](C)(C)CC[N+](C)(C)C.[Cl-].[Cl-]"
    frames, error = eb.build_frames("etkdg", smiles)
    assert error is None and frames, error
    charged = _etkdg_charged_atoms_of(smiles)
    n_plus = [i for i, s, q in charged if s == "N"]
    cl = [i for i, s, q in charged if s == "Cl"]
    assert len(n_plus) == 2 and len(cl) == 2
    for body, _n, label in frames:
        _symbols, xyz = _etkdg_xyz_rows_of(body)
        cl_cl = float(np.linalg.norm(xyz[cl[0]] - xyz[cl[1]]))
        nearest_n = []
        for c in cl:
            dn = [float(np.linalg.norm(xyz[c] - xyz[n])) for n in n_plus]
            assert min(dn) < cl_cl, (label, dn, cl_cl)
            nearest_n.append(int(np.argmin(dn)))
        assert sorted(nearest_n) == [0, 1], (label, nearest_n)     # not a chain


def test_a_partial_ensemble_is_named_in_the_funnel_build_log(monkeypatch):
    from delfin.workflows import constructor_funnel as funnel
    plan = funnel.funnel_plan({"AUTO_ORGANIC_ROUTE": "yes"}, "AUTO", EICOSANE)
    import dataclasses
    plan = dataclasses.replace(plan, tools=["etkdg"], substitutable=False)
    real = eb.build_frames

    def limited(tool, smiles, **kw):
        kw["timeout"] = 3
        return real(tool, smiles, **kw)

    monkeypatch.setattr(eb, "build_frames", limited)
    _candidates, log = funnel.build_pool(EICOSANE, plan, {}, {})
    partial = [line for line in log if line.startswith("etkdg: partial (time limit 3 s, ")]
    assert partial and partial[0].endswith(" optimised)"), log


def test_a_cancel_while_the_input_is_prepared_reaches_the_build(monkeypatch):
    # The new build's cancel can come before the worker starts: the token is
    # registered first, so it is not lost.
    from delfin.common import build_registry, constructor_inputs
    real = constructor_inputs.input_for

    def cancelling(key, smiles):
        assert build_registry.cancel("etkdg-early-cancel") == 1
        return real(key, smiles)

    monkeypatch.setattr(constructor_inputs, "input_for", cancelling)
    with build_registry.owned_by("etkdg-early-cancel"):
        frames, error = eb.build_frames("etkdg", "CCCCCCCC")
    assert frames == [] and error and "stopped" in error, error


@pytest.mark.parametrize("smiles", [
    "C[N+](C)(C)C.C[N+](C)(C)C.[O-]S(=O)(=O)[O-]",                               # bis-TMA sulfate
    "C[C@H]([NH3+])Cc1ccccc1.C[C@H]([NH3+])Cc1ccccc1.[O-]S(=O)(=O)[O-]",          # amphetamine sulfate
])
def test_each_cation_of_a_2_to_1_salt_pairs_with_the_anion(smiles):
    # The cations are the larger fragments here: the second one must wait for
    # the anion, and the anion pairs its two O- with two different cations.
    frames, error = eb.build_frames("etkdg", smiles)
    assert error is None and frames, error
    charged = _etkdg_charged_atoms_of(smiles)
    n_plus = [i for i, s, q in charged if q > 0]
    o_minus = [i for i, s, q in charged if q < 0]
    assert len(n_plus) == 2 and len(o_minus) == 2
    for body, _n, label in frames:
        _symbols, xyz = _etkdg_xyz_rows_of(body)
        n_n = float(np.linalg.norm(xyz[n_plus[0]] - xyz[n_plus[1]]))
        for n in n_plus:
            d_o = min(float(np.linalg.norm(xyz[n] - xyz[o])) for o in o_minus)
            assert d_o < 4.5, (label, n, d_o)
            assert d_o < n_n, (label, n, d_o, n_n)


@pytest.mark.parametrize("main_smiles, ion_smiles", [
    ("CC(=O)[O-]", "[NH4+]"), ("CC(=O)[O-]", "C[N+](C)(C)C"),
    ("C[N+](C)(C)C", "[Cl-]"), ("CC(=O)[O-]", "[NH3+]C")])
def test_the_ion_pair_does_not_move_under_float_noise(main_smiles, ion_smiles):
    from rdkit.Chem import AllChem

    def frag(smiles):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=2000)
        return mol, mol.GetConformer().GetPositions()

    main, main_xyz = frag(main_smiles)
    ion, ion_xyz = frag(ion_smiles)
    rng = np.random.default_rng(0)
    placed = []
    for eps in (0.0, 1e-9, 1e-6):
        charges = [[main_xyz[a.GetIdx()], 1 if a.GetFormalCharge() > 0 else -1, False]
                   for a in main.GetAtoms() if a.GetFormalCharge()]
        noise = rng.normal(scale=eps, size=ion_xyz.shape) if eps else 0.0
        moved, _b = eb_etkdg._place_etkdg_ion_pair([(main, main_xyz)], charges, ion,
                                                   ion_xyz + noise)
        placed.append(moved)
    for moved in placed[1:]:
        assert np.allclose(moved, placed[0], atol=1e-4), np.abs(moved - placed[0]).max()


def test_an_early_error_unregisters_the_in_process_build(monkeypatch):
    import tempfile

    from delfin.common import build_registry

    def broken(*_a, **_k):
        raise OSError("no temp dir")

    monkeypatch.setattr(tempfile, "mkdtemp", broken)
    with build_registry.owned_by("etkdg-early-error"):
        with pytest.raises(OSError):
            eb.build_frames("etkdg", "CCCC")
    assert build_registry.cancel("etkdg-early-error") == 0
