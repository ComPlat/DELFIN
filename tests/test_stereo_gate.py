"""Reader tests for the global-optimiser stereo gate (delfin/common/stereo_gate.py).

Constructed cases only: but-2-ene E and Z frames written by this test.
No ORCA, GOAT or CREST run, no crystal data.
"""
import json

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem
from rdkit.Chem import AllChem

from delfin.common.stereo_gate import gate_frames, pick_matching_frame


def _xyz_block(mol):
    """Deterministic XYZ text for a 3D mol (title line + atom lines)."""
    return Chem.MolToXYZBlock(mol)


def _embed(smiles):
    """Embed a stereo-declared SMILES to 3D with a fixed seed."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, smiles
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    params.useRandomCoords = False
    assert AllChem.EmbedMolecule(mol_h, params) == 0
    Chem.AssignStereochemistryFrom3D(mol_h)
    return mol_h


def _permute_xyz(xyz_text, order):
    """Reorder the atom block (title + comment kept): same molecule, other spelling order."""
    lines = xyz_text.splitlines()
    atoms = lines[2:]
    permuted = [atoms[i] for i in order]
    return "\n".join([lines[0], lines[1]] + permuted)


def test_lowest_frame_wrong_ez_reported():
    """Z declared, E frame first (lowest energy): the gate reports the mismatch."""
    z = _embed("C/C=C\\C")
    e = _embed("C/C=C/C")
    frames = [
        {"xyz": _xyz_block(e), "energy": -1.0},   # wrong E/Z, lowest
        {"xyz": _xyz_block(z), "energy": -0.9},
    ]
    verdicts = gate_frames("C/C=C\\C", frames)
    assert verdicts[0]["matches_smiles"] is False
    assert verdicts[0]["mismatched_bonds"], "the C=C bond must be named"
    assert verdicts[1]["matches_smiles"] is True


def test_pick_returns_stereo_correct_frame():
    """pick: the lowest-energy frame whose stereo matches, not frame 0."""
    z = _embed("C/C=C\\C")
    e = _embed("C/C=C/C")
    frames = [
        {"xyz": _xyz_block(e), "energy": -1.0},
        {"xyz": _xyz_block(z), "energy": -0.9},
    ]
    assert pick_matching_frame("C/C=C\\C", frames) == 1


def test_no_stereo_molecule_untouched():
    """A molecule without declared stereo: every frame matches trivially."""
    mol = _embed("CCO")
    frames = [{"xyz": _xyz_block(mol), "energy": -1.0}]
    verdicts = gate_frames("CCO", frames)
    assert verdicts[0]["matches_smiles"] is True
    assert pick_matching_frame("CCO", frames) == 0


def test_atom_permutation_same_verdict():
    """Atom-order independence: permuted XYZ and a second SMILES spelling agree."""
    z = _embed("C/C=C\\C")
    order = [3, 2, 1, 0, 6, 5, 4, 8, 7, 9, 10, 11]
    permuted_xyz = _permute_xyz(_xyz_block(z), order)
    frames_a = [{"xyz": _xyz_block(z), "energy": -1.0}]
    frames_b = [{"xyz": permuted_xyz, "energy": -1.0}]
    v_a = gate_frames("C/C=C\\C", frames_a)
    v_b = gate_frames("C/C=C\\C", frames_b)
    assert v_a[0]["matches_smiles"] == v_b[0]["matches_smiles"]
    other_spelling = "C\\C=C\\C"   # second E spelling (probe: canonicalises to C/C=C/C)
    e = _embed("C/C=C/C")
    frames_e = [{"xyz": _xyz_block(e), "energy": -1.0}]
    v_e = gate_frames("C/C=C/C", frames_e)
    v_other = gate_frames(other_spelling, frames_e)
    assert v_e[0]["matches_smiles"] == v_other[0]["matches_smiles"] is True


def _write_start(tmp_path, mol, name="start.txt"):
    """The stage's input file (start.txt), what the gate may replace."""
    xyz_text = _xyz_block(mol)
    lines = xyz_text.splitlines()
    body = "\n".join(lines[2:]) + "\n"   # start.txt carries no atom-count header
    (tmp_path / name).write_text(body, encoding="utf-8")
    return tmp_path / name


def _stub_orca(monkeypatch, tmp_path):
    """ORCA stub: 'run' writes the swapped (E) global minimum."""
    from delfin import xtb_crest

    def fake_run_orca(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        minimum = _embed("C/C=C/C")   # the E minimum: GOAT's flip
        xyz = Chem.MolToXYZBlock(minimum)
        (work / "XTB_GOAT.globalminimum.xyz").write_text(xyz, encoding="utf-8")
        # ORCA's GOAT also writes the final ensemble: the swapped minimum
        # plus a stereo-correct frame behind it (lowest energy first).
        z_frame = Chem.MolToXYZBlock(_embed("C/C=C\\C"))
        ensemble = work / "XTB2_GOAT.finalensemble.xyz"
        e_lines = xyz.splitlines()[2:]
        z_lines = z_frame.splitlines()[2:]
        ensemble.write_text(
            f"{len(e_lines)}\nenergy=-1.0\n" + "\n".join(e_lines) + "\n"
            + f"{len(z_lines)}\nenergy=-0.9\n" + "\n".join(z_lines) + "\n",
            encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)


def test_goat_stage_off_is_byte_identical(tmp_path, monkeypatch):
    """off -> today's result: start.txt holds the GOAT minimum, byte-identical
    to a run with the key absent."""
    _stub_orca(monkeypatch, tmp_path)
    from delfin import xtb_crest
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(tmp_path / "start.txt"),
              "SMILES": "C/C=C\\C"}
    z = _embed("C/C=C\\C")
    _write_start(tmp_path, z)
    xtb_crest.XTB_GOAT(1, 0, config)
    after = (tmp_path / "start.txt").read_bytes()
    # run again with the key explicit off: must be byte-identical
    xtb_crest.XTB_GOAT(1, 0, dict(config, global_opt_stereo_gate="off"))
    assert (tmp_path / "start.txt").read_bytes() == after


def _run_goat_stage(config_overrides, tmp_path, mol, monkeypatch=None):
    """Public-path reader test: the real XTB_GOAT stage, ORCA stubbed.

    Writes start.txt from ``mol``, runs the stage, returns the job folder.
    """
    from delfin import xtb_crest
    if monkeypatch is not None:
        _stub_orca(monkeypatch, tmp_path)
    _write_start(tmp_path, mol)
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(tmp_path / "start.txt"),
              "SMILES": "C/C=C\\C", **config_overrides}
    xtb_crest.XTB_GOAT(1, 0, config)
    return tmp_path / "XTB2_GOAT"


def test_goat_stage_report_writes_record(tmp_path, monkeypatch):
    """report -> minimum used as today, stereo_gate.json records the swap."""
    work = _run_goat_stage({"global_opt_stereo_gate": "report"}, tmp_path,
                           _embed("C/C=C\\C"), monkeypatch)
    record_file = work / "stereo_gate.json"
    assert record_file.exists()
    record = json.loads(record_file.read_text(encoding="utf-8"))
    assert record["lowest_frame_matches_smiles"] is False
    assert record["mismatched_bonds"], "the swapped C=C bond is named"


def test_goat_stage_pick_uses_matching_frame(tmp_path, monkeypatch):
    """pick -> the stereo-correct frame replaces the swapped minimum."""
    work = _run_goat_stage({"global_opt_stereo_gate": "pick"}, tmp_path,
                           _embed("C/C=C\\C"), monkeypatch)
    record = json.loads((work / "stereo_gate.json").read_text(encoding="utf-8"))
    assert record["chosen_frame_index"] != 0
    assert record["energy_difference_to_discarded_minimum"] is not None


def test_goat_stage_pick_no_match_keeps_original_start(tmp_path, monkeypatch):
    """pick with NO stereo-correct frame -> the run continues with the
    ORIGINAL start geometry, not the stereo-wrong minimum (task item 2).

    The stub writes an ensemble whose frames are BOTH E (wrong for the Z
    SMILES), so no frame matches and start.txt must still hold the Z start
    geometry the run began with.
    """
    from delfin import xtb_crest

    def fake_run_orca_all_wrong(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        minimum = _embed("C/C=C/C")   # the E minimum: GOAT's flip
        xyz = Chem.MolToXYZBlock(minimum)
        (work / "XTB_GOAT.globalminimum.xyz").write_text(xyz, encoding="utf-8")
        e2_xyz = Chem.MolToXYZBlock(_embed("C/C=C/C"))
        e_lines = e2_xyz.splitlines()[2:]
        ensemble = work / "XTB2_GOAT.finalensemble.xyz"
        ensemble.write_text(
            f"{len(e_lines)}\nenergy=-1.0\n" + "\n".join(e_lines) + "\n"
            + f"{len(e_lines)}\nenergy=-0.9\n"
            + "\n".join(e_lines) + "\n", encoding="utf-8")
    z_start = _embed("C/C=C\\C")
    start_lines = Chem.MolToXYZBlock(z_start).splitlines()[2:]
    (tmp_path / "start.txt").write_text("\n".join(start_lines) + "\n",
                                        encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca_all_wrong)
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(tmp_path / "start.txt"),
              "SMILES": "C/C=C\\C",
              "global_opt_stereo_gate": "pick"}
    xtb_crest.XTB_GOAT(1, 0, config)
    work = tmp_path / "XTB2_GOAT"
    record = json.loads((work / "stereo_gate.json").read_text(encoding="utf-8"))
    assert record["kept_original_start_structure"] is True
    after = (tmp_path / "start.txt").read_text(encoding="utf-8")
    # the start geometry SURVIVES: the flipped minimum never lands in start.txt
    assert after.strip() == "\n".join(start_lines).strip()


def test_goat_input_freeze_only_with_yes(tmp_path, monkeypatch):
    """The GOAT input carries the %goat freezecistrans block only when
    goat_freeze_cistrans=yes; with the key absent (and with no) it is absent."""
    from delfin import xtb_crest
    _stub_orca(monkeypatch, tmp_path)
    _write_start(tmp_path, _embed("C/C=C\\C"))
    base = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
            "input_file": str(tmp_path / "start.txt"),
            "SMILES": "C/C=C\\C"}
    inp = tmp_path / "XTB2_GOAT" / "XTB_GOAT.inp"

    xtb_crest.XTB_GOAT(1, 0, dict(base, goat_freeze_cistrans="yes"))
    yes_text = inp.read_text(encoding="utf-8")
    assert "%goat" in yes_text and "freezecistrans true" in yes_text.lower()

    xtb_crest.XTB_GOAT(1, 0, dict(base, goat_freeze_cistrans="no"))
    no_text = inp.read_text(encoding="utf-8")
    assert "%goat" not in no_text

    xtb_crest.XTB_GOAT(1, 0, base)
    absent_text = inp.read_text(encoding="utf-8")
    assert "%goat" not in absent_text


# A molecule whose two ends differ, written in two spellings: the atoms of the
# frame follow the first spelling, the SMILES the gate is given is the second.
_ORDER_E = "Cl/C=C/CCO"
_ORDER_E_OTHER = "OCC/C=C/Cl"
_ORDER_Z = "Cl/C=C\\CCO"
_ORDER_Z_OTHER = "OCC/C=C\\Cl"


@pytest.mark.parametrize("built_from, asked, expected", [
    (_ORDER_E, _ORDER_E, True),
    (_ORDER_E, _ORDER_E_OTHER, True),
    (_ORDER_Z, _ORDER_Z_OTHER, True),
    (_ORDER_E, _ORDER_Z_OTHER, False),
    (_ORDER_Z, _ORDER_E_OTHER, False),
])
def test_verdict_does_not_depend_on_the_atom_order(built_from, asked, expected):
    """A SMILES names a molecule, not an atom order: a frame whose atoms are
    written in another order than the SMILES string gets the same verdict."""
    frames = [{"xyz": _xyz_block(_embed(built_from)), "energy": -1.0}]
    verdict = gate_frames(asked, frames)[0]
    assert verdict["matches_smiles"] is expected
    assert verdict["atom_mapping"] == "graph"


def test_centre_verdict_does_not_depend_on_the_atom_order():
    """The same for a tetrahedral centre (R/S)."""
    frames = [{"xyz": _xyz_block(_embed("C[C@H](O)CCl")), "energy": -1.0}]
    assert gate_frames("ClC[C@H](C)O", frames)[0]["matches_smiles"] is True
    assert gate_frames("ClC[C@@H](C)O", frames)[0]["matches_smiles"] is False


def test_other_topology_is_undecidable():
    """No graph mapping (the frame is another molecule): no verdict."""
    frames = [{"xyz": _xyz_block(_embed("C/C=C/C")), "energy": -1.0}]
    verdict = gate_frames("C/C=C/CC", frames)[0]
    assert verdict["undecidable"] is True
    assert verdict["atom_mapping"] == "none"


def test_crest_gate_reads_the_ranked_conformers(tmp_path):
    """The CREST leg gates CREST's ranked conformers, so pick has frames to
    choose from; a CENSO pick is gated alone."""
    from delfin.xtb_crest import _find_crest_ensemble
    best = tmp_path / "crest_best.xyz"
    best.write_text("x", encoding="utf-8")
    assert _find_crest_ensemble(tmp_path, best) == best
    conformers = tmp_path / "crest_conformers.xyz"
    conformers.write_text("x", encoding="utf-8")
    assert _find_crest_ensemble(tmp_path, best) == conformers
    censo = tmp_path / "censo_best.xyz"
    censo.write_text("x", encoding="utf-8")
    assert _find_crest_ensemble(tmp_path, censo) == censo


def test_goat_stage_pick_leaves_the_optimiser_files_alone(tmp_path, monkeypatch):
    """pick continues with another frame, but the minimum ORCA wrote stays
    the minimum ORCA wrote."""
    work = _run_goat_stage({"global_opt_stereo_gate": "pick"}, tmp_path,
                           _embed("C/C=C\\C"), monkeypatch)
    written = (work / "XTB_GOAT.globalminimum.xyz").read_text(encoding="utf-8")
    assert written == Chem.MolToXYZBlock(_embed("C/C=C/C"))
    start = (tmp_path / "start.txt").read_text(encoding="utf-8")
    chosen = (work / "stereo_gate_chosen.xyz").read_text(encoding="utf-8")
    def atom_rows(text):
        return [ln.split() for ln in text.splitlines() if len(ln.split()) == 4]
    assert atom_rows(start) == atom_rows(chosen)


def test_crest_stage_pick_takes_a_ranked_conformer(tmp_path, monkeypatch):
    """The real CREST stage, CREST stubbed: the best conformer has the wrong
    E/Z, the second has the ordered one -> pick continues with the second
    and CREST's own files are untouched."""
    from delfin import xtb_crest
    e_lines = _xyz_block(_embed("C/C=C/C")).splitlines()[2:]
    z_lines = _xyz_block(_embed("C/C=C\\C")).splitlines()[2:]
    best_text = f"{len(e_lines)}\n  -1.0\n" + "\n".join(e_lines) + "\n"

    def fake_run_tool(name, args, **kwargs):
        work = tmp_path / "CREST"
        (work / "crest_best.xyz").write_text(best_text, encoding="utf-8")
        (work / "crest_conformers.xyz").write_text(
            best_text + f"{len(z_lines)}\n  -0.9\n" + "\n".join(z_lines) + "\n",
            encoding="utf-8")

    monkeypatch.setattr(xtb_crest, "run_tool", fake_run_tool)
    monkeypatch.setattr(xtb_crest, "find_tool_executable", lambda name: "crest")
    monkeypatch.delenv("DELFIN_CENSO", raising=False)
    monkeypatch.chdir(tmp_path)
    start = _write_start(tmp_path, _embed("C/C=C\\C"))
    config = {"SMILES": "C/C=C\\C", "global_opt_stereo_gate": "pick"}
    xtb_crest.run_crest_workflow(1, "water", 0, 1, input_file=str(start),
                                 config=config)
    work = tmp_path / "CREST"
    record = json.loads((work / "stereo_gate.json").read_text(encoding="utf-8"))
    assert record["chosen_frame_index"] == 1
    assert (work / "crest_best.xyz").read_text(encoding="utf-8") == best_text
    kept = [ln.split()[0] for ln in start.read_text(encoding="utf-8").splitlines() if ln.split()]
    assert kept == [ln.split()[0] for ln in z_lines]


def test_pick_with_a_correct_minimum_keeps_it_and_says_so(tmp_path):
    """pick, minimum already right: nothing is replaced, the record exists."""
    from delfin.common.stereo_gate import apply_gate
    z_lines = _xyz_block(_embed("C/C=C\\C")).splitlines()[2:]
    ensemble = tmp_path / "ens.xyz"
    ensemble.write_text(f"{len(z_lines)}\n-1.0\n" + "\n".join(z_lines) + "\n",
                        encoding="utf-8")
    chosen, record = apply_gate("C/C=C\\C", ensemble, "pick", tmp_path)
    assert chosen is None
    assert record["lowest_frame_matches_smiles"] is True
    assert (tmp_path / "stereo_gate.json").exists()


# --------------------------------------------------------------------------
# Rework after the independent review: what the gate cannot judge is
# "undecidable", never "flipped"; the verdict holds under every symmetry.
# --------------------------------------------------------------------------

def _xyz_heavy_order(mol, heavy_order=None):
    """XYZ text with the heavy atoms in *heavy_order* (hydrogens last)."""
    conf = mol.GetConformer()
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    hydrogens = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    if heavy_order is not None:
        heavy = [heavy[i] for i in heavy_order]
    rows = []
    for idx in heavy + hydrogens:
        p = conf.GetAtomPosition(idx)
        rows.append(f"{mol.GetAtomWithIdx(idx).GetSymbol()} {p.x:.6f} {p.y:.6f} {p.z:.6f}")
    return f"{len(rows)}\n\n" + "\n".join(rows) + "\n"


def _verdict(smiles, xyz):
    return gate_frames(smiles, [{"xyz": xyz, "energy": -1.0}])[0]


def _stretched_e_frame():
    """E frame of OCC/C=C/Cl with the C-O bond stretched by 1.2 A: its bond
    graph is no longer the molecule's (as for a bond the connectivity
    perception does not see)."""
    mol = _embed("OCC/C=C/Cl")
    conf = mol.GetConformer()
    direction = conf.GetAtomPosition(0) - conf.GetAtomPosition(1)
    direction.Normalize()
    moved = [0] + [n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors()
                   if n.GetAtomicNum() == 1]
    for idx in moved:
        conf.SetAtomPosition(idx, conf.GetAtomPosition(idx) + direction * 1.2)
    return _xyz_heavy_order(mol)


def _write_ensemble(path, frames):
    """frames: (xyz text, energy) -> a multi-frame file, energy in the comment."""
    text = ""
    for xyz, energy in frames:
        rows = xyz.splitlines()[2:]
        text += f"{len(rows)}\n{energy}\n" + "\n".join(rows) + "\n"
    path.write_text(text, encoding="utf-8")
    return path


def test_a_frame_of_another_species_is_undecidable_not_flipped(tmp_path):
    """The SMILES is not the molecule in the frame (a ligand run that was
    handed the main SMILES): the reader cannot build its 3D molecule. That
    is no stereo flip."""
    from delfin.common.stereo_gate import apply_gate
    ligand = _xyz_heavy_order(_embed("CCO"))
    verdict = _verdict("C/C=C/C(=O)O", ligand)
    assert verdict["undecidable"] is True
    assert verdict["matches_smiles"] is False
    ensemble = _write_ensemble(tmp_path / "ens.xyz", [(ligand, -1.0)])
    for mode in ("report", "pick"):
        chosen, record = apply_gate("C/C=C/C(=O)O", ensemble, mode, tmp_path)
        assert chosen is None, mode
        assert record["undecidable"] is True
        assert record["lowest_frame_matches_smiles"] is not False


def test_a_frame_without_graph_mapping_is_undecidable():
    """No bond-graph mapping onto the SMILES: the file order says nothing
    (it read this E frame as Z and the other way round), so no verdict."""
    frame = _stretched_e_frame()
    for smiles in ("Cl/C=C/CCO", "Cl/C=C\\CCO"):
        verdict = _verdict(smiles, frame)
        assert verdict["undecidable"] is True, smiles
        assert verdict["matches_smiles"] is False


def test_pick_takes_only_frames_with_the_connectivity_of_the_smiles(tmp_path):
    """pick skips a frame whose bond graph is not the SMILES's, even when it
    lies lower than the first frame that is the ordered molecule."""
    from delfin.common.stereo_gate import apply_gate
    flipped = _xyz_heavy_order(_embed("OCC/C=C\\Cl"))
    correct = _xyz_heavy_order(_embed("OCC/C=C/Cl"))
    ensemble = _write_ensemble(tmp_path / "ens.xyz", [
        (flipped, -1.0), (_stretched_e_frame(), -0.95), (correct, -0.9)])
    chosen, record = apply_gate("Cl/C=C/CCO", ensemble, "pick", tmp_path)
    assert record["chosen_frame_index"] == 2
    assert chosen is not None


@pytest.mark.parametrize("smiles", [
    "CC(C)(C)/C=C/C=C\\C(C)(C)C",
    "FC(F)(F)C(C(F)(F)F)/C=C/C=C\\C(C(F)(F)F)C(F)(F)F",
])
def test_symmetric_molecule_in_reversed_atom_order_matches(smiles):
    """Two stereo bonds the symmetry maps onto each other, and end groups
    with many equivalent atoms: the frame IS the molecule, in reversed atom
    order. The mapping that shows it is not among the first few."""
    mol = _embed(smiles)
    n_heavy = mol.GetNumHeavyAtoms()
    assert _verdict(smiles, _xyz_heavy_order(mol))["matches_smiles"] is True
    reverse = _verdict(smiles, _xyz_heavy_order(mol, list(range(n_heavy))[::-1]))
    assert reverse["undecidable"] is False
    assert reverse["matches_smiles"] is True


def test_symmetric_molecule_true_flip_is_still_a_flip():
    """The E,E isomer is not the E,Z molecule, under no mapping."""
    ee = _embed("CC(C)(C)/C=C/C=C/C(C)(C)C")
    n_heavy = ee.GetNumHeavyAtoms()
    for order in (None, list(range(n_heavy))[::-1]):
        verdict = _verdict("CC(C)(C)/C=C/C=C\\C(C)(C)C", _xyz_heavy_order(ee, order))
        assert verdict["undecidable"] is False
        assert verdict["matches_smiles"] is False
        assert verdict["mismatched_bonds"]


@pytest.mark.parametrize("content", ["", "12\n-1.0\nC 0 0 0\n", "not an xyz file\n"])
def test_an_unreadable_ensemble_is_undecidable_and_does_not_raise(tmp_path, content):
    from delfin.common.stereo_gate import apply_gate
    ensemble = tmp_path / "broken.xyz"
    ensemble.write_text(content, encoding="utf-8")
    for mode in ("report", "pick"):
        chosen, record = apply_gate("C/C=C/C", ensemble, mode, tmp_path)
        assert chosen is None
        assert record["undecidable"] is True


def test_goat_stage_survives_a_broken_ensemble(tmp_path, monkeypatch):
    """A broken final ensemble does not end the GOAT stage: the minimum is
    judged from the file the stage continues with and handed on."""
    from delfin import xtb_crest
    z_xyz = Chem.MolToXYZBlock(_embed("C/C=C\\C"))

    def fake_run_orca(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        (work / "XTB_GOAT.globalminimum.xyz").write_text(z_xyz, encoding="utf-8")
        (work / "XTB2_GOAT.finalensemble.xyz").write_text("12\n-1.0\nC 0 0 0\n",
                                                          encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)
    start = _write_start(tmp_path, _embed("C/C=C\\C"))
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(start), "SMILES": "C/C=C\\C",
              "global_opt_stereo_gate": "pick"}
    xtb_crest.XTB_GOAT(1, 0, config)
    assert start.read_text(encoding="utf-8").split() == z_xyz.split()[1:]


def test_report_judges_the_structure_the_stage_continues_with(tmp_path, monkeypatch):
    """The stage continues with globalminimum.xyz. When that file and the
    first ensemble frame differ, the verdict is about the file."""
    from delfin import xtb_crest
    e_xyz = Chem.MolToXYZBlock(_embed("C/C=C/C"))
    z_rows = Chem.MolToXYZBlock(_embed("C/C=C\\C")).splitlines()[2:]

    def fake_run_orca(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        (work / "XTB_GOAT.globalminimum.xyz").write_text(e_xyz, encoding="utf-8")
        (work / "XTB2_GOAT.finalensemble.xyz").write_text(
            f"{len(z_rows)}\n-1.0\n" + "\n".join(z_rows) + "\n", encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)
    start = _write_start(tmp_path, _embed("C/C=C\\C"))
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(start), "SMILES": "C/C=C\\C",
              "global_opt_stereo_gate": "report"}
    xtb_crest.XTB_GOAT(1, 0, config)
    record = json.loads((tmp_path / "XTB2_GOAT" / "stereo_gate.json").read_text())
    assert record["lowest_frame_matches_smiles"] is False


def _all_wrong_goat(tmp_path, monkeypatch, start_smiles):
    """GOAT stage, pick, every ensemble frame E for the Z SMILES; the start
    structure is *start_smiles*. Returns (start.txt text, minimum rows, record)."""
    from delfin import xtb_crest
    e_xyz = Chem.MolToXYZBlock(_embed("C/C=C/C"))
    e_rows = e_xyz.splitlines()[2:]

    def fake_run_orca(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        (work / "XTB_GOAT.globalminimum.xyz").write_text(e_xyz, encoding="utf-8")
        (work / "XTB2_GOAT.finalensemble.xyz").write_text(
            (f"{len(e_rows)}\n-1.0\n" + "\n".join(e_rows) + "\n") * 2, encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)
    start = _write_start(tmp_path, _embed(start_smiles))
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(start), "SMILES": "C/C=C\\C",
              "global_opt_stereo_gate": "pick"}
    xtb_crest.XTB_GOAT(1, 0, config)
    record = json.loads((tmp_path / "XTB2_GOAT" / "stereo_gate.json").read_text())
    return start.read_text(encoding="utf-8"), e_rows, record


def test_no_frame_matches_and_the_start_is_wrong_too_keeps_the_minimum(
        tmp_path, monkeypatch):
    """The start structure replaces the search result only when its own
    stereo was checked and is the ordered one. Here the start is E as well:
    the optimised minimum stays, and the record says no frame matched."""
    after, e_rows, record = _all_wrong_goat(tmp_path, monkeypatch, "C/C=C/C")
    assert after.split() == " ".join(e_rows).split()
    assert record["result"] == "minimum_kept_no_frame_matches"
    assert record.get("kept_original_start_structure") is not True


def test_no_frame_matches_and_the_start_is_checked_takes_the_start(
        tmp_path, monkeypatch):
    start_rows = Chem.MolToXYZBlock(_embed("C/C=C\\C")).splitlines()[2:]
    after, _e_rows, record = _all_wrong_goat(tmp_path, monkeypatch, "C/C=C\\C")
    assert after.split() == " ".join(start_rows).split()
    assert record["result"] == "original_start"
    assert record["kept_original_start_structure"] is True


def test_goat_stage_with_the_smiles_of_another_species_hands_on_the_minimum(
        tmp_path, monkeypatch):
    """A species run that inherited the main SMILES (stability constants):
    with pick the search result is used as without the gate."""
    from delfin import xtb_crest
    ligand_xyz = Chem.MolToXYZBlock(_embed("CCO"))

    def fake_run_orca(inp, out, working_dir=None):
        work = tmp_path / "XTB2_GOAT"
        (work / "XTB_GOAT.globalminimum.xyz").write_text(ligand_xyz, encoding="utf-8")
    monkeypatch.setattr(xtb_crest, "run_orca", fake_run_orca)
    start = _write_start(tmp_path, _embed("CCO"))
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(start), "SMILES": "C/C=C/C(=O)O",
              "global_opt_stereo_gate": "pick"}
    xtb_crest.XTB_GOAT(1, 0, config)
    after = start.read_text(encoding="utf-8")
    assert after.split() == ligand_xyz.split()[1:]
    record = json.loads((tmp_path / "XTB2_GOAT" / "stereo_gate.json").read_text())
    assert record["undecidable"] is True


def test_a_metal_complex_is_never_called_flipped_on_its_own_geometry():
    """A complex whose metal-ligand bond the connectivity perception may
    not see: its own geometry is a match or undecidable, never a flip."""
    smiles = "Cl[Zn](Cl)<-[n]1ccccc1/C=C/C"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    if AllChem.EmbedMolecule(mol, params) != 0:
        pytest.skip("no embedding for the complex")
    for asked in (smiles, "C/C=C/c1cccc[n]1->[Zn](Cl)Cl"):
        verdict = _verdict(asked, _xyz_heavy_order(mol))
        assert verdict["matches_smiles"] is True or verdict["undecidable"] is True


def test_off_writes_nothing_into_the_stage_folder(tmp_path, monkeypatch):
    """off and key absent: no gate file appears beside the optimiser's."""
    for extra in ({}, {"global_opt_stereo_gate": "off"}):
        work = _run_goat_stage(extra, tmp_path, _embed("C/C=C\\C"), monkeypatch)
        names = {p.name for p in work.iterdir()}
        assert not any(name.startswith("stereo_gate") for name in names), names


def test_the_gate_keys_belong_to_the_goat_fingerprint(tmp_path):
    """A CONTROL edit of either key between the GPU job and the CPU job must
    not leave the GOAT marker valid; with both keys absent or off the
    fingerprint is the one main computes, so markers written before stay
    valid."""
    from delfin.workflows.gpu_stage import inputs_fingerprint
    (tmp_path / "input.txt").write_text("C 0 0 0\n", encoding="utf-8")
    base = "input_file=input.txt\ncharge=0\nSMILES=C/C=C/C\n"

    def fp(extra=""):
        return inputs_fingerprint(base + extra, tmp_path)

    plain = fp()
    assert fp("global_opt_stereo_gate=off\ngoat_freeze_cistrans=no\n") == plain
    assert fp("global_opt_stereo_gate=[off|report|pick]\ngoat_freeze_cistrans=[no|yes]\n") == plain
    assert fp("global_opt_stereo_gate=pick\n") != plain
    assert fp("global_opt_stereo_gate=report\n") != fp("global_opt_stereo_gate=pick\n")
    assert fp("goat_freeze_cistrans=yes\n") != plain
    # the SMILES reaches GOAT only through the gate
    other = base.replace("C/C=C/C", "C/C=C\\C")
    assert inputs_fingerprint(other, tmp_path) == plain
    assert (inputs_fingerprint(other + "global_opt_stereo_gate=pick\n", tmp_path)
            != fp("global_opt_stereo_gate=pick\n"))

def test_classic_freeze_block_is_the_one_goat_block_text_writes(tmp_path, monkeypatch):
    """One source for the %goat block: the classic input carries exactly the
    text the MLIP input would."""
    from delfin import xtb_crest
    from delfin.mlp_tools.orca_mlips import goat_block_text
    _stub_orca(monkeypatch, tmp_path)
    _write_start(tmp_path, _embed("C/C=C\\C"))
    config = {"xTB_method": "XTB2", "PAL": 1, "maxcore": 1000,
              "input_file": str(tmp_path / "start.txt"),
              "SMILES": "C/C=C\\C", "goat_freeze_cistrans": "yes"}
    xtb_crest.XTB_GOAT(1, 0, config)
    text = (tmp_path / "XTB2_GOAT" / "XTB_GOAT.inp").read_text(encoding="utf-8")
    assert goat_block_text({"freezecistrans": True}) + "\n%pal" in text


_BULKY_EZ = ("FC(F)(F)C(C(F)(F)F)(C(F)(F)F)/C=C/C=C\\"
             "C(C(F)(F)F)(C(F)(F)F)C(F)(F)F")
_BULKY_EE = _BULKY_EZ.replace("/C=C\\", "/C=C/")


def test_millions_of_mappings_do_not_make_a_frame_undecidable():
    """Two C(CF3)3 ends: 3.4 million graph mappings, all but two of them
    permutations of fluorines and CF3 groups that no stereo verdict depends
    on. The frame in reversed atom order is still read as the molecule, and
    the E,E isomer as flipped -- neither is 'undecidable'."""
    mol = _embed(_BULKY_EZ)
    n_heavy = mol.GetNumHeavyAtoms()
    reverse = list(range(n_heavy))[::-1]
    same = _verdict(_BULKY_EZ, _xyz_heavy_order(mol, reverse))
    assert (same["undecidable"], same["matches_smiles"]) == (False, True)
    other = _verdict(_BULKY_EZ, _xyz_heavy_order(_embed(_BULKY_EE), reverse))
    assert (other["undecidable"], other["matches_smiles"]) == (False, False)
    assert other["mismatched_bonds"]
