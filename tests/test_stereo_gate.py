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
    assert "%goat\n  freezecistrans true\nend" in yes_text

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


def test_other_topology_falls_back_to_the_file_order():
    """No graph mapping (the frame is another molecule): the file order is
    used as before, and the record says which reading was taken."""
    frames = [{"xyz": _xyz_block(_embed("C/C=C/C")), "energy": -1.0}]
    verdict = gate_frames("C/C=C/CC", frames)[0]
    assert verdict["atom_mapping"] == "file_order"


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
