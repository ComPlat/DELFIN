"""The ETKDG_CONFORMERS key reaches the BUILD, and the in-process build keeps
its time limit and its temp dir rule (review round 4: N2, N5).

N2: CONTROL.txt -> funnel -> build.  The funnel's ``_build_one`` gets the
job's CONTROL mapping; the key must change the number of conformers the
builder embeds, pinned by a frame count, not by the report's note.  Octane:
the size rule asks for 110 conformers and keeps dozens after pruning, so one
requested conformer is visible as one frame.

N5: ``build_frames``' time limit reaches the in-process builder, and its temp
dir goes on every exit path, an exception included.
"""
import os

import pytest

pytest.importorskip("rdkit")

from delfin.common import external_builders as eb
from delfin.workflows import constructor_funnel as funnel

OCTANE = "CCCCCCCC"


@pytest.fixture(autouse=True)
def _no_override_in_the_environment(monkeypatch):
    # The CONTROL mapping is the switch under test, never the environment.
    monkeypatch.delenv("ETKDG_CONFORMERS", raising=False)
    monkeypatch.delenv("AUTO_ORGANIC_ROUTE", raising=False)


def test_the_rule_builds_more_than_one_frame_for_octane():
    frames, error, _cut = funnel._build_one("etkdg", OCTANE, {}, {}, None)
    assert error is None, error
    assert len(frames) > 1, len(frames)


def test_the_control_key_changes_the_built_frame_count():
    frames, error, _cut = funnel._build_one("etkdg", OCTANE, {},
                                      {"ETKDG_CONFORMERS": "1"}, None)
    assert error is None, error
    assert len(frames) == 1, len(frames)


def test_the_validated_control_value_reaches_the_build_too():
    # validate_control_config turns the key into an int.
    frames, error, _cut = funnel._build_one("etkdg", OCTANE, {},
                                      {"ETKDG_CONFORMERS": 2}, None)
    assert error is None, error
    assert 1 <= len(frames) <= 2, len(frames)


def test_the_environment_build_frames_is_given_reaches_the_builder():
    frames, error = eb.build_frames("etkdg", OCTANE,
                                    environ={"ETKDG_CONFORMERS": "1"})
    assert error is None, error
    assert len(frames) == 1, len(frames)


def test_the_report_note_names_the_override_not_the_rule():
    plan = funnel.funnel_plan({"AUTO_ORGANIC_ROUTE": "yes",
                               "ETKDG_CONFORMERS": "7"}, "AUTO", OCTANE)
    note = [n for n in plan.notes if n.startswith("AUTO_ORGANIC_ROUTE")]
    assert note, plan.notes
    assert "ETKDG_CONFORMERS = 7" in note[0], note[0]
    # the rule's own N is named as what the key replaced, not as the N used
    assert "7 conformers = min(" not in note[0], note[0]


def test_the_time_limit_reaches_the_in_process_build():
    # A spent limit keeps what was finished (the first conformer is always
    # finished) and marks the ensemble partial; the full build keeps 45.
    frames, error = eb.build_frames("etkdg", OCTANE, timeout=0.001)
    assert error is None, error
    assert 1 <= len(frames) < 45, len(frames)
    assert all("partial ensemble: time limit" in label for _b, _n, label in frames)


def test_the_temp_dir_goes_when_the_in_process_build_raises(tmp_path, monkeypatch):
    def boom(*_a, **_k):
        raise RuntimeError("worker crashed")

    monkeypatch.setattr(eb, "_worker", boom)
    with pytest.raises(RuntimeError):
        eb.build_frames("etkdg", "CCO", workdir=str(tmp_path))
    left = [p for p in os.listdir(tmp_path) if p.startswith("delfin_etkdg_")]
    assert not left, left


def test_the_frames_are_mmff94s_minima_not_mmff94_ones(tmp_path):
    """The builder records MMFF94s, so it must optimise with MMFF94s: RDKit's
    default variant is MMFF94.  Acetanilide's amide N is where the two differ
    (MMFF94s flattens it): at an MMFF94s minimum the MMFF94s gradient is the
    smaller one."""
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from delfin.common.etkdg_builder import run_etkdg

    smiles = "CC(=O)Nc1ccccc1"
    frames, extra = run_etkdg(smiles, str(tmp_path), {"conformers": 3}, {})
    assert frames and extra["optimiser"] == "MMFF94s", extra
    mol = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(smiles))))
    assert [a.GetSymbol() for a in mol.GetAtoms()] == frames[0]["symbols"]

    def rms_gradient(variant, coords):
        probe = Chem.Mol(mol)
        conf = Chem.Conformer(probe.GetNumAtoms())
        for i, xyz in enumerate(coords):
            conf.SetAtomPosition(i, xyz)
        probe.RemoveAllConformers()
        probe.AddConformer(conf, assignId=True)
        props = AllChem.MMFFGetMoleculeProperties(probe, mmffVariant=variant)
        ff = AllChem.MMFFGetMoleculeForceField(probe, props)
        return float(np.sqrt(np.mean(np.square(ff.CalcGrad()))))

    for frame in frames:
        s = rms_gradient("MMFF94s", frame["coords"])
        plain = rms_gradient("MMFF94", frame["coords"])
        assert s < 0.05 and s < plain, (frame["label"], s, plain)
