"""method=classic says once per run that its redox states are lowest-spin.

Classic gives every oxidised and reduced state multiplicity 1 or 2 by the
parity of its electrons. For 3d metals that is often not the ground state:
low-spin Co(III) d6 reduced to Co(II) is usually a high-spin d7 quartet. With
a redox-active (non-innocent) ligand the electron may not touch the metal at
all, which classic cannot know either, so the warning stays and does not
claim a metal-centred electron. Nothing classic computes changes.

Red on origin/main: the two tests that expect the warning.
"""

from __future__ import annotations

import logging
from pathlib import Path
from unittest import mock

from delfin.workflows.engine import classic

WARNING_HEAD = "[classic] method=classic computes every oxidised and reduced state"


def _classic_warnings(root: Path, caplog, *, metals, oxidation_steps="", reduction_steps="") -> list:
    config = {"charge": 0, "oxidation_steps": oxidation_steps,
              "reduction_steps": reduction_steps, "ESD_modul": "no"}
    kwargs = {
        "solvent": "water", "metals": metals, "metal_basisset": "def2-TZVP",
        "main_basisset": "def2-SVP", "broken_sym": "", "total_electrons_txt": 100,
        "ground_multiplicity": 1, "include_excited_jobs": False,
        "input_file_path": str(root / "input.txt"), "output_initial": str(root / "initial.inp"),
        **{key: str(root / f"{key}.xyz") for key in
           ("xyz_file", "xyz_file2", "xyz_file3", "xyz_file4", "xyz_file8")},
        **{key: str(root / f"{key}.inp") for key in
           ("output_file5", "output_file6", "output_file7", "output_file8",
            "output_file9", "output_file10")},
    }
    manager = mock.Mock()
    manager.derive_core_bounds.return_value = (1, 2, 2)
    manager._jobs = {}
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        classic._populate_classic_jobs(manager, config, kwargs)
    jobs = [call.args[0].job_id for call in manager.add_job.call_args_list]
    assert jobs, "the classic redox jobs are still queued"
    return [r.getMessage() for r in caplog.records if r.getMessage().startswith(WARNING_HEAD)]


def test_a_cobalt_iii_complex_with_a_reduction_is_warned_once(tmp_path, caplog):
    """[Co(NH3)6]3+ reduced: the lowest-spin Co(II) doublet is usually not the ground state."""
    said = _classic_warnings(tmp_path, caplog, metals=["Co"], reduction_steps="1,2",
                             oxidation_steps="1")
    assert len(said) == 1, said
    assert "lowest spin state its electron parity allows" in said[0]
    assert "Co(III) d6" in said[0] and "quartet" in said[0]
    assert "method=OCCUPIER" in said[0]
    assert "(Co)" in said[0]


def test_an_organic_molecule_is_not_warned(tmp_path, caplog):
    assert _classic_warnings(tmp_path, caplog, metals=[], oxidation_steps="1",
                             reduction_steps="1") == []


def test_a_ligand_centred_oxidation_is_still_warned_without_claiming_the_metal(tmp_path, caplog):
    """An iron catecholate oxidised to the semiquinone: the electron leaves the
    ligand, not the metal. Classic cannot see that, so the warning stays, and
    it says the electron may go to the metal or a redox-active ligand."""
    said = _classic_warnings(tmp_path, caplog, metals=["Fe"], oxidation_steps="1")
    assert len(said) == 1, said
    text = said[0].lower()
    assert "metal or a redox-active ligand" in text
    assert "metal-centred" not in text and "metal-centered" not in text
    assert "the metal is oxidised" not in text and "the metal is reduced" not in text


def test_a_metal_complex_without_a_redox_step_is_not_warned(caplog):
    with caplog.at_level(logging.WARNING):
        classic._warn_classic_lowest_spin({"oxidation_steps": "", "reduction_steps": ""}, ["Co"])
    assert not [r for r in caplog.records if r.getMessage().startswith(WARNING_HEAD)]
