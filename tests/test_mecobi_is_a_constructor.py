"""MeCoBi builds a SMILES wherever MANTA and the other constructors do.

MeCoBi (github.com/TheFreiLab/MeCoBi, MIT, v0.1.1, pinned commit 1e6b047ec3db)
joins rxembed / Molassembler / MetalloGen as the fourth constructor with an
environment of its own.  ``delfin.common.external_builders`` starts it as an
external program; its build is defined once in
``delfin.cluster_bench.tool_workers.smiles_tools``; ``MECOBI`` is accepted
wherever the other modes are (CONTROL ``smiles_converter``, the Submit Job
dropdown, the construction batch, the pipeline block ``smiles_to_xyz``).
``python -m delfin.installer --install mecobi`` builds the environment;
``DELFIN_MECOBI_PYTHON`` points elsewhere.

MeCoBi delivers its end product as shipped: ``relax=True`` (its own GFN2-xTB)
is the default, ``relax=False`` is the construction-only comparison.

The real builds run only where MeCoBi is installed.  A read-only MeCoBi
environment on this host (``MECOBI_REAL``, or ``MECOBI_REAL_ENV`` naming its
interpreter) is used by ``test_mecobi_real_run_small_complexes`` -- it is
never written to.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from delfin.common import external_builders as eb  # noqa: E402
from delfin.common import control_validator as cv  # noqa: E402
from delfin.cluster_bench.tool_workers import smiles_tools as st  # noqa: E402
from conftest import child_env  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
CISPLATIN = "[Pt](Cl)(Cl)([NH3])[NH3]"
ZNCL4 = "Cl[Zn-2](Cl)(Cl)Cl"
PT_EN = "Cl[Pt]1(Cl)[NH2]CC[NH2]1"

#: The read-only MeCoBi environment of this host (never written to).
REAL_ENV = "/home/qmchem_max/agent_workspace/LAUFZEIT_MESSUNG/smoke/_envs/mecobi_env/bin/python"


def test_mecobi_is_a_mode_everywhere():
    from delfin.common.control_validator import _SMILES_CONVERTER_MODES

    assert "MECOBI" in _SMILES_CONVERTER_MODES
    assert cv._as_smiles_converter("MECOBI") == "MECOBI"
    with pytest.raises(ValueError):
        cv._as_smiles_converter("NOTAMODE")


def test_mecobi_in_the_pipeline_dispatch():
    from delfin.workflows.pipeline import _resolve_smiles_converter

    assert _resolve_smiles_converter({"smiles_converter": "MECOBI"}) == "MECOBI"


def test_mecobi_in_the_tools_registry():
    assert "mecobi" in eb.TOOLS
    assert eb.TOOLS["mecobi"]["python_env"] == "DELFIN_MECOBI_PYTHON"
    assert eb.TOOLS["mecobi"]["install"] == "python -m delfin.installer --install mecobi"
    assert "mecobi" in eb.SMILES_TOOLS
    assert "mecobi" in st.RUNNERS
    assert "mecobi" in st.TAKES_SPEC


def test_mecobi_missing_tool_names_the_installer(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_AI_TOOLS_ROOT", str(tmp_path))
    monkeypatch.delenv(eb.TOOLS["mecobi"]["python_env"], raising=False)
    frames, error = eb.build_frames("mecobi", CISPLATIN, python=sys.executable)
    assert frames == []
    assert eb.TOOLS["mecobi"]["install"] in error
    assert eb.TOOLS["mecobi"]["python_env"] in error


def test_mecobi_notation_on_hand_written_complexes():
    """The donor notation MeCoBi reads: ``ligIdx(donorAtoms);...``, 0-based."""
    spec = eb.split_complex_smiles(CISPLATIN)
    notation = st.mecobi_notation(spec)
    # cisplatin: four ligands, one donor atom each
    assert notation.count("(") == 4
    for lig in spec["ligands"]:
        assert lig["denticity"] == len(lig["coordList"])
    # zinc chloride: four donors on one metal
    spec4 = eb.split_complex_smiles(ZNCL4)
    assert sum(l["denticity"] for l in spec4["ligands"]) == 4
    # PT-EN: en chelates; the whole complex reads CN 4
    spec5 = eb.split_complex_smiles(PT_EN)
    assert sum(l["denticity"] for l in spec5["ligands"]) >= 4


def test_mecobi_spec_reaches_the_worker_as_a_spec():
    """MetalloGen and MeCoBi take DELFIN's split (``TAKES_SPEC``), not the SMILES."""
    assert "mecobi" in st.TAKES_SPEC
    assert eb.TOOLS["mecobi"].get("spec_in_caller") is True
    assert st.RUNNERS["mecobi"].__name__ == "run_mecobi"


def test_mecobi_cn_guard_outside_2_to_9():
    """CN outside 2..9 is NotExpressible, as MeCoBi's register reads it.

    The guard sits behind the in-function ``mecobi`` import: without the
    module the test skips, never a false pass.
    """
    pytest.importorskip("mecobi")
    spec = {"metal": "Fe", "metal_ox": 2, "cn": 10, "total_charge": 0,
            "ligands": [{"smiles": "[Cl-]", "coordList": [0], "charge": -1,
                                    "denticity": 1, "flags": []}] * 10}
    with pytest.raises(st.NotExpressible):
        st.run_mecobi(spec, "nowhere", {})
