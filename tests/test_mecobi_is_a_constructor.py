"""MeCoBi builds a SMILES wherever MANTA and the other constructors do.

MeCoBi (github.com/TheFreiLab/MeCoBi, MIT, v0.1.1, pinned commit 1e6b047ec3db)
joins rxembed / Molassembler / MetalloGen as the fourth constructor with an
environment of its own.  ``delfin.common.external_builders`` starts it as an
external program; its build is defined once in
``delfin.cluster_bench.tool_workers.smiles_tools``; ``MECOBI`` is accepted
wherever the other modes are (CONTROL ``smiles_converter``, the Submit Job
dropdown, the structure editor's button, the pipeline block ``smiles_to_xyz``);
the construction batch offers it once the cluster batch has a worker for it.
``python -m delfin.installer --install mecobi`` builds the environment;
``DELFIN_MECOBI_PYTHON`` points elsewhere.

MeCoBi delivers its end product as shipped: ``relax=True`` (its own GFN2-xTB)
is the default, ``relax=False`` (CONTROL ``MECOBI_RELAX=no``) is the
construction-only comparison.

The real builds run only where MeCoBi is installed: the interpreter
``DELFIN_MECOBI_PYTHON`` names, or the environment the installer built.
"""

from __future__ import annotations

import os
import subprocess
import sys

import pytest

pytest.importorskip("rdkit")

from delfin.common import external_builders as eb  # noqa: E402
from delfin.common import control_validator as cv  # noqa: E402
from delfin.cluster_bench.tool_workers import smiles_tools as st  # noqa: E402

CISPLATIN = "[Pt](Cl)(Cl)([NH3])[NH3]"
ZNCL4 = "Cl[Zn-2](Cl)(Cl)Cl"
PT_EN = "Cl[Pt]1(Cl)[NH2]CC[NH2]1"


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


def test_control_offers_the_no_relaxation_switch(monkeypatch):
    """MECOBI_RELAX: yes (default, as shipped) or no (construction only); it reaches the build."""
    from delfin import smiles_converter
    from delfin.define import TEMPLATE

    # Not a template line: MeCoBi runs as shipped (relax) unless CONTROL says otherwise.
    assert "MECOBI_RELAX" not in TEMPLATE
    base = {"charge": "0", "method": "classic"}
    assert cv.validate_control_config(dict(base, MECOBI_RELAX="no"))["MECOBI_RELAX"] == "no"
    assert cv.validate_control_config(dict(base))["MECOBI_RELAX"] == "yes"
    calls = []

    def stub(tool, smiles, **kwargs):
        calls.append(kwargs)
        return [("Pt 0 0 0", 1, "MeCoBi x")], None

    monkeypatch.setattr(eb, "build_frames", stub)
    smiles_converter.smiles_to_xyz_with("MECOBI", CISPLATIN, {"MECOBI_RELAX": "yes"})
    smiles_converter.smiles_to_xyz_with("MECOBI", CISPLATIN, {})
    smiles_converter.smiles_to_xyz_with("MECOBI", CISPLATIN, {"MECOBI_RELAX": "no"})
    assert calls == [{}, {}, {"options": {"relax": False}}]


# -- the real builds, where MeCoBi is ----------------------------------------------------

def _mecobi_python():
    """MeCoBi's interpreter, or skip."""
    python = eb.tool_python("mecobi")
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PYTHONNOUSERSITE"] = "1"
    try:
        ok = subprocess.run([python, "-c", "import mecobi"], timeout=300, env=env,
                            capture_output=True).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        ok = False
    if not ok:
        pytest.skip("MeCoBi is not installed in %s (set DELFIN_MECOBI_PYTHON or run %s)"
                    % (python, eb.TOOLS["mecobi"]["install"]))
    return python


def _atom_symbols_of(body):
    return sorted(row.split()[0] for row in body.splitlines() if row.strip())


def test_mecobi_builds_every_geometry_of_cn4_without_relaxation(monkeypatch):
    monkeypatch.setenv("DELFIN_MECOBI_PYTHON", _mecobi_python())
    frames, error = eb.build_frames("mecobi", ZNCL4, options={"relax": False})
    assert error is None, error
    assert frames and all(_atom_symbols_of(b) == ["Cl"] * 4 + ["Zn"] for b, _n, _l in frames)
    geoms = {label.split()[1].split("-geom")[0] for _b, _n, label in frames}
    assert len(geoms) >= 2, geoms                    # every geometry of CN 4
    assert all("E =" not in label for _b, _n, label in frames)


def test_mecobi_relaxes_as_shipped_and_ranks_by_its_energy(monkeypatch):
    monkeypatch.setenv("DELFIN_MECOBI_PYTHON", _mecobi_python())
    frames, error = eb.build_frames("mecobi", CISPLATIN)
    assert error is None, error
    assert frames and all("GFN2-xTB" in label for _b, _n, label in frames)
    energies = [float(label.split("E = ")[1].split()[0]) for _b, _n, label in frames]
    assert energies == sorted(energies)


def test_mecobi_refuses_a_coordination_number_it_has_no_geometry_for(monkeypatch):
    monkeypatch.setenv("DELFIN_MECOBI_PYTHON", _mecobi_python())
    frames, error = eb.build_frames(
        "mecobi", "Cl[Fe-8](Cl)(Cl)(Cl)(Cl)(Cl)(Cl)(Cl)(Cl)Cl", options={"relax": False})
    assert frames == [] and "CN 10" in error
