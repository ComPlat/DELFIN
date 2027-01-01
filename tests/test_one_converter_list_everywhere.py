"""One list, everywhere: SMILES_CONVERTER_MODES is the single source of truth.

Every place that offers a choice of constructor reads the same tuple, and the
smiles_to_xyz adapter builds through the same dispatch the pipeline uses.  The
adapter's unset default keeps the behaviour it always had: the plain RDKit
route, byte-identical output.
"""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from delfin.common.control_validator import (  # noqa: E402
    SMILES_CONVERTER_ALIASES,
    SMILES_CONVERTER_MODES,
    normalize_smiles_converter_mode,
    _as_smiles_converter,
)


def test_control_validator_is_the_source():
    expected = ("QUICK", "NORMAL", "MANTA", "ARCHITECTOR",
                "MOLSIMPLIFY", "MACE", "RXEMBED",
                "MOLASSEMBLER", "METALLOGEN", "MECOBI", "ETKDG")
    assert SMILES_CONVERTER_MODES == expected
    assert SMILES_CONVERTER_ALIASES == {"GUPPY": "MANTA"}


def test_workflow_connectivity_reads_the_list():
    from delfin.workflow_connectivity import CONTROL_MODULES

    module = [m for m in CONTROL_MODULES if m.switch == "smiles_converter"][0]
    assert module.switch_values == SMILES_CONVERTER_MODES


def test_construction_batch_offers_every_constructor_the_cluster_batch_can_run():
    from delfin.cluster_bench.provenance import TOOLS
    from delfin.dashboard.construction_batch import CB_TOOL_CHOICES

    # A constructor comparison: every mode except the two plain builders, and only
    # those the cluster batch has a worker for -- a choice it cannot run is not offered.
    expected = tuple(
        (mode, mode.lower()) for mode in SMILES_CONVERTER_MODES
        if mode not in ("QUICK", "NORMAL") and mode.lower() in TOOLS
    )
    assert CB_TOOL_CHOICES == expected
    assert all(tool in TOOLS for _label, tool in CB_TOOL_CHOICES)
    assert ("MECOBI", "mecobi") in CB_TOOL_CHOICES     # the cluster batch now has its worker
    assert len(CB_TOOL_CHOICES) == 8


def test_one_table_builds_every_external_constructor():
    from delfin import smiles_converter

    assert set(smiles_converter.CONSTRUCTOR_BUILDS) == (
        set(SMILES_CONVERTER_MODES) - {"QUICK", "NORMAL", "MANTA"})
    for mode, name in smiles_converter.CONSTRUCTOR_BUILDS.items():
        assert callable(getattr(smiles_converter, name)), mode


def test_no_hand_typed_converter_list_is_left_in_the_source():
    """Three or more mode names written one after another, outside the one list."""
    import re
    from pathlib import Path

    import delfin

    names = "|".join(SMILES_CONVERTER_MODES)
    pattern = re.compile(r"['\"](?:%s)['\"]\s*,\s*['\"](?:%s)['\"]\s*,\s*['\"](?:%s)['\"]"
                         % (names, names, names))
    root = Path(delfin.__file__).parent
    found = []
    for path in root.rglob("*.py"):
        if path.name == "control_validator.py" or "agent/pack" in path.as_posix():
            continue
        flat = re.sub(r"\s+", " ", path.read_text(encoding="utf-8", errors="replace"))
        if pattern.search(flat):
            found.append(str(path.relative_to(root)))
    assert found == []


def test_the_old_guppy_spellings_build_as_before(tmp_path, monkeypatch):
    """smiles_converter=GUPPY is MANTA; a bare GUPPY=yes that skipped config parsing is the
    'GUPPY' marker the CONTROL route builds as NORMAL, as it always did."""
    from delfin import smiles_converter
    from delfin.workflows import pipeline

    assert pipeline._resolve_smiles_converter({"smiles_converter": "guppy"}) == "MANTA"
    assert pipeline._resolve_smiles_converter({"GUPPY": "yes"}) == "GUPPY"
    assert pipeline._resolve_smiles_converter({}) == "NORMAL"
    calls = []
    monkeypatch.setattr(smiles_converter, "smiles_to_xyz",
                        lambda smi: (calls.append(smi) or "C 0 0 0", None))
    pipeline.build_smiles_geometry("C", "GUPPY", tmp_path / "start.txt", {})
    assert calls == ["C"] and (tmp_path / "start.txt").read_text() == "C 0 0 0"


def test_the_thermodynamics_workflow_builds_through_the_same_table(tmp_path, monkeypatch):
    from delfin import smiles_converter
    from delfin.stability_constant import _convert_smiles_and_write

    monkeypatch.setattr(smiles_converter, "smiles_to_xyz_mecobi", lambda smi: ("Pt 0 0 0", None))
    path = _convert_smiles_and_write("[Pt]", tmp_path, converter="MECOBI")
    assert path.read_text() == "Pt 0 0 0"


def test_the_messages_name_every_mode():
    from delfin.config import _MISSING_KEY_MESSAGES

    with pytest.raises(ValueError, match="MECOBI, or ETKDG"):
        normalize_smiles_converter_mode("NOT_A_MODE")
    assert ", ".join(SMILES_CONVERTER_MODES) in _MISSING_KEY_MESSAGES["smiles_converter"]


def test_adapter_param_choices_are_the_list():
    from delfin.tools.adapters.smiles import SmilesToXyzAdapter

    adapter = SmilesToXyzAdapter()
    param = [p for p in adapter.params if p.name == "converter"][0]
    assert tuple(param.enum) == SMILES_CONVERTER_MODES


def test_describe_key_exposes_the_choices():
    from delfin.tools._keys import get_key

    spec = get_key("smiles_converter")
    assert spec is not None
    assert tuple(spec.enum) == SMILES_CONVERTER_MODES


def test_normalisation_accepts_the_shared_spellings():
    assert normalize_smiles_converter_mode("guppy") == "MANTA"
    assert normalize_smiles_converter_mode("") == ""
    for mode in SMILES_CONVERTER_MODES:
        assert normalize_smiles_converter_mode(mode.lower()) == mode
        assert _as_smiles_converter(mode) == mode


# -- the adapter's unset default: byte-identical to before ---------------------------

def _run(tmp_path, smiles, **kwargs):
    from delfin.tools.adapters.smiles import SmilesToXyzAdapter

    adapter = SmilesToXyzAdapter()
    work = tmp_path / "probe"
    work.mkdir(parents=True, exist_ok=True)
    return adapter.execute(work, smiles=smiles, **kwargs)


def test_unset_converter_output_is_unchanged(tmp_path):
    res = _run(tmp_path, "CCO")
    assert res.data["converter"] == ""
    xyz = (tmp_path / "probe" / "structure.xyz").read_text()
    lines = xyz.splitlines()
    assert lines[0] == "9"
    assert lines[1] == "Generated from CCO"
    assert lines[2].startswith("C")


def test_unset_converter_matches_the_old_route_byte_for_byte(tmp_path):
    from delfin.smiles_converter import smiles_to_xyz

    for smiles in ("CCO", "[Pt](Cl)(Cl)([NH3])[NH3]"):
        res = _run(tmp_path, smiles)  # noqa: F841 -- res.data checked inside _run callers
        xyz_content, error = smiles_to_xyz(smiles)
        assert error is None
        lines = [l for l in xyz_content.strip().splitlines() if l.strip()]
        expected = "{}\nGenerated from {}\n{}\n".format(
            len(lines), smiles, "\n".join(lines)
        )
        written = (tmp_path / "probe" / "structure.xyz").read_text()
        assert written == expected


def test_named_mode_runs_through_the_pipeline_dispatch(tmp_path):
    res = _run(tmp_path, "CCO", converter="quick")
    assert res.data["converter"] == "QUICK"
    xyz = (tmp_path / "probe" / "structure.xyz").read_text()
    lines = xyz.splitlines()
    assert lines[0] == "9"
    assert lines[1] == "Generated from CCO"


def test_unknown_mode_is_rejected():
    with pytest.raises(ValueError):
        normalize_smiles_converter_mode("NOT_A_MODE")
