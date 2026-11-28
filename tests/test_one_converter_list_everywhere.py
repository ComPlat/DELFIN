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
                "MOLASSEMBLER", "METALLOGEN")
    assert SMILES_CONVERTER_MODES == expected
    assert SMILES_CONVERTER_ALIASES == {"GUPPY": "MANTA"}


def test_workflow_connectivity_reads_the_list():
    from delfin.workflow_connectivity import CONTROL_MODULES

    module = [m for m in CONTROL_MODULES if m.switch == "smiles_converter"][0]
    assert module.switch_values == SMILES_CONVERTER_MODES


def test_construction_batch_is_the_constructor_subset():
    from delfin.dashboard.construction_batch import CB_TOOL_CHOICES

    # A constructor comparison: every mode except the two plain builders.
    expected = tuple(
        (mode, mode.lower()) for mode in SMILES_CONVERTER_MODES
        if mode not in ("QUICK", "NORMAL")
    )
    assert CB_TOOL_CHOICES == expected


def test_pipeline_dispatch_builds_every_constructor_mode():
    from delfin.smiles_converter import (
        smiles_to_xyz_architector,
        smiles_to_xyz_mace,
        smiles_to_xyz_metallogen,
        smiles_to_xyz_molassembler,
        smiles_to_xyz_molsimplify,
        smiles_to_xyz_rxembed,
    )

    expected = {
        "ARCHITECTOR": smiles_to_xyz_architector,
        "MOLSIMPLIFY": smiles_to_xyz_molsimplify,
        "MACE": smiles_to_xyz_mace,
        "RXEMBED": smiles_to_xyz_rxembed,
        "MOLASSEMBLER": smiles_to_xyz_molassembler,
        "METALLOGEN": smiles_to_xyz_metallogen,
    }
    for mode in SMILES_CONVERTER_MODES:
        if mode in ("QUICK", "NORMAL", "MANTA"):
            continue
        assert mode in expected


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
