"""ETKDG in the Submit tab builds in the job what the editor showed (gap S5).

Before: step 2's "ETKDG - organic conformer ensemble" had no CONTROL converter,
so a submitted job kept its own builder line -- with the template's
PRESET=STANDARD that is AUTO, MANTA2 + Molassembler -- while the editor showed
the ETKDG ensemble.  Now smiles_converter=ETKDG is a mode of the one converter
list: the open builder line gets it, the job builds the same ensemble
(through the constructor funnel under a PRESET, its first frame without one),
and a metal SMILES is refused, never built by another tool.  AUTO's default
route is not touched.
"""
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from delfin.common import etkdg_builder  # noqa: E402

if not etkdg_builder.can_run():         # pragma: no cover - RDKit without MMFF
    pytest.skip("the ETKDG builder cannot run here", allow_module_level=True)

ORGANIC = "C[C@H](N)C(=O)OCc1ccccc1"     # one stereocentre, a few rotors
METAL = "Cl[Cu]Cl"


def _rows(body):
    return [line.split() for line in str(body).splitlines() if len(line.split()) >= 4]


def _preview(smiles):
    """What the editor's ETKDG button builds (headless)."""
    from delfin.dashboard import structure_editor
    result = structure_editor._run_external_build(smiles, "etkdg")
    assert not result.get("error"), result.get("error")
    return [_rows(item[0]) for item in result["isomers"]]


def _submitted_config(tmp_path, method):
    """The CONTROL a job sent from the Submit tab's 'delfin' entry reads."""
    from delfin import define
    from delfin.config import read_control_file
    from delfin.dashboard import submit_form, submit_plan
    text = submit_form.control_as_submitted("delfin", define.TEMPLATE, lambda: None)
    text = submit_plan.builder_into(text, method)
    for key, value in (("method", "classic"), ("solvent", "water")):
        if not submit_plan.value_of(text, key):
            text = submit_plan.set_control_value(text, key, value)
    control = tmp_path / "CONTROL.txt"
    control.write_text(text.replace("[CHARGE]", "0"), encoding="utf-8")
    return text, read_control_file(str(control))


def test_the_etkdg_method_has_a_job_converter_and_stays_off_the_cluster_offer():
    from delfin.dashboard import submit_form
    assert submit_form.converter_for("ETKDG") == "ETKDG"
    assert submit_form.preview_tool("ETKDG") == "etkdg"
    # it builds in this interpreter, as it did before it had a converter
    assert not submit_form.offers_the_cluster("ETKDG", True)


def test_the_control_key_accepts_etkdg():
    from delfin.common.control_validator import _as_smiles_converter, normalize_smiles_converter_mode
    assert _as_smiles_converter("etkdg") == "ETKDG"
    assert normalize_smiles_converter_mode("ETKDG") == "ETKDG"


def test_an_open_builder_line_gets_etkdg(tmp_path):
    from delfin.dashboard import submit_plan
    from delfin.workflows import pipeline
    text, config = _submitted_config(tmp_path, "ETKDG")
    assert submit_plan.value_of(text, "smiles_converter") == "ETKDG"
    assert submit_plan.control_builder(text) == "ETKDG"
    assert pipeline._resolve_smiles_converter(config) == "ETKDG"


def test_a_submitted_job_builds_the_previews_ensemble(tmp_path):
    """The template's PRESET sends the SMILES through the funnel: its pool is
    the editor's ensemble, frame for frame."""
    from delfin.workflows import constructor_funnel, pipeline
    _text, config = _submitted_config(tmp_path, "ETKDG")
    converter = pipeline._resolve_smiles_converter(config)
    assert pipeline._wants_constructor_funnel(config, converter)
    plan = constructor_funnel.funnel_plan(config, converter, ORGANIC)
    assert plan.tools == ["etkdg"]
    pool, _log = constructor_funnel.build_pool(ORGANIC, plan, pipeline._manta_run_settings(config), config)
    preview = _preview(ORGANIC)
    assert len(preview) > 1
    assert [_rows("\n".join(c.coords)) for c in pool] == preview


def test_a_job_without_a_preset_starts_from_the_previews_first_frame(tmp_path):
    from delfin.workflows import pipeline
    start = tmp_path / "start.txt"
    pipeline.build_smiles_geometry(ORGANIC, "ETKDG", start, {})
    assert _rows(start.read_text(encoding="utf-8")) == _preview(ORGANIC)[0]


def test_etkdg_conformers_reaches_the_control_build(monkeypatch):
    from delfin import smiles_converter
    from delfin.common import external_builders
    seen = []

    def fake_first(tool, smiles, **kwargs):
        seen.append((tool, kwargs.get("options")))
        return "C 0 0 0", None

    monkeypatch.setattr(external_builders, "build_first_xyz", fake_first)
    smiles_converter.smiles_to_xyz_with("ETKDG", "CCCC", {"ETKDG_CONFORMERS": "7"})
    smiles_converter.smiles_to_xyz_with("ETKDG", "CCCC", {"ETKDG_CONFORMERS": "[N]"})
    smiles_converter.smiles_to_xyz_with("ETKDG", "CCCC", {})
    assert seen == [("etkdg", {"conformers": "7"}), ("etkdg", None), ("etkdg", None)]


def test_a_metal_smiles_is_refused_not_built_by_another_tool(tmp_path):
    from delfin.workflows import pipeline
    with pytest.raises(ValueError) as err:
        pipeline.build_smiles_geometry(METAL, "ETKDG", tmp_path / "start.txt", {})
    assert "metal" in str(err.value).lower()
    assert not (tmp_path / "start.txt").exists()


def test_autos_default_route_for_an_organic_smiles():
    # On by default since 31.12.2026 (tests/test_auto_organic_route_is_the_default.py);
    # switched off it is the route this converter's PR left untouched.
    from delfin.common import auto_builder
    assert auto_builder.route_constructors("CCO", ["manta2", "molassembler"], environ={}) == [
        "etkdg", "manta2", "molassembler"]
    assert auto_builder.route_constructors("CCO", ["manta2", "molassembler"],
                                           environ={"AUTO_ORGANIC_ROUTE": "no"}) == [
        "manta2", "molassembler"]


@pytest.mark.parametrize("smiles", [METAL, "[Na+].CC(=O)[O-]"])
def test_a_metal_smiles_sent_from_the_submit_tab_builds_nothing_else(tmp_path, smiles):
    """The Submit tab's PRESET sends the SMILES through the funnel: there too a
    metal (also a metal counter-ion) is refused, no other tool steps in, and
    the message says what to do."""
    from delfin.workflows import constructor_funnel, pipeline
    _text, config = _submitted_config(tmp_path, "ETKDG")
    converter = pipeline._resolve_smiles_converter(config)
    assert pipeline._wants_constructor_funnel(config, converter)
    plan = constructor_funnel.funnel_plan(config, converter, smiles)
    assert plan.tools == ["etkdg"]
    assert not plan.substitutable
    pool, log = constructor_funnel.build_pool(smiles, plan, pipeline._manta_run_settings(config), config)
    assert pool == []
    text = " ".join(log)
    assert "metal" in text and "choose AUTO" in text
    assert "normal" not in text
