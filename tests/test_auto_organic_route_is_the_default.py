"""AUTO for metal-free SMILES: the organic route by default, Molassembler out
where the SMILES sets stereo, Convert and Convert + UFF as previews only
(user, 31.12.2026).

(1) AUTO_ORGANIC_ROUTE is on by default: a metal-free SMILES builds ETKDG
    first, everywhere a CONTROL comes from -- the validator's default, the
    Submit tab's template (define.TEMPLATE, which --define writes), the
    dashboard's DEFAULT_CONTROL -- and the code (auto_builder) agree.  A metal
    builds as before.  AUTO_ORGANIC_ROUTE=no is the freeze leg: AUTO's route of
    main, tool for tool (tests/fixtures/etkdg_off_route_main.json).
(2) Molassembler enumerates every stereoisomer and does not keep the one the
    SMILES declares (74.6 % of its frames with the wrong R/S or E/Z on 200 COD
    organics), so the organic route leaves it out for a SMILES that sets R/S
    or E/Z -- in the route and as a fallback.
(3) Convert and Convert + UFF show what no job converter builds, so they are
    marked previews and write no builder of their own: the job builds with the
    CONTROL's builder (an open line gets the PRESET's, AUTO under STANDARD).
"""
import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from delfin.common import auto_builder  # noqa: E402
from delfin.workflows import constructor_funnel  # noqa: E402

ORGANIC_RS = "C[C@H](N)C(=O)OCc1ccccc1"          # one declared stereocentre
ORGANIC_EZ = "C/C=C/C(=O)OCC"                     # one declared E double bond
ORGANIC_FLAT = "CC(=O)Nc1ccc(O)cc1"               # nothing to declare
METAL_RS = "N[C@@H](C)C(=O)O[Cu]Cl"               # stereo, but a metal
ALL = ["manta2", "molassembler", "rxembed", "normal"]
FIXTURE = Path(__file__).parent / "fixtures" / "etkdg_off_route_main.json"
MAIN_OFF = json.loads(FIXTURE.read_text())


@pytest.fixture(autouse=True)
def _no_switch_in_the_environment(monkeypatch):
    monkeypatch.delenv("AUTO_ORGANIC_ROUTE", raising=False)
    monkeypatch.delenv("ETKDG_CONFORMERS", raising=False)
    monkeypatch.setattr(auto_builder, "installed_tools", lambda *a, **k: list(ALL))


def _plan(config, smiles):
    return constructor_funnel.funnel_plan(dict(config), "AUTO", smiles)


def _read(tmp_path, text):
    from delfin.config import read_control_file
    from delfin.dashboard import submit_plan
    for key, value in (("method", "classic"), ("solvent", "water"), ("smiles_converter", "AUTO")):
        if not submit_plan.value_of(text, key):
            text = submit_plan.set_control_value(text, key, value)
    control = tmp_path / "CONTROL.txt"
    control.write_text(text.replace("[CHARGE]", "0"), encoding="utf-8")
    return read_control_file(str(control))


# ----------------------------------------------------------------- (1) default on

def test_the_validator_default_is_on_and_reads_an_open_line_as_on():
    from delfin.common import control_validator as cv
    spec = next(s for s in cv.CONTROL_FIELD_SPECS if s.name == "AUTO_ORGANIC_ROUTE")
    assert spec.default == "yes"
    coerce = spec.coerce
    assert [coerce(v) for v in ("", None, "[yes|no]", "yes", "no", "off")] == [
        "yes", "yes", "yes", "yes", "no", "no"]
    with pytest.raises(ValueError):
        coerce("maybe")


@pytest.mark.parametrize("where", ["define.TEMPLATE", "--define", "dashboard DEFAULT_CONTROL"])
def test_every_control_source_builds_etkdg_first_for_an_organic_smiles(tmp_path, where):
    from delfin import define
    from delfin.dashboard.constants import DEFAULT_CONTROL
    if where == "define.TEMPLATE":
        text = define.TEMPLATE
    elif where == "--define":
        define.create_control_file(str(tmp_path / "defined" / "CONTROL.txt"))
        text = (tmp_path / "defined" / "CONTROL.txt").read_text(encoding="utf-8")
    else:
        text = DEFAULT_CONTROL
    assert "AUTO_ORGANIC_ROUTE" not in text      # the template leaves it to the code default
    config = _read(tmp_path, text)
    assert str(config.get("AUTO_ORGANIC_ROUTE", "")).lower() in ("", "yes")
    plan = _plan(config, ORGANIC_FLAT)
    assert plan.tools[0] == "etkdg", plan.tools
    assert any(n.startswith("AUTO_ORGANIC_ROUTE: ETKDG builds first") for n in plan.notes)


def test_the_code_default_is_on():
    assert auto_builder.route_constructors(ORGANIC_FLAT, ALL, environ={}) == [
        "etkdg", "manta2", "molassembler"]
    assert auto_builder.route_constructors(ORGANIC_FLAT, ALL, environ={"AUTO_ORGANIC_ROUTE": ""}) == [
        "etkdg", "manta2", "molassembler"]


def test_the_rule_table_stamp_moved_with_the_default():
    assert auto_builder.RULE_TABLE_VERSION == "auto-2026-12-31"


# The freeze leg (AUTO_ORGANIC_ROUTE=no == main, tool for tool and note for
# note but the stamp): tests/test_etkdg_route_off_identical.py.

@pytest.mark.parametrize("key", sorted(k for k in MAIN_OFF if any(
    m in k.split("|")[0] for m in ("[Fe", "[Cu", "[Pt", "[Co", "[Ni", "[Ru", "[Zn", "[Pd", "[Ir", "[Mn", "[Cr"))))
def test_a_metal_builds_as_on_main_with_the_default(key, monkeypatch):
    smiles, installed, config = key.split("|")
    monkeypatch.setattr(auto_builder, "installed_tools", lambda *a, **k: installed.split(","))
    assert _plan(json.loads(config), smiles).tools == MAIN_OFF[key]["tools"]


def test_the_paper_judge_environment_does_not_reach_the_route(monkeypatch):
    """Paper 1 read its structures with the paper_2026 judge configuration and
    built them with MANTA, not AUTO: neither the judge file names the switch,
    nor does a MANTA plan ask the AUTO route."""
    from delfin.common import weddell_judge
    env = weddell_judge.config_env("paper_2026")
    assert not any(k.startswith("AUTO_") for k in env)
    for k, v in env.items():
        monkeypatch.setenv(k, str(v))

    def _no_route(*a, **k):
        raise AssertionError("a MANTA plan asked the AUTO route")

    monkeypatch.setattr(auto_builder, "route", _no_route)
    plan = constructor_funnel.funnel_plan({}, "MANTA", ORGANIC_FLAT)
    assert "etkdg" not in plan.tools


# ------------------------------------------------- (2) Molassembler out for stereo

@pytest.mark.parametrize("smiles", [ORGANIC_RS, ORGANIC_EZ])
def test_a_smiles_that_sets_stereo_builds_without_molassembler(smiles):
    plan = _plan({}, smiles)
    assert plan.tools == ["etkdg", "manta2"]
    assert plan.left_out == ["molassembler"]
    assert any("molassembler left out" in n for n in plan.notes), plan.notes
    # no rxembed slips in for the missing Molassembler
    assert not any("rxembed builds in its place" in n for n in plan.notes)


def test_a_smiles_without_stereo_keeps_molassembler():
    plan = _plan({}, ORGANIC_FLAT)
    assert plan.tools == ["etkdg", "manta2", "molassembler"]
    assert plan.left_out == []


def test_a_metal_with_stereo_keeps_molassembler():
    plan = _plan({}, METAL_RS)
    assert plan.tools == ["manta2", "molassembler"]
    assert plan.left_out == []


def test_switched_off_a_stereo_smiles_keeps_molassembler():
    plan = _plan({"AUTO_ORGANIC_ROUTE": "no"}, ORGANIC_RS)
    assert plan.tools == ["manta2", "molassembler"]


def test_what_the_route_left_out_is_no_fallback_either():
    assert auto_builder.substitute_for("etkdg", ["etkdg", "manta2"], ALL,
                                       left_out=("molassembler",)) == "rxembed"
    assert auto_builder.substitute_for("etkdg", ["etkdg", "manta2"], ALL) == "molassembler"


def test_a_failed_etkdg_build_does_not_bring_molassembler_back(monkeypatch):
    built = []

    def fake_build_one(tool, smiles, settings, config, best):
        built.append(tool)
        if tool == "etkdg":
            return [], "ETKDG embedded nothing", None
        return [(["C 0 0 0"], f"{tool} frame")], None, None

    monkeypatch.setattr(constructor_funnel, "_build_one", fake_build_one)
    plan = _plan({}, ORGANIC_RS)
    _pool, log = constructor_funnel.build_pool(ORGANIC_RS, plan, {}, {})
    assert "molassembler" not in built, (built, log)
    assert built[:2] == ["etkdg", "manta2"]


# ------------------------------------------------- (3) Convert: previews only

@pytest.mark.parametrize("method", ["CONVERT", "UFF"])
def test_convert_and_convert_uff_are_marked_previews_without_a_job_converter(method):
    from delfin.dashboard import submit_form
    assert submit_form.converter_for(method) is None
    label = next(row[0] for row in submit_form.BUILD_METHODS if row[1] == method)
    assert "preview only" in label


@pytest.mark.parametrize("method", ["CONVERT", "UFF"])
def test_a_preview_sends_the_job_with_the_controls_builder(tmp_path, method):
    """The delfin entry's open builder line gets its PRESET's builder (AUTO),
    the job validates and builds with AUTO -- not NORMAL, not a choice list."""
    from delfin import define
    from delfin.config import read_control_file, validate_control_text
    from delfin.dashboard import submit_form, submit_plan
    from delfin.workflows import pipeline
    text = submit_form.control_as_submitted("delfin", define.TEMPLATE, lambda: None)
    sent = submit_plan.builder_into(text, method)
    assert submit_plan.value_of(sent, "smiles_converter") == "AUTO"
    for key, value in (("method", "classic"), ("solvent", "water")):
        if not submit_plan.value_of(sent, key):
            sent = submit_plan.set_control_value(sent, key, value)
    sent = sent.replace("[CHARGE]", "0")
    assert not [e for e in validate_control_text(sent, converts_smiles=True) if "SMILES_CONVERTER" in str(e)]
    control = tmp_path / "CONTROL.txt"
    control.write_text(sent, encoding="utf-8")
    assert pipeline._resolve_smiles_converter(read_control_file(str(control))) == "AUTO"
    assert "smiles_converter=AUTO" in submit_plan.converter_note(text, method)


def test_a_preview_leaves_a_set_builder_line_and_an_open_line_without_preset():
    from delfin.dashboard import submit_plan
    chosen = "smiles_converter=MANTA\nPRESET=STANDARD\n"
    assert submit_plan.builder_into(chosen, "CONVERT") == chosen
    bare = "smiles_converter=[AUTO|MANTA|NORMAL]\n"
    assert submit_plan.builder_into(bare, "CONVERT") == bare
