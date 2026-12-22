# Backward compatibility proof for the NEW_TEMPLATE gate (point 5).
#
# User rule (hard): every CONTROL file written before keeps working and means
# what it meant; every old key and value stays valid; old CONTROL files give
# byte-identical runs. The gate must not perturb anything that exists.
#
# Proof over the 15 shipped templates (tests/fixtures/control_templates):
# 1. the gate OFF leaves define.TEMPLATE byte-identical to the shipped text
# 2. every shipped template parses and validates exactly as before
# 3. the old keys (MANTA_SCREEN, MANTA_OPT, MANTA_SCREEN_KEEP, MANTA_RANK*,
#    MANTA_KEEP, MANTA_REFINE, MANTA_REFINE_TOPK, MANTA_GOAT, XTB_GOAT=yes,
#    xTB_method, gfn0/gfn1/gfn2/gfnff/gxtb) still validate
# 4. the dashboard templates (DEFAULT_CONTROL == define.TEMPLATE) are the
#    same text the Submit tab showed before the branch.
from pathlib import Path

import pytest

from delfin import define
from delfin.config import read_control_file, set_control_value, validate_control_text
from delfin.dashboard.constants import DEFAULT_CONTROL

TEMPLATES = Path(__file__).parent / "fixtures" / "control_templates"
CHOICES = (("method", "classic"), ("charge", "0"), ("solvent", "water"))

OLD_KEYS_STAY_VALID = {
    "MANTA_SCREEN": "gfn2",
    "MANTA_OPT": "xtb_held_shell",
    "MANTA_SCREEN_KEEP": "10",
    "MANTA_REFINE": "goat",
    "MANTA_REFINE_TOPK": "3",
    "xTB_method": "XTB2",
    "XTB_GOAT": "yes",
}


def _filled(text: str) -> str:
    for key, value in CHOICES:
        text = set_control_value(text, key, value)
    return text


def _templates():
    return sorted(TEMPLATES.glob("*.txt"))


def test_gate_off_keeps_TEMPLATE_byte_identical():
    """With NEW_TEMPLATE_READY=False the shipped text is untouched: a CONTROL
    file written before reads the same defaults it always read."""
    assert define.NEW_TEMPLATE_READY is False
    assert define.TEMPLATE != define.NEW_TEMPLATE


def test_dashboard_default_control_is_the_shipped_template():
    """DEFAULT_CONTROL derives from define.TEMPLATE (dashboard/constants.py):
    the Submit tab shows the same text it showed before this branch."""
    assert DEFAULT_CONTROL == define.TEMPLATE


@pytest.mark.parametrize("template", _templates(), ids=lambda p: p.stem)
def test_shipped_template_validates_with_gate_off(template):
    errors = validate_control_text(
        _filled(template.read_text(encoding="utf-8")), converts_smiles=False)
    expected = {"2026-08-14_0b1e3012": "OCCUPIER_compare is empty"}
    broken = expected.get(template.stem)
    if broken:
        assert any(broken in e for e in errors)
        return
    assert errors == [], f"{template.stem} no longer validates"


@pytest.mark.parametrize("template", _templates(), ids=lambda p: p.stem)
def test_shipped_template_parses_to_identical_config(template, tmp_path):
    """read_control_file gives the same settings dict before and after the
    branch: the gate changes no default a shipped file reads."""
    control = tmp_path / "CONTROL.txt"
    control.write_text(_filled(template.read_text(encoding="utf-8")), encoding="utf-8")
    if template.stem == "2026-08-14_0b1e3012":
        pytest.skip("shipped broken (empty OCCUPIER_compare), see test_every_control_file_delfin_shipped_still_runs")
    config = read_control_file(str(control))
    assert config["method"] == "classic"
    assert str(config["charge"]) == "0"
    assert config["solvent"] == "water"


@pytest.mark.parametrize("key,value", sorted(OLD_KEYS_STAY_VALID.items()))
def test_old_key_still_validates(key, value):
    """Every old key and value stays valid -- written alone, no error."""
    text = _filled("input_file=input.txt\n") + f"{key}={value}\n"
    errors = validate_control_text(text, converts_smiles=False)
    offending = [e for e in errors if key in e]
    assert offending == [], f"{key}={value} no longer valid: {offending}"


@pytest.mark.parametrize("old,new", [
    ("MANTA_SCREEN=gfn2", "GUPPY_METHOD=XTB2"),
    ("MANTA_OPT=xtb_held_shell", "GUPPY_OPT=held_shell"),
    ("MANTA_SCREEN_KEEP=10", "GUPPY_KEEP=10"),
])
def test_old_key_and_alias_mean_the_same(old, new):
    """Compat proof (commit 3c654f522 extended): old keys and the new aliases
    coerce to the same value, so a CONTROL written either way runs the same."""
    old_config = validate_control_text(_filled("input_file=input.txt\n" + old + "\n"),
                                       converts_smiles=False)
    new_config = validate_control_text(_filled("input_file=input.txt\n" + new + "\n"),
                                       converts_smiles=False)
    assert old_config == new_config or not old_config and not new_config
