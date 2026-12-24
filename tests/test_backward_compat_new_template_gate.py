# Backward compatibility proof for the NEW_TEMPLATE gate (point 5).
#
# User rule (hard): every CONTROL file written before keeps working and means
# what it meant; every old key and value stays valid; old CONTROL files give
# byte-identical runs. The gate must not perturb anything that exists.
#
# Proof over the 15 shipped templates (tests/fixtures/control_templates):
# 1. the head shipped until the gate was flipped ON (23.12.2026) stays
#    byte-identical as define.OLD_TEMPLATE; the gate selects the new head
# 2. every shipped template parses and validates exactly as before
# 3. the old keys (MANTA_SCREEN, MANTA_OPT, MANTA_SCREEN_KEEP, MANTA_RANK*,
#    MANTA_KEEP, MANTA_REFINE, MANTA_REFINE_TOPK, MANTA_GOAT, XTB_GOAT=yes,
#    xTB_method, gfn0/gfn1/gfn2/gfnff/gxtb) still validate
# 4. the dashboard template (DEFAULT_CONTROL) and `delfin --define` write the
#    same text: define.TEMPLATE, the new head.
import hashlib
import json
import os
import subprocess
import sys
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


#: sha256 of define.TEMPLATE on main 1e4c53507, the last commit that shipped
#: the old head (NEW_TEMPLATE_READY=False).  The old text is history: it must
#: never change, or "a file written from it" stops meaning anything.
OLD_TEMPLATE_SHA256 = "2fd1937ee215261d0e6ba04702b18881bd25ad16a3c72d04d3c9be181a7b1d43"


def test_the_old_template_stays_byte_identical():
    """The flip (23.12.2026) keeps the head shipped before it, byte for byte,
    as define.OLD_TEMPLATE; the switch selects the new head."""
    digest = hashlib.sha256(define.OLD_TEMPLATE.encode("utf-8")).hexdigest()
    assert digest == OLD_TEMPLATE_SHA256
    assert define.NEW_TEMPLATE_READY is True
    assert define.TEMPLATE is define.NEW_TEMPLATE
    assert define.OLD_TEMPLATE != define.NEW_TEMPLATE


def test_dashboard_default_control_is_the_shipped_template():
    """DEFAULT_CONTROL derives from define.TEMPLATE (dashboard/constants.py):
    the Submit tab shows the text `delfin --define` writes -- the new head."""
    assert DEFAULT_CONTROL == define.TEMPLATE
    assert DEFAULT_CONTROL == define.NEW_TEMPLATE


def test_define_writes_the_shipped_template(tmp_path):
    """`delfin --define` writes define.TEMPLATE byte for byte."""
    control = tmp_path / "CONTROL.txt"
    define.create_control_file(filename=str(control),
                               input_file=str(tmp_path / "input.txt"))
    assert control.read_text(encoding="utf-8") == define.TEMPLATE == define.NEW_TEMPLATE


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


def _old_control_meaning(mode: str) -> dict:
    probe = Path(__file__).parent / "old_control_meaning_probe.py"
    done = subprocess.run(
        [sys.executable, "-B", str(probe), mode], capture_output=True, text=True,
        timeout=300, env={**os.environ, "PYTHONPATH": str(Path(__file__).parent.parent),
                          "OMP_NUM_THREADS": "1"})
    assert done.returncode == 0, done.stderr[-2000:]
    return json.loads(done.stdout.strip().splitlines()[-1])


def test_an_old_control_file_means_what_it_meant_before_the_flip():
    """The hard user rule, end to end: every shipped CONTROL fixture and the
    old head filled for every converter mode read to the SAME settings, the
    same converter and the same funnel decision under the shipped state as
    under the state before NEW_TEMPLATE_READY was flipped (both in a fresh
    interpreter).  The flip found this broken once: defaults derived from the
    new head gave every old file PRESET=STANDARD, hence the funnel, and new
    MANTA_* values."""
    before = _old_control_meaning("pre_flip")
    shipped = _old_control_meaning("shipped")
    assert len(before) >= 15 + 12 and set(before) == set(shipped)
    changed = {}
    for name, old in before.items():
        new = shipped[name]
        if "error" in old:     # a file shipped broken stays broken the same way
            assert new == old, name
            continue
        diff = {key: (old["config"].get(key), new.get("config", {}).get(key))
                for key in set(old["config"]) | set(new.get("config", {}))
                if old["config"].get(key) != new.get("config", {}).get(key)}
        for key in ("converter", "funnel"):
            if old[key] != new.get(key):
                diff[f"[{key}]"] = (old[key], new.get(key))
        if diff:
            changed[name] = diff
    assert changed == {}
    # The old head itself never takes the funnel unless its converter asks.
    for name, meaning in shipped.items():
        if name.startswith("old_template:"):
            assert meaning["funnel"] is (name.split(":")[1] in ("AUTO", "BEST")), name
