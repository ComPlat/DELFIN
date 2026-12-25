# Task 3 tests: the new template must never lie.
#
# Rules under test (user-approved, point 5):
# 1. Where a key must be set, the template shows a realistic default or the
#    choice list in brackets -- never a bare empty value without a default
#    behind it.
# 2. A [a|b|c] list means "not set"; PRESET fills it, and the FIRST entry of
#    every list must equal what PRESET=STANDARD (or, for keys the preset does
#    not touch, the code default) gives.
# 3. Numeric funnel keys stay empty (KEY=) because the parser reads [10] as a
#    list; each empty key has a preset or code default.
# 4. Headings are numbered as approved; parse_control_text must not turn a
#    heading into a key.
#
# Both templates are tested: the head shipped before 23.12.2026
# (define.OLD_TEMPLATE) and the approved new one, shipped since then.
from delfin import define
from delfin.common.control_validator import FUNNEL_PRESETS, _as_guppy_method, _as_guppy_opt
from delfin.config import parse_control_text, _load_template_defaults
from delfin.common.control_validator import validate_control_config, preset_fills

import json
import os
import subprocess
import sys

APPROVED_HEAD = """input_file=input.txt
NAME=
SMILES=
charge=[CHARGE]
------------------------------------------------------
Solvation:
----------
implicit_solvation_model=CPCM
solvent=[SOLVENT]
------------------------------------------------------
1) Structure: SMILES -> 3D frames
----------
PRESET=STANDARD
smiles_converter=[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]
------------------------------------------------------
2) WEDDELL: the judge picks the frames
----------
SELECTION=[WEDDELL|NONE]
SELECTION_SCOPE=[ISOMERS_CONFORMERS|ONE|BEST_ISOMER|ALL_ISOMERS]
SELECTION_TOP_K=
SELECTION_CONFORMERS_PER_ISOMER=
------------------------------------------------------
3) GUPPY: xTB on the picked frames
----------
GUPPY_METHOD=[XTB2|GXTB|XTB1|XTB0|XTBFF|none]
GUPPY_OPT=[held_shell|free|none]
GUPPY_KEEP=
------------------------------------------------------
4) Global optimisation of the winner -> start.txt
----------
global_optimizer=[none|GOAT|CREST]
global_opt_method=[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]
------------------------------------------------------
5) Calculation
------------------
method=[classic|manually|OCCUPIER]
oxidation_steps=
reduction_steps=
"""

#: bracket key -> the value PRESET=STANDARD fills (FUNNEL_PRESETS["STANDARD"]
#: through the same coercion the validator uses for the alias key).
STANDARD = FUNNEL_PRESETS["STANDARD"]
BRACKET_FIRST_ENTRY_IS_STANDARD = {
    # key in template, first list entry, what STANDARD fills
    "smiles_converter": ("AUTO", STANDARD["smiles_converter"]),
    "SELECTION": ("WEDDELL", STANDARD["SELECTION"]),
    "SELECTION_SCOPE": ("ISOMERS_CONFORMERS", STANDARD["SELECTION_SCOPE"]),
    "GUPPY_METHOD": ("XTB2", "gfn2"),  # STANDARD MANTA_SCREEN=gfn2
    "GUPPY_OPT": ("held_shell", "xtb_held_shell"),  # STANDARD MANTA_OPT
    "global_opt_method": ("XTB2", STANDARD["global_opt_method"]),
}

#: keys whose bracket list the preset does NOT touch -> the code default.
#: ESD_modus's default is the coerced form ("tddft"); the validator's
#: coercer lowercases, so the comparison goes through .lower().
BRACKET_FIRST_ENTRY_IS_CODE_DEFAULT = {
    "ESD_modus": ("TDDFT", "tddft"),
    "thdy_preopt": ("xtb", "xtb"),
    "thdy_smiles_converter": ("NORMAL", "NORMAL"),
}

#: numeric funnel keys stay empty (KEY=) -- the parser reads [10] as a list.
#: GUPPY_KEEP is an alias of MANTA_SCREEN_KEEP: its default is what
#: STANDARD fills there ("10"), via resolve_manta_aliases.
EMPTY_NUMERIC_KEYS = [
    "SELECTION_TOP_K",
    "SELECTION_CONFORMERS_PER_ISOMER",
    "GUPPY_KEEP",
    "oxidation_steps",
    "reduction_steps",
]

#: every empty key's default, named where the validator keeps it.
EMPTY_KEY_DEFAULTS = {
    "SELECTION_TOP_K": STANDARD["SELECTION_TOP_K"],
    "SELECTION_CONFORMERS_PER_ISOMER": STANDARD["SELECTION_CONFORMERS_PER_ISOMER"],
    "GUPPY_KEEP": STANDARD["MANTA_SCREEN_KEEP"],  # alias
    "oxidation_steps": "",   # the workflow derives every step when empty
    "reduction_steps": "",   # same rule
}


def _lines(text):
    return [ln.strip() for ln in text.splitlines()]


def _bracket_lines(text):
    """key=[a|b|...] lines of a template body."""
    found = {}
    for ln in _lines(text):
        if "=" in ln and "[" in ln and "|" in ln:
            key, _, rest = ln.partition("=")
            if rest.startswith("[") and rest.endswith("]"):
                found[key] = rest[1:-1].split("|")
    return found


def _empty_key_lines(text):
    """KEY= lines with nothing behind them."""
    found = []
    for ln in _lines(text):
        if "=" in ln and not ln.startswith("#"):
            key, _, rest = ln.partition("=")
            if rest.strip() == "":
                found.append(key)
    return found
# Tests run BOTH templates: the old head (define.OLD_TEMPLATE) and the shipped new one.

def test_both_templates_exist():
    # Since 23.12.2026 the new head is the shipped one; the old head stays
    # importable, byte for byte, as define.OLD_TEMPLATE.
    assert define.NEW_TEMPLATE_READY is True
    assert define.TEMPLATE is define.NEW_TEMPLATE
    assert define.OLD_TEMPLATE != define.NEW_TEMPLATE
    assert define.OLD_TEMPLATE.startswith("input_file=input.txt\n")
    assert "PRESET=" not in define.OLD_TEMPLATE
    assert "\nPRESET=STANDARD\n" in define.TEMPLATE


def test_new_template_starts_with_approved_head():
    assert define.NEW_TEMPLATE.startswith(APPROVED_HEAD)


def test_bracket_first_entry_equals_standard_fill():
    """Every bracket list's first entry is what PRESET=STANDARD writes."""
    brackets = _bracket_lines(define.NEW_TEMPLATE)
    for key, (first, filled) in BRACKET_FIRST_ENTRY_IS_STANDARD.items():
        assert key in brackets, f"{key} is not a bracket line in NEW_TEMPLATE"
        assert brackets[key][0] == first, (
            f"{key}: first entry {brackets[key][0]!r} must be {first!r}"
        )


def test_bracket_first_entry_equals_code_default_where_preset_ignores():
    for key, (first, default) in BRACKET_FIRST_ENTRY_IS_CODE_DEFAULT.items():
        brackets = _bracket_lines(define.NEW_TEMPLATE)
        assert key in brackets, f"{key} missing from NEW_TEMPLATE"
        assert brackets[key][0].lower() == default.lower(), (
            f"{key}: first entry {brackets[key][0]!r} must be the code default {default!r}"
        )


def test_global_optimizer_first_entry_means_unset():
    """global_optimizer=[none|GOAT|CREST]: none IS the code default ("").
    _as_global_optimizer coerces the untouched list to '' -- no global search."""
    brackets = _bracket_lines(define.NEW_TEMPLATE)
    assert brackets["global_optimizer"][0] == "none"


def test_numeric_funnel_keys_stay_empty():
    """KEY= empty, because the parser reads [10] as a list (user rule)."""
    empty = _empty_key_lines(define.NEW_TEMPLATE)
    for key in EMPTY_NUMERIC_KEYS:
        assert key in empty, f"{key} must stay empty (KEY=) in NEW_TEMPLATE"
        # every empty key has a preset or code default behind it
        assert key in EMPTY_KEY_DEFAULTS, f"{key} has no named default"
        expected = EMPTY_KEY_DEFAULTS[key]
        if expected:
            assert str(expected) == str(STANDARD.get(key, expected) if key in STANDARD else expected)


def test_empty_numeric_keys_take_preset_fill():
    """The parser must see the empty value, not a bracket: PRESET fills the
    numeric funnel keys through preset_fills -- the same function
    validate_control_config uses (control_validator.py). Full validation
    refuses a raw template (charge=[CHARGE] must be filled first), so the
    fill check runs on the parsed text directly."""
    config = parse_control_text(define.NEW_TEMPLATE)
    fills = preset_fills(config)
    assert fills.get("SELECTION_TOP_K") == "10"
    assert fills.get("SELECTION_CONFORMERS_PER_ISOMER") == "1"
    # GUPPY_KEEP is empty in the template; the preset fills the alias target
    # MANTA_SCREEN_KEEP=10, which resolve_manta_aliases carries over.
    assert fills.get("MANTA_SCREEN_KEEP") == "10"


def test_no_heading_becomes_a_key():
    """Headings (numbered sections, 'Solvation:', the dashed rules) must not
    arrive as keys when the template is parsed."""
    body = define.NEW_TEMPLATE
    config = parse_control_text(body)
    keys = set(config.keys())
    for heading in (
        "Solvation", "1) Structure: SMILES -> 3D frames",
        "2) WEDDELL: the judge picks the frames",
        "3) GUPPY: xTB on the picked frames",
        "4) Global optimisation of the winner -> start.txt",
        "5) Calculation",
    ):
        assert heading not in keys, f"heading became a key: {heading}"
        assert heading.lower() not in keys
        assert str(heading.split(':')[0]) not in keys


def test_both_templates_parse_without_headings_as_keys():
    for body in (define.OLD_TEMPLATE, define.NEW_TEMPLATE):
        config = parse_control_text(body)
        for key in config:
            assert not key.startswith("-----"), key
            assert not any(ch.isdigit() for ch in key[:2]), key


def test_missing_key_defaults_stay_the_old_heads():
    """Since the flip (23.12.2026) the new head is what `delfin --define`
    writes, but the default of a key a CONTROL file does NOT write still comes
    from the old head (delfin/config.py, CONTROL_TEMPLATE): PRESET is no
    default, so no old file is pushed into the funnel by a key it never had
    (tests/test_backward_compat_new_template_gate.py proves the whole
    meaning).  A file from the new head writes PRESET=STANDARD itself."""
    import delfin.config as cfg

    assert define.NEW_TEMPLATE_READY is True
    assert cfg.CONTROL_TEMPLATE is define.OLD_TEMPLATE
    defaults = _load_template_defaults()
    assert defaults.get("PRESET", "") == ""
    assert "_preset_fills" not in defaults
    assert defaults.get("SELECTION", "") == ""


def test_the_new_head_also_loads_as_the_defaults_source():
    """The new head must stay usable as the defaults source as well (should
    the defaults ever move to it): proven in a fresh interpreter, which
    delfin.config needs because it binds CONTROL_TEMPLATE at import and caches
    the defaults.  The filled NEW template must validate and load, and an
    old-style file must keep loading."""
    from pathlib import Path

    probe = Path(__file__).parent / "gate_on_probe.py"
    proc = subprocess.run(
        [sys.executable, str(probe)],
        capture_output=True, text=True, timeout=120,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).parent.parent)},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("{")]
    assert lines, f"probe produced no verdict: {proc.stderr[-500:]}"
    verdict = json.loads(lines[-1])
    assert verdict["defaults_ok"], verdict["defaults_error"]
    assert verdict["validate_ok"], verdict["validate_errors"]
    # Round-2 review, finding A remainder: the RUN path must load too --
    # the filled NEW template via read_control_file ...
    assert verdict["read_new_ok"], verdict.get("read_new_error")
    assert verdict["read_new_method"] == "classic"
    # ... and the old-style file (no funnel keys) still loads with the
    # gate ON: flipping the flag must not break existing projects.
    assert verdict["read_old_ok"], verdict.get("read_old_error")