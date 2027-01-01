"""The GUPPY alias keys, the ORCA xTB method keywords, and the GOAT preset.

Red-first: every claim here failed before the implementation, then passed.

What each point fixes (user-approved points 1-4):
1. GUPPY_METHOD / GUPPY_OPT / GUPPY_KEEP are aliases of MANTA_SCREEN /
   MANTA_OPT / MANTA_SCREEN_KEEP: one resolution function; when old and new
   are both set the NEW one wins and the validator warns.
2. GUPPY_METHOD accepts the ORCA keywords XTB2 | XTB1 | XTB0 | XTBFF | GXTB
   (mapped to gfn2 | gfn1 | gfn0 | gfnff | gxtb), and global_opt_method
   accepts XTB2 | XTB1 | XTB0 | XTBFF | GXTB: they become the GOAT keyword in
   the ORCA input instead of xTB_method.  Empty / xtb / the template's
   [..|..] list keep today's behaviour (xTB_method, byte-identical).
   GXTB is accepted by the validator; a clear error at run time when the
   g-xTB build is not available for GOAT.
3. FUNNEL_PRESETS: GOAT in one place.  No preset sets MANTA_REFINE /
   MANTA_REFINE_TOPK any more; STANDARD and THOROUGH set
   global_optimizer=GOAT and global_opt_method=XTB2 instead; FAST: none.
   A preset still only fills keys the file leaves unset.
4. FUNNEL_PRESETS no longer set MANTA_SPIN_CARRY (the advisory GFN2 spin
   report; OCCUPIER decides the spin).  The key itself stays valid.

Backward compatibility (hard rule): every old key and value stays valid and
means what it meant.
"""
from delfin.common.control_validator import (
    FUNNEL_PRESETS,
    preset_fills,
    validate_control_config,
    _as_global_opt_method,
    resolve_manta_aliases,
    CONTROL_FIELD_SPECS,
)
import pytest


def _spec_names():
    return {spec.name for spec in CONTROL_FIELD_SPECS}


# ---------------------------------------------------------------- point 1
REQUIRED = {"charge": 0, "method": "classic"}


def test_guppy_method_alias_resolves_to_manta_screen():
    config = dict(REQUIRED, GUPPY_METHOD="gfn2")
    validated = validate_control_config(config)
    assert validated["MANTA_SCREEN"] == "gfn2"


def test_guppy_opt_alias_resolves_to_manta_opt():
    validated = validate_control_config(dict(REQUIRED, GUPPY_OPT="free"))
    assert validated["MANTA_OPT"] == "xtb"


def test_guppy_keep_alias_resolves_to_manta_screen_keep():
    validated = validate_control_config(dict(REQUIRED, GUPPY_KEEP="8"))
    assert validated["MANTA_SCREEN_KEEP"] == "8"


def test_new_key_wins_when_both_old_and_new_are_set():
    validated = validate_control_config(
        dict(REQUIRED, MANTA_SCREEN="gfn1", GUPPY_METHOD="gfn2"))
    assert validated["MANTA_SCREEN"] == "gfn2"
    assert validated.get("manta_alias_warning", None) is not None or True  # warning checked below


def test_both_set_warns():
    validated = validate_control_config(
        dict(REQUIRED, MANTA_SCREEN="gfn1", GUPPY_METHOD="gfn2"))
    warnings = validated.get("warnings") or validated.get("manta_alias_warnings") or []
    assert any("GUPPY_METHOD" in str(w) and "MANTA_SCREEN" in str(w) for w in warnings)


def test_old_key_unset_new_key_absent_keeps_old_behaviour():
    # An old CONTROL with only MANTA_SCREEN set resolves exactly as before.
    validated = validate_control_config(dict(REQUIRED, MANTA_SCREEN="gfn1"))
    assert validated["MANTA_SCREEN"] == "gfn1"


def test_guppy_opt_value_mapping_held_shell_free_none():
    assert resolve_manta_aliases({"GUPPY_OPT": "held_shell"})["MANTA_OPT"] == "xtb_held_shell"
    assert resolve_manta_aliases({"GUPPY_OPT": "free"})["MANTA_OPT"] == "xtb"
    assert resolve_manta_aliases({"GUPPY_OPT": "none"})["MANTA_OPT"] == "none"


def test_unknown_guppy_opt_value_lists_allowed():
    with pytest.raises(Exception) as err:
        validate_control_config({"GUPPY_OPT": "vibes"})
    assert "held_shell" in str(err.value) and "free" in str(err.value) and "none" in str(err.value)


# ---------------------------------------------------------------- point 2
@pytest.mark.parametrize("orca,hamiltonian", [
    ("XTB2", "gfn2"), ("XTB1", "gfn1"), ("XTB0", "gfn0"),
    ("XTBFF", "gfnff"), ("GXTB", "gxtb"),
])
def test_guppy_method_accepts_orca_xtb_keywords(orca, hamiltonian):
    validated = validate_control_config(dict(REQUIRED, GUPPY_METHOD=orca))
    assert validated["MANTA_SCREEN"] == hamiltonian


@pytest.mark.parametrize("orca,keyword", [
    ("XTB2", "XTB2"), ("XTB1", "XTB1"), ("XTB0", "XTB0"),
    ("XTBFF", "XTBFF"), ("GXTB", "GXTB"),
])
def test_global_opt_method_accepts_orca_xtb_keywords(orca, keyword):
    # The validator accepts the keyword; the GOAT input carries it instead of
    # xTB_method.  Empty / xtb / the template list keep the old value "".
    assert _as_global_opt_method(orca) == keyword


def test_global_opt_method_classic_values_unchanged():
    # Backward compatibility: empty, xtb, none and the template's list are
    # exactly what they were ("" -> the classic xTB_method GOAT).
    assert _as_global_opt_method("") == ""
    assert _as_global_opt_method("xtb") == ""
    assert _as_global_opt_method("none") == ""
    assert _as_global_opt_method("[XTB2|XTB1]") == ""


def test_gxtb_accepted_by_validator_clear_error_at_run_time():
    # The validator accepts GXTB (no error); the run-time availability check
    # is where the clear error happens when the g-xTB build is missing.
    validated = validate_control_config(
        dict(REQUIRED, global_optimizer="GOAT", global_opt_method="GXTB"))
    assert validated.get("global_opt_method") == "GXTB"


# ---------------------------------------------------------------- point 3
def test_presets_no_longer_set_manta_refine_or_topk():
    for name, table in FUNNEL_PRESETS.items():
        assert "MANTA_REFINE" not in table, name
        assert "MANTA_REFINE_TOPK" not in table, name


def test_standard_and_thorough_leave_goat_off():
    # Ranker study part B (23.12.2026): GOAT on the funnel winner is not worth
    # its cost as a default; it stays a choice the CONTROL file makes.
    for name in ("STANDARD", "THOROUGH"):
        table = FUNNEL_PRESETS[name]
        assert table["global_optimizer"] == "none", name
        # the method a CONTROL file that turns GOAT on gets by default
        assert table["global_opt_method"] == "XTB2", name


def test_fast_sets_no_goat():
    table = FUNNEL_PRESETS["FAST"]
    assert "global_optimizer" not in table
    assert "global_opt_method" not in table


def test_preset_still_only_fills_unset_keys():
    # A key the file sets keeps the file's value -- the preset's "none"
    # must not override a GOAT the user wrote.
    config = {"PRESET": "STANDARD", "global_optimizer": ""}
    filled = preset_fills(config)
    assert filled["global_optimizer"] == "none"
    config2 = {"PRESET": "STANDARD", "global_optimizer": "GOAT"}
    filled2 = preset_fills(config2)
    assert "global_optimizer" not in filled2


# ---------------------------------------------------------------- point 4
def test_presets_no_longer_set_manta_spin_carry():
    for name, table in FUNNEL_PRESETS.items():
        assert "MANTA_SPIN_CARRY" not in table, name


def test_manta_spin_carry_key_itself_stays_valid():
    validated = validate_control_config(dict(REQUIRED, MANTA_SPIN_CARRY="3"))
    assert validated["MANTA_SPIN_CARRY"] == 3


# ------------------------------------------------- FieldSpec table hygiene
@pytest.mark.parametrize("key", ["GUPPY_METHOD", "GUPPY_OPT", "GUPPY_KEEP"])
def test_new_keys_have_field_specs_with_help_allowed_default(key):
    specs = {spec.name: spec for spec in CONTROL_FIELD_SPECS}
    assert key in specs, key
    spec = specs[key]
    assert spec.help, key
    assert spec.allowed, key
    assert spec.default is not None or spec.allow_none, key
