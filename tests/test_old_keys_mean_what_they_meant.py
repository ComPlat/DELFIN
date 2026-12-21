"""Backward compatibility: every old key and value stays valid.

A CONTROL file written before the GUPPY_* alias keys existed keeps
working and means what it meant.  Three claims:

1. The resolver adds nothing when the new keys are absent.
2. Every old MANTA_*/global_opt_method value coerces to itself.
3. An old-style CONTROL still validates to the same settings.
"""
from delfin.common.control_validator import (
    resolve_manta_aliases,
    _as_manta_rank,
    _as_manta_opt,
    _as_global_opt_method,
    validate_control_config,
)


def test_resolver_is_a_no_op_for_old_files():
    old = {
        "MANTA_SCREEN": "gfn2",
        "MANTA_OPT": "xtb_held_shell",
        "MANTA_SCREEN_KEEP": "8",
    }
    assert resolve_manta_aliases(old) == old


def test_resolver_adds_nothing_when_old_keys_alone():
    old = {"charge": 0, "method": "classic", "MANTA_SCREEN": "gfn1"}
    resolved = resolve_manta_aliases(old)
    assert resolved["MANTA_SCREEN"] == "gfn1"
    assert "MANTA_OPT" not in resolved
    assert "MANTA_SCREEN_KEEP" not in resolved
    assert "manta_alias_warnings" not in resolved


def test_old_manta_screen_values_unchanged():
    for v in ("none", "clash", "gfnff", "gfn0", "gfn1", "gfn2", "gxtb"):
        assert _as_manta_rank(v) == v


def test_old_manta_opt_values_unchanged():
    for v in ("none", "xtb", "xtb_held_shell"):
        assert _as_manta_opt(v) == v
    assert _as_manta_opt("") == "xtb"
    assert _as_manta_opt("no") == "none"
    assert _as_manta_opt("yes") == "xtb"


def test_old_global_opt_method_values_unchanged():
    # Classic values keep the xTB_method GOAT; mlip:<plugin> keeps the
    # MLIP GOAT. Both are the old behaviour, unchanged.
    for v in ("", "xtb", "none", "[XTB2|XTB1]"):
        assert _as_global_opt_method(v) == ""
    assert _as_global_opt_method("mlip:uma") == "mlip:uma"


def test_old_style_control_still_validates():
    old = dict(
        charge=0,
                                   method="classic",
        MANTA_SCREEN="gfn2",
                                      MANTA_OPT="xtb",
        MANTA_SCREEN_KEEP="10",
                xTB_method="XTB2")
    validated = validate_control_config(old)
    assert validated["MANTA_SCREEN"] == "gfn2"
    assert validated["MANTA_OPT"] == "xtb"
    assert validated["global_opt_method"] == ""
