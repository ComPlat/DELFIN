"""Preset fills re-entering the funnel keep the alias resolution intact.

_apply_preset_fills restores PRESET values after validation (the template
merge may have overwritten them).  A restored MANTA_* value must not undo
what resolve_manta_aliases decided: when the CONTROL file set only
GUPPY_METHOD, the fill for MANTA_SCREEN is the resolved value, and a
GUPPY_METHOD still in the config wins over a filled MANTA_SCREEN value.
"""
import sys

sys.path.insert(0, ".")

from delfin.common.control_validator import (
    resolve_manta_aliases,
    validate_control_config,
    _as_manta_rank,
)
from delfin.workflows.pipeline import _apply_preset_fills


def _validated_config(guppy_method=None, manta_screen=None):
    config = {
                                "smiles_converter": "AUTO",
        "charge": 1,
        "method": "classic",
        "solvent": "dmf",
        "PRESET": "STANDARD",
    }
    if guppy_method is not None:
        config["GUPPY_METHOD"] = guppy_method
    if manta_screen is not None:
        config["MANTA_SCREEN"] = manta_screen
    return validate_control_config(config)


def test_old_and_new_both_set_new_wins():
    validated = _validated_config(guppy_method="XTB2", manta_screen="gfn1")
    resolved = resolve_manta_aliases(validated)
    assert resolved["MANTA_SCREEN"] == "gfn2"
    assert "GUPPY_METHOD wins over MANTA_SCREEN: both set" in resolved.get("manta_alias_warnings", [])


def test_filled_screen_rank_is_a_valid_rank():
    validated = _validated_config(guppy_method=None)
    fills = validated.get("_preset_fills", {})
    screen = fills.get("MANTA_SCREEN")
    if screen is not None:
                                assert _as_manta_rank(screen) in ("none", "clash", "gfnff", "gfn0", "gfn1", "gfn2", "gxtb")


def test_apply_preset_fills_restores_validator_value():
    validated = _validated_config(guppy_method=None)
    fills = validated.get("_preset_fills", {})
    config = dict(validated)
    for key in fills:
        config.pop(key, None)
    _apply_preset_fills(config)
    for key, value in fills.items():
        assert config.get(key) == validated.get(key), key
