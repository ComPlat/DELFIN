"""A preset-filled MANTA key is not a user's "both set".

PRESET fills land in the config before resolve_manta_aliases runs, so a
CONTROL file that only sets GUPPY_METHOD looks like old+new both set and
the resolver warns — but the user never wrote MANTA_SCREEN. When the old
key's value came from the preset, the resolver stays silent, and
validate_control_config passes that set through on the real path.
"""
import sys

sys.path.insert(0, ".")

from delfin.common.control_validator import (
    preset_fills,
    resolve_manta_aliases,
    validate_control_config,
)


def test_preset_filled_old_key_does_not_warn():
    config = {
        "smiles_converter": "AUTO",
        "charge": 1,
        "method": "classic",
        "solvent": "dmf",
        "PRESET": "STANDARD",
        "GUPPY_METHOD": "gfn1",
    }
    filled = preset_fills(config)
    config.update(filled)
    resolved = resolve_manta_aliases(config, preset_filled_keys=set(filled))
    assert resolved["MANTA_SCREEN"] == "gfn1"
    assert resolved.get("manta_alias_warnings") is None


def test_user_set_old_key_still_warns():
    config = {
                                "charge": 1,
        "method": "classic",
        "GUPPY_METHOD": "gfn1",
                                "MANTA_SCREEN": "gfn0",
    }
    resolved = resolve_manta_aliases(config)
    assert resolved.get("manta_alias_warnings") == [
                                       "GUPPY_METHOD wins over MANTA_SCREEN: both set"]


def test_validate_control_config_wires_the_fill_keys():
    validated = validate_control_config({
        "smiles_converter": "AUTO",
        "charge": 1,
        "method": "classic",
        "solvent": "dmf",
        "PRESET": "STANDARD",
        "GUPPY_METHOD": "gfn1",
    })
    assert validated["MANTA_SCREEN"] == "gfn1"
    assert "manta_alias_warnings" not in validated
