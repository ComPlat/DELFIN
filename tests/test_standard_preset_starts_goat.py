"""PRESET=STANDARD puts the GOAT stage back after the template merge.

The preset fills global_optimizer=GOAT + global_opt_method=XTB2 (point 3).
The pipeline gates the GOAT stage on config["XTB_GOAT"] == "yes"
(delfin/workflows/pipeline.py:189, 548, 702), and _apply_preset_fills runs
after the compat pass — so the applier itself must re-run the compat, or
the preset's GOAT never starts.
"""
import sys

sys.path.insert(0, ".")

from delfin.workflows.pipeline import _apply_preset_fills
from delfin.common.control_validator import validate_control_config


def _config(preset):
    return {
        "smiles_converter": "AUTO",
        "charge": 1,
        "method": "classic",
                                "solvent": "dmf",
        "PRESET": preset,
    }


def test_standard_fill_sets_xtb_goat_yes():
    validated = validate_control_config(_config("STANDARD"))
    assert validated["_preset_fills"]["global_optimizer"] == "GOAT"
    config = dict(validated)
    _apply_preset_fills(config)
    assert config["XTB_GOAT"] == "yes"
    assert config["CREST"] == "no"
    assert config["global_opt_method"] == "XTB2"


def test_fast_fill_leaves_goat_off():
    validated = validate_control_config(_config("FAST"))
    merged = dict(validated)
    _apply_preset_fills(merged)
    assert merged.get("global_optimizer") != "GOAT"
    assert merged["XTB_GOAT"] != "yes"
