"""PRESET=STANDARD leaves GOAT off, and a CONTROL file can still turn it on.

Ranker study part B (23.12.2026, n 53): GOAT on the funnel winner moved the
crystal isomer by +4 pt [-4; +12] (p 0.62) for 14.4 core-hours per run, so it
is a choice, not the default.  The pipeline gates the GOAT stage on
config["XTB_GOAT"] == "yes" (delfin/workflows/pipeline.py), and
_apply_preset_fills runs after the compat pass -- so the applier re-runs the
compat and the preset's "none" must leave XTB_GOAT at "no".
"""
import sys

sys.path.insert(0, ".")

from delfin.workflows.pipeline import _apply_preset_fills
from delfin.common.control_validator import validate_control_config


def _config(preset, **extra):
    config = {
        "smiles_converter": "AUTO",
        "charge": 1,
        "method": "classic",
        "solvent": "dmf",
        "PRESET": preset,
    }
    config.update(extra)
    return config


def test_standard_fill_leaves_xtb_goat_no():
    validated = validate_control_config(_config("STANDARD"))
    # "none" validates to the empty choice: no optimiser.
    assert validated["_preset_fills"]["global_optimizer"] in ("", "none")
    config = dict(validated)
    _apply_preset_fills(config)
    assert config["XTB_GOAT"] != "yes"
    assert config["CREST"] != "yes"


def test_thorough_fill_leaves_xtb_goat_no():
    validated = validate_control_config(_config("THOROUGH"))
    config = dict(validated)
    _apply_preset_fills(config)
    assert config["XTB_GOAT"] != "yes"


def test_a_control_file_that_names_goat_keeps_it():
    validated = validate_control_config(
        _config("STANDARD", global_optimizer="GOAT", global_opt_method="XTB2"))
    assert "global_optimizer" not in validated["_preset_fills"]
    config = dict(validated)
    _apply_preset_fills(config)
    assert str(config["global_optimizer"]).upper() == "GOAT"
    assert config["global_opt_method"] == "XTB2"


def test_fast_fill_leaves_goat_off():
    validated = validate_control_config(_config("FAST"))
    merged = dict(validated)
    _apply_preset_fills(merged)
    assert merged.get("global_optimizer") != "GOAT"
    assert merged["XTB_GOAT"] != "yes"
