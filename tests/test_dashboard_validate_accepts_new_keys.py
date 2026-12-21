"""The dashboard's VALIDATE CONTROL accepts the new keys.

VALIDATE CONTROL routes through delfin.config.validate_control_text --
the same function the dashboard's tab_submit and tab_recalc call.
"""
from delfin.config import validate_control_text


def _control(**keys):
    lines = ["method=classic", "charge=0", "solvent=water"]
    for k, v in keys.items():
                                        lines.append(f"{k}={v}")
    return "\n".join(lines) + "\n"


def test_accepts_guppy_method():
    errors = validate_control_text(
                   _control(GUPPY_METHOD="gfn2"), converts_smiles=False)
    assert errors == []


def test_accepts_all_three_new_keys():
    errors = validate_control_text(
        _control(GUPPY_METHOD="XTB2", GUPPY_OPT="free", GUPPY_KEEP="10"),
                 converts_smiles=False)
    assert errors == []


def test_accepts_gxtb():
    errors = validate_control_text(
           _control(GUPPY_METHOD="GXTB"), converts_smiles=False)
    assert errors == []


def test_accepts_global_opt_method_keyword():
    errors = validate_control_text(
                _control(global_optimizer="GOAT", global_opt_method="XTB2"),
                        converts_smiles=False)
    assert errors == []
