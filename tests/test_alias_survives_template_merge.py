"""Alias-resolved values survive the template-default merge.

A CONTROL file that sets only GUPPY_METHOD (never MANTA_SCREEN) gets the
resolved MANTA_SCREEN from resolve_manta_aliases -- but MANTA_SCREEN is not
among the file's own keys, so the template-default merge in
read_control_file (``key not in user_keys``) would clobber it with the
template's value.  The merge must keep the resolved alias, the same way
_apply_preset_fills restores PRESET fills.
"""
import sys

sys.path.insert(0, ".")

from delfin.config import read_control_file


def test_alias_value_survives_template_merge(tmp_path):
    control = tmp_path / "CONTROL.txt"
    control.write_text(
        "smiles_converter=AUTO\n"
        "charge=1\n"
        "method=classic\n"
                                "solvent=dmf\n"
        "GUPPY_METHOD=gfn2\n",
        encoding="utf-8",
    )
    merged = read_control_file(str(control))
    assert merged.get("MANTA_SCREEN") == "gfn2", merged.get("MANTA_SCREEN")
