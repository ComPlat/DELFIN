"""Gate-ON probe: execute the NEW_TEMPLATE head as the defaults source too.

Run as a script by the parent test (subprocess, fresh interpreter) -- it
prints ONE JSON line with the verdict.  The parent asserts on it.

Why a subprocess: ``delfin.config`` binds ``CONTROL_TEMPLATE`` at import
(delfin/config.py) and caches template defaults, so this configuration
must be watched in a clean interpreter where the template swap is the only
difference.
"""
import json


def main() -> None:
    from delfin import define
    import delfin.config as cfg

    # The gate ON with the NEW head as the defaults source too.  The shipped
    # tree keeps the defaults on define.OLD_TEMPLATE (delfin/config.py,
    # CONTROL_TEMPLATE); this probe proves the new head would also serve.
    define.NEW_TEMPLATE_READY = True
    define.TEMPLATE = define.NEW_TEMPLATE
    cfg.CONTROL_TEMPLATE = define.NEW_TEMPLATE
    cfg._TEMPLATE_DEFAULTS_CACHE = None

    verdict = {"defaults_ok": False, "defaults_error": None,
               "validate_ok": False, "validate_errors": []}
    try:
        cfg._load_template_defaults()
        verdict["defaults_ok"] = True
    except Exception as exc:  # noqa: BLE001 -- the probe reports, not raises
        verdict["defaults_error"] = f"{type(exc).__name__}: {exc}"

    # A user copies the new template and fills only charge/solvent/method.
    filled = define.NEW_TEMPLATE
    filled = filled.replace("charge=[CHARGE]", "charge=0")
    filled = filled.replace("solvent=[SOLVENT]", "solvent=water")
    filled = filled.replace("method=[classic|manually|OCCUPIER]", "method=classic")
    filled = filled.replace("SMILES=", "SMILES=CCO")
    filled = filled.replace("NAME=", "NAME=probe")
    # A user who converts a SMILES must also choose the converter -- the old
    # template demands the same (round-2 review: existing behavior, verified
    # identical gate OFF on an untouched OLD copy).
    filled = filled.replace(
        "smiles_converter=[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]",
        "smiles_converter=AUTO",
    )
    try:
        errors = cfg.validate_control_text(filled, converts_smiles=False)
        verdict["validate_errors"] = list(errors)
        verdict["validate_ok"] = not errors
    except Exception as exc:  # noqa: BLE001
        verdict["validate_errors"] = [f"{type(exc).__name__}: {exc}"]

    # Round-2 review, finding A remainder: the RUN path.  A user copies the
    # new template, fills the three mandatory values, and submits -- that is
    # read_control_file, not validate_control_text.
    import tempfile
    from pathlib import Path
    control = Path(tempfile.mkdtemp()) / "CONTROL.txt"
    control.write_text(filled, encoding="utf-8")
    try:
        run_config = cfg.read_control_file(str(control))
        verdict["read_new_ok"] = True
        verdict["read_new_method"] = run_config.get("method")
    except Exception as exc:  # noqa: BLE001
        verdict["read_new_error"] = f"{type(exc).__name__}: {exc}"

    # The regression this round found: an OLD-style CONTROL file -- SMILES
    # filled, smiles_converter=QUICK, none of the new funnel keys -- loads
    # fine today and MUST stay loading with the gate ON.  Nothing in it is
    # from the new template; only the flag is flipped.
    old_style = (
        "input_file=input.txt\nNAME=old\nSMILES=CCO\ncharge=0\n"
        "solvent=water\nmethod=classic\nsmiles_converter=QUICK\n"
    )
    old_path = Path(tempfile.mkdtemp()) / "CONTROL.txt"
    old_path.write_text(old_style, encoding="utf-8")
    try:
        old_config = cfg.read_control_file(str(old_path))
        verdict["read_old_ok"] = True
    except Exception as exc:  # noqa: BLE001
        verdict["read_old_error"] = f"{type(exc).__name__}: {exc}"

    print(json.dumps(verdict))


if __name__ == "__main__":
    main()
