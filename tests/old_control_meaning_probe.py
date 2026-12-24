"""Subprocess probe for tests/test_backward_compat_new_template_gate.py.

    python tests/old_control_meaning_probe.py pre_flip|shipped

What an OLD CONTROL file means: for every shipped CONTROL fixture
(tests/fixtures/control_templates) and for define.OLD_TEMPLATE filled with
each converter mode (plus AUTO and BEST), read_control_file's settings (the
repr of every value) and the pipeline's converter and funnel decision.

``pre_flip`` puts back, in this fresh interpreter, everything the switch
NEW_TEMPLATE_READY selected before 23.12.2026 (define.TEMPLATE and the
template delfin.config derives its defaults from are the old head, the
defaults cache is empty); ``shipped`` leaves the tree as it is.  The parent
test asserts both print the same.  Prints ONE JSON line.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path


def _texts(define, set_control_value, modes):
    fixtures = Path(__file__).parent / "fixtures" / "control_templates"
    texts = {}
    for path in sorted(fixtures.glob("*.txt")):
        text = path.read_text(encoding="utf-8")
        for key, value in (("method", "classic"), ("charge", "0"), ("solvent", "water")):
            text = set_control_value(text, key, value)
        texts[f"fixture:{path.stem}"] = text
    for mode in modes:
        text = define.OLD_TEMPLATE
        for key, value in (("method", "classic"), ("charge", "0"), ("solvent", "water"),
                           ("smiles_converter", mode), ("SMILES", "CCO")):
            text = set_control_value(text, key, value)
        texts[f"old_template:{mode}"] = text
    return texts


def main(argv) -> int:
    from delfin import define
    import delfin.config as cfg
    if argv[1] == "pre_flip":
        define.NEW_TEMPLATE_READY = False
        define.TEMPLATE = define.OLD_TEMPLATE
        cfg.CONTROL_TEMPLATE = define.OLD_TEMPLATE
        cfg._TEMPLATE_DEFAULTS_CACHE = None
        cfg._TEMPLATE_REQUIRED_KEYS.clear()
    from delfin.common.control_validator import SMILES_CONVERTER_MODES
    from delfin.workflows import pipeline

    work = Path(tempfile.mkdtemp())
    meaning = {}
    texts = _texts(define, cfg.set_control_value, SMILES_CONVERTER_MODES + ("AUTO", "BEST"))
    for name, text in texts.items():
        control = work / "CONTROL.txt"
        control.write_text(text, encoding="utf-8")
        try:
            config = cfg.read_control_file(str(control))
        except Exception as exc:  # noqa: BLE001 -- the probe reports, not raises
            meaning[name] = {"error": f"{type(exc).__name__}: {exc}"}
            continue
        converter = pipeline._resolve_smiles_converter(dict(config))
        meaning[name] = {
            "config": {key: repr(value) for key, value in sorted(config.items())},
            "converter": converter,
            "funnel": pipeline._wants_constructor_funnel(dict(config), converter),
        }
    print(json.dumps(meaning, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
