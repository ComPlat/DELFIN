"""Control characters from a store record do not reach the advice block.

Red on origin/main for the named reason: ``advice_text`` there interpolates
``outcome_label(rec)``, ``run_hash`` and ``dir_hash`` straight into the
advice line (experience.py:752-754) -- the ``_clean`` pass covers only the
keyword segment. ``outcome_label`` carries ORCA's captured regex-group text
(``ORCA has detected (.*)failed`` etc.), and the store jsonl is user data,
so ESC/BEL/OSC bytes in a record ride into the prompt block uncleaned.
On the fixed tree the composed line is cleaned end to end.
"""

import delfin.orca_knowledge.experience as exp


def _inp():
    return "! PBE0 DEF2-TZVP\n* xyz 0 1\nH 0 0 0\nO 0 0 0\nH 0 0 1\n*\n"


def _record_with_hosty_signature():
    parsed = exp.parse_input(_inp())
    cls = exp.system_class({
        "element_counts": parsed["element_counts"],
        "charge": parsed["charge"],
        "multiplicity": parsed["multiplicity"],
    })
    return {
        "normal_termination": False,
        "error_signatures": ["ORCA DETECTED FAILURE: \x1b[31mhostile\x07"],
        "system_class": cls,
        "run_hash": "abc123",
        "dir_hash": "def456",
        "simple_input_keywords": parsed["simple_input_keywords"],
        "job_types": ["opt"],
    }


def test_no_control_characters_in_the_composed_advice_line():
    text = exp.advice_text(_inp(), [_record_with_hosty_signature()])
    assert text, "advice must still be produced for an in-class record"
    for ch in "\x1b\x07\x02\x03":
        assert ch not in text, (
            f"control char {ch!r} reached the advice block: {text!r}")
    assert "ORCA DETECTED FAILURE" in text  # the label itself survives
    assert "abc123" in text                 # the hash is still there
