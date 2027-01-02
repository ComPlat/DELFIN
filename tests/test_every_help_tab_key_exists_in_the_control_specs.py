"""Every CONTROL key the Help tab's feature block names exists in the specs.

The Help tab documented "Multi-run CONTROL (RUNS)" and named a CONTROL key
``RUNS``; no code reads a RUNS key (only ``GUPPY_RUNS`` exists in the
validator's field specs).  A key named in the feature block gets a
clickable button that filters the key reference to it -- a phantom key is a
button that finds nothing.

The known-key set is read through the validator's own field-spec table
(``CONTROL_FIELD_SPECS``, the table ``validate_control_config`` iterates),
not by copying a list, so the check cannot drift with the specs.  Tokens
that name values, aliases or conventions -- ``method=``, ``(aliases: ...)``
tails, ``(legacy: ...)`` tails, ``—`` -- are skipped; the alias lists inside
parentheses only re-state the canonical keys, which the test checks too.

RED on the base: "RUNS" is not a CONTROL key (the base Help tab names it).
"""

from __future__ import annotations

import re

_KEY_SHAPE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def _known_control_keys() -> set[str]:
    """Keys the public validator knows: the field-spec table it enforces,
    plus the CONTROL-file alias spellings that resolve onto it.

    ``validate_control_config`` validates exactly the field specs (it
    iterates ``CONTROL_FIELD_SPECS`` in its per-spec loop), and a CONTROL
    file may spell a key as an alias of that table (``XTB_preOPT`` ->
    ``XTB_OPT``, ``thermodynamics_mode`` -> ``stability_constant_mode``);
    ``delfin/orca_knowledge/control_survey.py`` builds the same union of
    spec names and alias keys, so the known set is read from both tables
    rather than copied.
    """
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    from delfin.config import _CONTROL_KEY_ALIASES

    return ({spec.name for spec in CONTROL_FIELD_SPECS}
            | set(_CONTROL_KEY_ALIASES.values()))


def _named_tokens() -> list[tuple[str, str]]:
    """(feature, token) pairs the Help tab's key column names, one token
    per comma; parenthesised tails (aliases, legacy names) and value
    assignments are not keys and are skipped."""
    from delfin.dashboard import tab_help

    out: list[tuple[str, str]] = []
    for _title, _summary, subs in tab_help._FEATURE_GROUPS:
        for sub, _what, keys in subs:
            for token in keys.split(","):
                token = token.strip()
                if not token or token == "—" or "=" in token:
                    continue  # an em-dash, a value assignment, empty
                if "(" in token:
                    token = token.split("(", 1)[0].strip()  # drop the tail
                if not _KEY_SHAPE.match(token):
                    continue  # "(input-file convention)" and friends
                out.append((sub, token))
    return out


def test_every_help_tab_key_names_a_real_control_key():
    from delfin.config import _canonicalize_control_key

    known = _known_control_keys()
    unknown = [(sub, tok) for sub, tok in _named_tokens()
               if _canonicalize_control_key(tok) not in known]
    assert not unknown, (
        f"the Help tab names CONTROL keys the validator does not know: {unknown}"
    )


def test_the_control_of_a_real_key_is_a_control():
    """Control case, green on the base and on the fix: the spec table
    contains the keys the tab genuinely names, and NOT the phantom."""
    known = _known_control_keys()
    assert "GUPPY_RUNS" in known and "functional" in known
    assert "RUNS" not in known  # the base tree's phantom key is not real
    named = {tok for _sub, tok in _named_tokens()}
    assert "IMAG" in named  # the tab does name a real key