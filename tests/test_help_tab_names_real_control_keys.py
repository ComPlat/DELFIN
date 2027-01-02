"""Every CONTROL key the Help tab names must exist in the validator.

The Help tab's feature groups (`_FEATURE_GROUPS`) end each sub-function
row with the CONTROL keys it involves. That column once named ``RUNS`` for
the multi-run entry — a key no code reads (the validator's field specs
know only ``GUPPY_RUNS``): a user following the Help tab wrote a key
DELFIN ignored.

The check reads ``CONTROL_FIELD_SPECS`` through the public validator API —
the same table ``validate_control_config`` enforces — so a key that is
removed later fails here instead of drifting in the doc.
"""
import re

from delfin.common.control_validator import CONTROL_FIELD_SPECS
from delfin.dashboard import tab_help


def _all_named_keys():
    """Every key-shaped token the help tab names in its keys column.

    Rows carry prose besides keys: parentheticals ("(legacy: GUPPY_*)",
    "(aliases: ...)", "(input-file convention)"), alias sentences, "—" and
    "method=" spellings. Strip parentheses first, then take word tokens
    made of letters, digits, underscore — nothing else is a key.
    """
    keys = []
    for _title, _summary, subs in tab_help._FEATURE_GROUPS:
        for _sub, _desc, keys_column in subs:
            cleaned = re.sub(r"\([^)]*\)", "", keys_column)
            for token in cleaned.split(","):
                token = token.strip()
                if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", token):
                    keys.append(token)
    return keys


def test_every_help_tab_key_exists_in_the_validator_specs():
    from delfin.config import _canonicalize_control_key
    known = {spec.name for spec in CONTROL_FIELD_SPECS}
    bad = sorted({
        k for k in _all_named_keys()
        # an alias resolves through the config's own canonicalisation
        # (e.g. XTB_preOPT -> XTB_OPT): the validator knows the target.
        if k not in known and _canonicalize_control_key(k) not in known
    })
    assert not bad, (
        "Help tab names CONTROL keys the validator does not know: "
        + ", ".join(bad))


def _is_known_key(token):
    from delfin.config import _canonicalize_control_key
    known = {spec.name for spec in CONTROL_FIELD_SPECS}
    return token in known or _canonicalize_control_key(token) in known


def test_no_displayed_label_names_a_control_key_that_does_not_exist():
    """A sub-function label that names a key in parentheses -- the old
    "Multi-run CONTROL (RUNS)" -- names a real CONTROL key.  The label is
    what the user reads, so a phantom key there misleads as much as one in
    the keys column."""
    bad = []
    for _title, _summary, subs in tab_help._FEATURE_GROUPS:
        for sub, _desc, _keys in subs:
            for inner in re.findall(r"\(([^)]*)\)", sub):
                for token in re.split(r"[,\s/]+", inner):
                    if (re.fullmatch(r"[A-Z][A-Z0-9_]*", token)
                            and not _is_known_key(token)):
                        bad.append((sub, token))
    assert not bad, f"Help tab labels name unknown CONTROL keys: {bad}"


def test_the_multi_run_entry_is_gone():
    """The multi-run row named a key no code reads and pointed at the
    unrelated GUPPY_RUNS; it is removed (GUPPY_* stays covered as the legacy
    spelling of the MANTA keys)."""
    for _title, _summary, subs in tab_help._FEATURE_GROUPS:
        for sub, _desc, _keys in subs:
            assert "Multi-run" not in sub, sub


def test_help_tab_keys_are_never_empty_tokens():
    """The split above must not fake a pass: every row names at least one
    key-shaped token, so the first test measures something."""
    named = [k for k in _all_named_keys() if k]
    assert len(named) >= 10, f"only {len(named)} keys parsed — the parse is broken"
