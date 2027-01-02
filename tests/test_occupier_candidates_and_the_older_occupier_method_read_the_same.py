"""OCCUPIER_candidates and the older OCCUPIER_method give every reader the same choice.

Through both readers of a CONTROL file -- read_control_file and
OCCUPIER_parser, which drop the generated overrides of an auto run before
parsing and then merge the template defaults -- a user's own sequence (marked
here by m=8 in place of the template's m=6) survives in every mode since
30.12.2026 (auto runs the CONTROL's ladder at the start), and
OCCUPIER_method / OCCUPIER_candidates must say the same:

- only the older key, manually or auto: as before (manually reads as custom);
- only the new key, custom (or its older name manually), auto, dcount or dcount_all;
- both, equal;
- both, contradicting: OCCUPIER_candidates wins, with a warning;
- the template's untouched choice list [auto|custom|dcount|dcount_all]: auto, without a warning.

A key the template defaults filled is never a contradiction: an old manual
CONTROL reads as custom on both keys and warns about nothing.
"""

from __future__ import annotations

import logging

import pytest

import delfin.common.control_validator as cv
from delfin.config import OCCUPIER_parser, read_control_file, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_sequences import resolve_sequences_for_delta

TEMPLATE_LINE = "OCCUPIER_candidates=[auto|custom|dcount|dcount_all]"
MARK_OLD = '{"index": 7, "m": 6, "BS": "",    "from": 4}'
MARK_OWN = '{"index": 7, "m": 8, "BS": "",    "from": 4}'


def _alias_base() -> str:
    text = TEMPLATE
    for key, value in (("charge", "0"), ("method", "OCCUPIER"), ("solvent", "water"),
                       ("smiles_converter", "NORMAL")):
        text = set_control_value(text, key, value)
    assert TEMPLATE_LINE in text and MARK_OLD in text
    assert "OCCUPIER_method" not in text
    return text.replace(MARK_OLD, MARK_OWN)


def _alias_text(old, new) -> str:
    """*old* the OCCUPIER_method line in place of the template's, *new* the OCCUPIER_candidates
    value; "template" keeps the template's untouched choice list."""
    text = _alias_base()
    if old == "template":
        return text
    lines = ([f"OCCUPIER_method={old}"] if old is not None else []) + \
            ([f"OCCUPIER_candidates={new}"] if new is not None else [])
    text = text.replace(TEMPLATE_LINE + "\n", "".join(line + "\n" for line in lines))
    assert TEMPLATE_LINE not in text
    return text


# old key, new key -> (OCCUPIER_method, OCCUPIER_candidates, own sequence kept, warns); since
# 30.12.2026 auto (and the d-count modes) keep the CONTROL's own ladder too, so it is kept everywhere
CASES = [
    ("manually", None, ("manually", "custom", True, False)),
    ("auto", None, ("auto", "auto", True, False)),
    (None, None, ("auto", "auto", True, False)),
    (None, "custom", ("manually", "custom", True, False)),
    (None, "manually", ("manually", "custom", True, False)),
    (None, "auto", ("auto", "auto", True, False)),
    (None, "dcount", ("auto", "dcount", True, False)),
    (None, "dcount_all", ("auto", "dcount_all", True, False)),
    ("manually", "custom", ("manually", "custom", True, False)),
    ("manually", "manually", ("manually", "custom", True, False)),
    ("auto", "auto", ("auto", "auto", True, False)),
    ("manually", "auto", ("auto", "auto", True, True)),
    ("manually", "dcount", ("auto", "dcount", True, True)),
    ("auto", "custom", ("manually", "custom", True, True)),
    ("template", None, ("auto", "auto", True, False)),
]


@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser], ids=["read_control_file", "OCCUPIER_parser"])
@pytest.mark.parametrize("old, new, want", CASES)
def test_both_keys_reach_every_reader_the_same(tmp_path, monkeypatch, caplog, reader, old, new, want):
    path = tmp_path / "CONTROL.txt"
    path.write_text(_alias_text(old, new))
    monkeypatch.chdir(tmp_path)                       # no d-count record here
    cv._CANDIDATES_WARNED.clear()
    with caplog.at_level(logging.WARNING):
        config = reader(str(path))
    method, candidates, own_kept, warns = want
    assert (config.get("OCCUPIER_method"), config.get("OCCUPIER_candidates")) == (method, candidates)
    multiplicities = [e["m"] for e in resolve_sequences_for_delta(config, 0, "odd").get("odd_seq", [])]
    assert (8 in multiplicities) is own_kept, multiplicities
    disagree = [r for r in caplog.records if "disagree" in r.getMessage() and "OCCUPIER_candidates" in r.getMessage()]
    assert bool(disagree) is warns


def test_the_control_file_is_not_rewritten_by_reading(tmp_path):
    path = tmp_path / "CONTROL.txt"
    text = _alias_text("auto", "custom")
    path.write_text(text)
    read_control_file(str(path))
    OCCUPIER_parser(str(path))
    assert path.read_text() == text
